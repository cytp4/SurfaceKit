#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import math
import csv
import shutil
import subprocess
from pathlib import Path
from collections import Counter

import numpy as np

from pymatgen.core import Structure, Composition, Lattice
from pymatgen.core.surface import SlabGenerator, get_symmetrically_distinct_miller_indices
from pymatgen.io.vasp import Poscar
from pymatgen.io.xyz import XYZ
from pymatgen.io.cif import CifWriter
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from surface_workflow.vasp import validate_vacuum_axis_for_structure


# =========================================================
# 用户参数
# =========================================================
POTCAR_ROOT = Path("/share/home/USER/soft/potpaw_PBE.64")
ENCUT = 400

VACUUM_THICKNESS = 12.0   # 总真空厚度 12 Å
BOTTOM_SURFACE_Z = 2.0    # 下表面放到 z = 2 Å

USER_POTCAR_MAP = {
    # "Ti": "Ti_pv",
    # "Ga": "Ga_d",
}


# =========================================================
# 基础输入输出工具
# =========================================================
def hkl_to_str(hkl):
    return f"{hkl[0]}{hkl[1]}{hkl[2]}"


def ask_float(prompt: str, positive=True):
    while True:
        s = input(prompt).strip()
        try:
            v = float(s)
            if positive and v <= 0:
                print("请输入正数。")
                continue
            return v
        except ValueError:
            print("输入无效，请重新输入。")


def ask_int(prompt: str, allow_zero=False, positive=True):
    while True:
        s = input(prompt).strip()
        try:
            v = int(s)
            if allow_zero and v == 0:
                return v
            if positive and v <= 0:
                print("请输入正整数。")
                continue
            return v
        except ValueError:
            print("输入无效，请重新输入。")


def ask_yes_no(prompt: str):
    while True:
        s = input(prompt).strip().lower()
        if s in ("yes", "no"):
            return s
        print("请输入 yes 或 no。")


def parse_layer_input(layer_text: str):
    s = layer_text.strip().replace(" ", "")
    if "-" in s:
        a, b = s.split("-", 1)
        lo = int(a)
        hi = int(b)
        if lo <= 0 or hi <= 0 or lo > hi:
            raise ValueError("层数范围无效。")
        return list(range(lo, hi + 1))
    else:
        n = int(s)
        if n <= 0:
            raise ValueError("层数必须为正整数。")
        return [n]


def ask_layer_list():
    while True:
        s = input("请输入 slab 层数（例如 6 或 4-8）: ").strip()
        try:
            return parse_layer_input(s)
        except Exception as e:
            print(f"输入无效：{e}")


def normalize_miller_token(token: str):
    t = token.strip()
    t = t.replace("(", "").replace(")", "").replace("[", "").replace("]", "")
    t = t.replace("，", ",")

    if "," in t:
        parts = [x.strip() for x in t.split(",")]
        if len(parts) != 3:
            raise ValueError(
                f"无法识别的表面输入: {token}\n"
                f"请使用 100、111 或 2,1,1 这样的格式。"
            )
        try:
            h, k, l = [int(x) for x in parts]
        except ValueError:
            raise ValueError(
                f"无法识别的表面输入: {token}\n"
                f"请使用 100、111 或 2,1,1 这样的格式。"
            )
        return (h, k, l)

    if re.fullmatch(r"\d{3}", t):
        return (int(t[0]), int(t[1]), int(t[2]))

    raise ValueError(
        f"无法识别的表面输入: {token}\n"
        f"请使用 100、111 或 2,1,1 这样的格式。"
    )


def ask_target_surfaces(available_hkls):
    available_set = set(available_hkls)

    print("\n请输入要生成的表面类型。")
    print("例如：100")
    print("或者：100 111 211")
    print("若某个指数大于 9，请使用逗号形式，例如：10,1,0")
    print("如果想全部生成，可输入：all")

    while True:
        raw = input("请输入表面类型: ").strip()
        if not raw:
            print("输入不能为空。")
            continue

        if raw.lower() == "all":
            return list(available_hkls)

        tokens = raw.split()
        try:
            chosen = [normalize_miller_token(tok) for tok in tokens]
        except Exception as e:
            print(e)
            continue

        bad = [hkl for hkl in chosen if hkl not in available_set]
        if bad:
            print("以下表面不在当前对称不等价表面列表中：")
            for x in bad:
                print(f"  {hkl_to_str(x)}")
            print("请从已列出的表面中选择。")
            continue

        seen = set()
        unique = []
        for h in chosen:
            if h not in seen:
                unique.append(h)
                seen.add(h)
        return unique


def ask_queue_name():
    while True:
        s = input("请输入队列名称（例如 mem64, mem128, mem256, mem384）: ").strip()
        if s:
            return s
        print("输入不能为空，请重新输入。")


def get_poscar_element_order_from_file(poscar_path: Path):
    with poscar_path.open("r", encoding="utf-8", errors="ignore") as f:
        lines = [line.rstrip("\n") for line in f]

    if len(lines) < 6:
        raise ValueError("POSCAR 内容不足，无法读取元素顺序。")

    elems = lines[5].split()
    if not elems:
        raise ValueError("POSCAR 第六行元素为空。")
    return elems


# =========================================================
# 对称与 slab 枚举
# =========================================================
def standardize_structures(structure: Structure, symprec: float):
    sga = SpacegroupAnalyzer(structure, symprec=symprec, angle_tolerance=5)
    conv = sga.get_conventional_standard_structure()
    prim = sga.get_primitive_standard_structure()

    info = {
        "space_group_symbol": sga.get_space_group_symbol(),
        "space_group_number": sga.get_space_group_number(),
        "crystal_system": sga.get_crystal_system(),
        "lattice_type": sga.get_lattice_type(),
        "symprec": symprec,
    }
    return conv, prim, info


def get_surface_layer_formula(slab, side="top", dz_tol=0.30):
    z = [site.coords[2] for site in slab.sites]
    if side == "top":
        target = max(z)
        chosen = [site.specie.symbol for site in slab.sites if abs(site.coords[2] - target) <= dz_tol]
    else:
        target = min(z)
        chosen = [site.specie.symbol for site in slab.sites if abs(site.coords[2] - target) <= dz_tol]

    if not chosen:
        return "Unknown"

    comp = Composition(Counter(chosen))
    return comp.reduced_formula


def slab_size_from_layer_count(structure: Structure, hkl, n_layers: int):
    d_hkl = structure.lattice.d_hkl(hkl)
    if d_hkl <= 1e-8:
        raise ValueError(f"无法为表面 {hkl} 计算 d_hkl。")
    return n_layers * d_hkl


def get_termination_candidates(conv_structure: Structure, hkl, probe_layers=8, vacuum=12.0):
    probe_slab_size = slab_size_from_layer_count(conv_structure, hkl, probe_layers)

    gen = SlabGenerator(
        initial_structure=conv_structure,
        miller_index=hkl,
        min_slab_size=probe_slab_size,
        min_vacuum_size=vacuum,
        lll_reduce=False,
        center_slab=True,
        primitive=True,
        max_normal_search=None,
        reorient_lattice=True,
        in_unit_planes=False,
    )

    slabs = gen.get_slabs(symmetrize=False)

    candidates = []
    seen = set()

    for slab in slabs:
        shift = round(float(slab.shift), 8) if hasattr(slab, "shift") else None
        top_formula = get_surface_layer_formula(slab, "top")
        bottom_formula = get_surface_layer_formula(slab, "bottom")
        key = (shift, top_formula, bottom_formula)

        if key in seen:
            continue
        seen.add(key)

        label = f"top={top_formula}, bottom={bottom_formula}, shift={shift}"
        candidates.append(
            {
                "shift": shift,
                "top_formula": top_formula,
                "bottom_formula": bottom_formula,
                "label": label,
            }
        )

    for i, item in enumerate(candidates, start=1):
        item["index"] = i

    return candidates


def ask_termination_selection(candidates, hkl):
    print(f"\n表面 {hkl_to_str(hkl)} 的可能终结面如下：")
    for item in candidates:
        print(f"  {item['index']}. {item['label']}")

    print("请输入要选择的终结面编号。")
    print("例如：1")
    print("或者：1 2")
    print("或者：all")

    valid_ids = {item["index"] for item in candidates}

    while True:
        raw = input("请输入终结面编号: ").strip().lower()
        if raw == "all":
            return candidates

        try:
            ids = [int(x) for x in raw.split()]
        except ValueError:
            print("输入格式错误，请重新输入。")
            continue

        if not ids:
            print("请输入至少一个编号。")
            continue

        bad = [x for x in ids if x not in valid_ids]
        if bad:
            print(f"无效编号: {bad}")
            continue

        seen = set()
        out = []
        for item in candidates:
            if item["index"] in ids and item["index"] not in seen:
                out.append(item)
                seen.add(item["index"])
        return out


def make_single_slab(conv_structure: Structure, hkl, layers: int, shift: float, vacuum=12.0):
    slab_size = slab_size_from_layer_count(conv_structure, hkl, layers)

    gen = SlabGenerator(
        initial_structure=conv_structure,
        miller_index=hkl,
        min_slab_size=slab_size,
        min_vacuum_size=vacuum,
        lll_reduce=False,
        center_slab=True,
        primitive=True,
        max_normal_search=None,
        reorient_lattice=True,
        in_unit_planes=False,
    )
    slab = gen.get_slab(shift=shift)
    return slab


# =========================================================
# 超胞方案 B
# =========================================================
def classify_surface_2d_lattice(structure: Structure, angle_tol=3.0, length_rel_tol=0.03):
    a_vec = np.array(structure.lattice.matrix[0], dtype=float)
    b_vec = np.array(structure.lattice.matrix[1], dtype=float)

    a_len = np.linalg.norm(a_vec)
    b_len = np.linalg.norm(b_vec)

    cosang = np.dot(a_vec, b_vec) / (a_len * b_len)
    cosang = max(-1.0, min(1.0, cosang))
    angle = math.degrees(math.acos(cosang))

    equal_len = abs(a_len - b_len) / max(a_len, b_len) < length_rel_tol

    if equal_len and abs(angle - 60.0) < angle_tol:
        return "hexagonal-like", a_len, b_len, angle, "60"
    if equal_len and abs(angle - 120.0) < angle_tol:
        return "hexagonal-like", a_len, b_len, angle, "120"
    if equal_len and abs(angle - 90.0) < angle_tol:
        return "square-like", a_len, b_len, angle, "90"
    return "general", a_len, b_len, angle, None


def ask_supercell_mode():
    ans = ask_yes_no("\n是否需要生成表面 supercell？请输入 yes 或 no: ")
    if ans == "no":
        return {
            "enabled": False,
            "mode": None,
            "matrix2d": np.array([[1, 0], [0, 1]], dtype=int),
            "label": "1x1",
        }

    print("\n请选择超胞输入模式：")
    print("1. diagonal")
    print("2. named_surface_cell")
    print("3. matrix2d")

    while True:
        s = input("请输入模式编号（1/2/3）: ").strip()
        if s == "1":
            return {"enabled": True, "mode": "diagonal"}
        if s == "2":
            return {"enabled": True, "mode": "named_surface_cell"}
        if s == "3":
            return {"enabled": True, "mode": "matrix2d"}
        print("请输入 1、2 或 3。")


def ask_diagonal_supercell():
    while True:
        raw = input("请输入 n1 n2，例如 3 3: ").strip().split()
        if len(raw) != 2:
            print("请输入两个正整数，例如：3 3")
            continue
        try:
            n1, n2 = map(int, raw)
            if n1 <= 0 or n2 <= 0:
                print("n1 和 n2 必须为正整数。")
                continue
            m = np.array([[n1, 0], [0, n2]], dtype=int)
            return m, f"{n1}x{n2}"
        except ValueError:
            print("输入格式错误，请重新输入。")


def validate_matrix2d(m):
    det = int(round(np.linalg.det(m)))
    if det == 0:
        raise ValueError("二维超胞矩阵行列式为 0，不合法。")
    if det < 0:
        m = np.array([m[0], -m[1]], dtype=int)
        det = int(round(np.linalg.det(m)))
    return m, det


def convert_hex_matrix_from_canonical_60_to_current_basis(matrix2d: np.ndarray, basis_angle_tag):
    m = np.array(matrix2d, dtype=int)
    if basis_angle_tag == "120":
        converted = np.array([
            [m[0, 0], -m[0, 1]],
            [-m[1, 0], m[1, 1]],
        ], dtype=int)
        converted, _ = validate_matrix2d(converted)
        return converted
    return m


def get_named_supercell_options(lattice_class):
    if lattice_class == "hexagonal-like":
        return {
            "1": ("2x2", np.array([[2, 0], [0, 2]], dtype=int)),
            "2": ("3x3", np.array([[3, 0], [0, 3]], dtype=int)),
            "3": ("sqrt3xsqrt3_R30", np.array([[1, 1], [-1, 2]], dtype=int)),
            "4": ("sqrt7xsqrt7", np.array([[2, 1], [-1, 3]], dtype=int)),
            "5": ("sqrt13xsqrt13", np.array([[3, 1], [-1, 4]], dtype=int)),
        }
    if lattice_class == "square-like":
        return {
            "1": ("2x2", np.array([[2, 0], [0, 2]], dtype=int)),
            "2": ("3x3", np.array([[3, 0], [0, 3]], dtype=int)),
            "3": ("sqrt2xsqrt2_R45", np.array([[1, 1], [-1, 1]], dtype=int)),
            "4": ("sqrt5xsqrt5", np.array([[2, 1], [-1, 2]], dtype=int)),
        }
    return {}


def ask_named_supercell(structure: Structure):
    lattice_class, a_len, b_len, angle, angle_tag = classify_surface_2d_lattice(structure)

    print("\n当前 1x1 表面面内晶格判断为：")
    print(f"  类型: {lattice_class}")
    print(f"  |a1| = {a_len:.6f} Å, |a2| = {b_len:.6f} Å, angle = {angle:.3f}°")

    if lattice_class == "general":
        print("当前表面不是典型的 hexagonal-like 或 square-like。")
        print("建议改用 matrix2d 模式。")
        while True:
            s = input("是否改用 matrix2d 模式？请输入 yes 或 no: ").strip().lower()
            if s == "yes":
                return ask_matrix2d_supercell(structure)
            if s == "no":
                raise ValueError("general 类型表面未选择可用 named_surface_cell。")
            print("请输入 yes 或 no。")

    options = get_named_supercell_options(lattice_class)

    print("\n可选命名超胞：")
    if lattice_class == "hexagonal-like":
        print("以下标准矩阵按表面科学中常用的 60° 六角基矢记号给出。")
        if angle_tag == "120":
            print("当前 1x1 表面基矢夹角接近 120°，脚本会自动转换为当前基矢下的等价矩阵。")

    for k, (name, canonical_mtx) in options.items():
        applied_mtx = canonical_mtx.copy()
        if lattice_class == "hexagonal-like":
            applied_mtx = convert_hex_matrix_from_canonical_60_to_current_basis(canonical_mtx, angle_tag)

        if lattice_class == "hexagonal-like" and angle_tag == "120":
            print(
                f"  {k}. {name}   standard = [[{canonical_mtx[0,0]}, {canonical_mtx[0,1]}], [{canonical_mtx[1,0]}, {canonical_mtx[1,1]}]]"
                f"   -> applied = [[{applied_mtx[0,0]}, {applied_mtx[0,1]}], [{applied_mtx[1,0]}, {applied_mtx[1,1]}]]"
            )
        else:
            print(f"  {k}. {name}   matrix = [[{applied_mtx[0,0]}, {applied_mtx[0,1]}], [{applied_mtx[1,0]}, {applied_mtx[1,1]}]]")

    print(f"  {len(options)+1}. custom_matrix")

    while True:
        s = input("请输入编号: ").strip()
        if s in options:
            name, canonical_mtx = options[s]
            applied_mtx = canonical_mtx.copy()
            if lattice_class == "hexagonal-like":
                applied_mtx = convert_hex_matrix_from_canonical_60_to_current_basis(canonical_mtx, angle_tag)
            return applied_mtx, name
        if s == str(len(options) + 1):
            return ask_matrix2d_supercell(structure)
        print("输入无效，请重新输入。")


def ask_matrix2d_supercell(structure=None):
    lattice_class = None
    angle_tag = None

    if structure is not None:
        lattice_class, a_len, b_len, angle, angle_tag = classify_surface_2d_lattice(structure)
        print("\n当前 1x1 表面面内晶格信息：")
        print(f"  类型: {lattice_class}")
        print(f"  |a1| = {a_len:.6f} Å, |a2| = {b_len:.6f} Å, angle = {angle:.3f}°")
        if lattice_class == "hexagonal-like":
            print("matrix2d 输入默认也按常用的 60° 六角基矢记号解释。")
            if angle_tag == "120":
                print("由于当前 1x1 表面基矢夹角接近 120°，脚本会自动换算到当前基矢。")
        else:
            print("matrix2d 输入将直接按当前 1x1 表面基矢解释。")

    while True:
        raw = input("请输入 m11 m12 m21 m22，例如 2 1 -1 3: ").strip().split()
        if len(raw) != 4:
            print("请输入 4 个整数，例如：2 1 -1 3")
            continue
        try:
            m11, m12, m21, m22 = map(int, raw)
            m = np.array([[m11, m12], [m21, m22]], dtype=int)

            if structure is not None and lattice_class == "hexagonal-like":
                m = convert_hex_matrix_from_canonical_60_to_current_basis(m, angle_tag)

            m, det = validate_matrix2d(m)
            label = f"matrix_[{m[0,0]},{m[0,1]};{m[1,0]},{m[1,1]}]_det{det}"
            return m, label
        except Exception as e:
            print(f"输入无效：{e}")


def build_reference_slab_for_supercell(conv_structure: Structure, hkl, vacuum=12.0):
    preview_candidates = get_termination_candidates(
        conv_structure=conv_structure,
        hkl=hkl,
        probe_layers=3,
        vacuum=vacuum,
    )
    if not preview_candidates:
        raise ValueError(f"无法为表面 {hkl_to_str(hkl)} 准备参考 1x1 slab。")

    preview_slab = make_single_slab(
        conv_structure=conv_structure,
        hkl=hkl,
        layers=3,
        shift=preview_candidates[0]["shift"],
        vacuum=vacuum,
    )
    preview_slab = orthogonalize_slab_cell_and_set_vacuum(
        preview_slab,
        vacuum_thickness=vacuum,
        bottom_surface_z=BOTTOM_SURFACE_Z,
    )
    return preview_slab


def resolve_supercell_choice_for_surface(conv_structure: Structure, hkl, supercell_mode_info):
    if not supercell_mode_info["enabled"]:
        return {
            "enabled": False,
            "mode": None,
            "matrix2d": np.array([[1, 0], [0, 1]], dtype=int),
            "label": "1x1",
        }

    mode = supercell_mode_info["mode"]

    if mode == "diagonal":
        return {
            "enabled": True,
            "mode": mode,
            "matrix2d": np.array(supercell_mode_info["matrix2d"], dtype=int),
            "label": supercell_mode_info["label"],
        }

    ref_slab = build_reference_slab_for_supercell(
        conv_structure=conv_structure,
        hkl=hkl,
        vacuum=VACUUM_THICKNESS,
    )

    print("\n" + "-" * 60)
    print(f"为表面 {hkl_to_str(hkl)} 选择 supercell。")

    if mode == "named_surface_cell":
        m, label = ask_named_supercell(ref_slab)
        return {"enabled": True, "mode": mode, "matrix2d": m, "label": label}

    if mode == "matrix2d":
        m, label = ask_matrix2d_supercell(ref_slab)
        return {"enabled": True, "mode": mode, "matrix2d": m, "label": label}

    raise ValueError("未知 supercell 模式。")


def apply_surface_supercell_2d_matrix(slab: Structure, matrix2d: np.ndarray):
    slab = slab.copy()
    m11, m12 = int(matrix2d[0, 0]), int(matrix2d[0, 1])
    m21, m22 = int(matrix2d[1, 0]), int(matrix2d[1, 1])

    m3 = np.array([
        [m11, m12, 0],
        [m21, m22, 0],
        [0,   0,   1]
    ], dtype=int)

    slab.make_supercell(m3)
    return slab


def format_supercell_dir_label(supercell_info):
    m = supercell_info["matrix2d"]
    m11, m12 = int(m[0, 0]), int(m[0, 1])
    m21, m22 = int(m[1, 0]), int(m[1, 1])

    base_label = supercell_info["label"]
    if supercell_info.get("mode") == "matrix2d":
        base_label = "matrix"

    return f"{base_label}_M_{m11}_{m12}_{m21}_{m22}"


# =========================================================
# 晶格标准化：平面在 xy，真空沿 z
# =========================================================
def orthogonalize_slab_cell_and_set_vacuum(
    structure: Structure,
    vacuum_thickness: float = 12.0,
    bottom_surface_z: float = 2.0,
):
    s = structure.copy()

    lat = np.array(s.lattice.matrix, dtype=float)
    a_vec = lat[0]
    b_vec = lat[1]
    c_vec = lat[2]

    ex = a_vec / np.linalg.norm(a_vec)
    normal = np.cross(a_vec, b_vec)
    norm_n = np.linalg.norm(normal)
    if norm_n < 1e-10:
        raise ValueError("a 与 b 近乎共线，无法构造 slab 平面。")
    ez = normal / norm_n
    ey = np.cross(ez, ex)
    ey = ey / np.linalg.norm(ey)

    cart_old = np.array([site.coords for site in s.sites], dtype=float)

    a_p = np.array([np.dot(a_vec, ex), np.dot(a_vec, ey), np.dot(a_vec, ez)])
    b_p = np.array([np.dot(b_vec, ex), np.dot(b_vec, ey), np.dot(b_vec, ez)])
    c_p = np.array([np.dot(c_vec, ex), np.dot(c_vec, ey), np.dot(c_vec, ez)])

    A2 = np.array([[a_p[0], b_p[0]], [a_p[1], b_p[1]]], dtype=float)
    c_xy = np.array([c_p[0], c_p[1]], dtype=float)

    det = np.linalg.det(A2)
    if abs(det) < 1e-12:
        raise ValueError("slab 平面二维晶格奇异，无法把 c 轴改为纯 z 方向。")

    p, q = np.linalg.solve(A2, c_xy)

    frac_old = np.array([site.frac_coords for site in s.sites], dtype=float)
    frac_sheared = frac_old.copy()
    frac_sheared[:, 0] += frac_old[:, 2] * p
    frac_sheared[:, 1] += frac_old[:, 2] * q

    c_z_tmp = abs(c_p[2])
    if c_z_tmp < 1e-8:
        cart_new = np.column_stack([
            cart_old @ ex,
            cart_old @ ey,
            cart_old @ ez,
        ])
        z_span = cart_new[:, 2].max() - cart_new[:, 2].min()
        c_z_tmp = max(z_span + vacuum_thickness, vacuum_thickness + 1.0)

    a_final = np.array([a_p[0], a_p[1], 0.0], dtype=float)
    b_final = np.array([b_p[0], b_p[1], 0.0], dtype=float)
    c_final_tmp = np.array([0.0, 0.0, c_z_tmp], dtype=float)

    lattice_tmp = Lattice(np.array([a_final, b_final, c_final_tmp]))
    structure_tmp = Structure(
        lattice=lattice_tmp,
        species=[site.species for site in s.sites],
        coords=frac_sheared,
        coords_are_cartesian=False,
        to_unit_cell=False,
    )

    cart_tmp = np.array([site.coords for site in structure_tmp.sites], dtype=float)

    z_min = cart_tmp[:, 2].min()
    z_max = cart_tmp[:, 2].max()
    slab_thickness = z_max - z_min

    c_z_final = slab_thickness + vacuum_thickness

    dz = bottom_surface_z - z_min
    cart_final = cart_tmp.copy()
    cart_final[:, 2] += dz

    lattice_final = Lattice(np.array([
        a_final,
        b_final,
        [0.0, 0.0, c_z_final]
    ]))

    structure_final = Structure(
        lattice=lattice_final,
        species=[site.species for site in s.sites],
        coords=cart_final,
        coords_are_cartesian=True,
        to_unit_cell=False,
    )

    structure_final = wrap_xy_to_unit_cell(structure_final)
    return structure_final


def wrap_xy_to_unit_cell(structure: Structure) -> Structure:
    frac = np.array([site.frac_coords for site in structure.sites], dtype=float)
    frac[:, 0] = frac[:, 0] % 1.0
    frac[:, 1] = frac[:, 1] % 1.0
    new_s = Structure(
        lattice=structure.lattice,
        species=[site.species for site in structure.sites],
        coords=frac,
        coords_are_cartesian=False,
        to_unit_cell=False,
    )
    return new_s


# =========================================================
# 分层、固定层、排序
# =========================================================
def assign_layer_indices_by_z(structure: Structure, z_tol=0.35):
    if len(structure.sites) == 0:
        return {}, 0

    z_list = [(i, site.coords[2]) for i, site in enumerate(structure.sites)]
    z_sorted = sorted(z_list, key=lambda x: x[1])

    groups = []
    current_group = [z_sorted[0]]

    for item in z_sorted[1:]:
        if abs(item[1] - current_group[-1][1]) <= z_tol:
            current_group.append(item)
        else:
            groups.append(current_group)
            current_group = [item]
    groups.append(current_group)

    atom_to_layer = {}
    for layer_idx, group in enumerate(groups, start=1):
        for atom_idx, _ in group:
            atom_to_layer[atom_idx] = layer_idx

    return atom_to_layer, len(groups)


def get_selective_dynamics_flags(structure: Structure, fixed_bottom_layers: int, z_tol=0.35):
    if fixed_bottom_layers <= 0:
        return [[True, True, True] for _ in structure.sites]

    atom_to_layer, _ = assign_layer_indices_by_z(structure, z_tol=z_tol)

    flags = []
    for i in range(len(structure.sites)):
        if atom_to_layer[i] <= fixed_bottom_layers:
            flags.append([False, False, False])
        else:
            flags.append([True, True, True])
    return flags


def reorder_structure_by_element_and_z(structure: Structure, element_order, selective_dynamics=None):
    indexed_sites = list(enumerate(structure.sites))

    grouped = {el: [] for el in element_order}
    others = []

    for idx, site in indexed_sites:
        symbol = site.specie.symbol
        entry = {
            "old_index": idx,
            "species": site.species,
            "frac_coords": site.frac_coords,
            "cart_z": site.coords[2],
        }
        if symbol in grouped:
            grouped[symbol].append(entry)
        else:
            others.append(entry)

    for el in grouped:
        grouped[el].sort(key=lambda x: x["cart_z"], reverse=True)

    if others:
        others.sort(key=lambda x: (x["species"].elements[0].symbol, -x["cart_z"]))

    new_species = []
    new_frac = []
    new_sd = []

    for el in element_order:
        for item in grouped[el]:
            new_species.append(item["species"])
            new_frac.append(item["frac_coords"])
            if selective_dynamics is not None:
                new_sd.append(selective_dynamics[item["old_index"]])

    for item in others:
        new_species.append(item["species"])
        new_frac.append(item["frac_coords"])
        if selective_dynamics is not None:
            new_sd.append(selective_dynamics[item["old_index"]])

    new_structure = Structure(
        lattice=structure.lattice,
        species=new_species,
        coords=new_frac,
        coords_are_cartesian=False,
        to_unit_cell=False,
    )

    if selective_dynamics is None:
        return new_structure, None
    return new_structure, new_sd


# =========================================================
# primitive surface 判据：是否存在更小面内平移
# =========================================================
def check_surface_primitive_xy(structure: Structure, top_n_layers=3, z_tol=0.35, xy_tol=1e-3, max_denominator=4):
    atom_to_layer, n_layers = assign_layer_indices_by_z(structure, z_tol=z_tol)
    if n_layers == 0:
        return True, "no_atoms"

    max_layer = max(atom_to_layer.values())
    min_selected = max(max_layer - top_n_layers + 1, 1)
    selected_layer_set = set(range(min_selected, max_layer + 1))

    selected_indices = [i for i in range(len(structure.sites)) if atom_to_layer[i] in selected_layer_set]

    if len(selected_indices) <= 1:
        return True, "too_few_atoms_to_check"

    frac = np.array([structure[i].frac_coords for i in selected_indices], dtype=float)
    species = [structure[i].specie.symbol for i in selected_indices]
    layers = [atom_to_layer[i] for i in selected_indices]

    ref = []
    for i in range(len(selected_indices)):
        fx = frac[i, 0] % 1.0
        fy = frac[i, 1] % 1.0
        ref.append((species[i], layers[i], fx, fy))

    def has_match(sp, ly, tx, ty):
        for sp2, ly2, fx2, fy2 in ref:
            if sp != sp2 or ly != ly2:
                continue
            dx = min(abs(tx - fx2), 1.0 - abs(tx - fx2))
            dy = min(abs(ty - fy2), 1.0 - abs(ty - fy2))
            if dx < xy_tol and dy < xy_tol:
                return True
        return False

    candidates = []
    for p in range(2, max_denominator + 1):
        for m in range(p):
            for n in range(p):
                du = m / p
                dv = n / p
                if abs(du) < 1e-12 and abs(dv) < 1e-12:
                    continue
                candidates.append((du, dv))

    uniq = []
    seen = set()
    for du, dv in candidates:
        key = (round(du, 8), round(dv, 8))
        if key not in seen:
            uniq.append((du, dv))
            seen.add(key)

    for du, dv in uniq:
        ok = True
        for i in range(len(selected_indices)):
            tx = (frac[i, 0] + du) % 1.0
            ty = (frac[i, 1] + dv) % 1.0
            if not has_match(species[i], layers[i], tx, ty):
                ok = False
                break
        if ok:
            return False, f"found_smaller_inplane_translation=({du:.6f},{dv:.6f})"

    return True, "no_smaller_inplane_translation_found"


# =========================================================
# POTCAR / INCAR / KPOINTS / LSF
# =========================================================
def choose_potcar_folder(element: str) -> str:
    if element in USER_POTCAR_MAP:
        return USER_POTCAR_MAP[element]

    candidates = [
        element,
        f"{element}_pv",
        f"{element}_sv",
        f"{element}_GW",
        f"{element}_h",
        f"{element}_s",
        f"{element}_d",
    ]

    for cand in candidates:
        potcar_path = POTCAR_ROOT / cand / "POTCAR"
        if potcar_path.is_file():
            return cand

    raise FileNotFoundError(
        f"在 {POTCAR_ROOT} 下未找到元素 {element} 可用的 POTCAR。\n"
        f"请检查该元素的势文件目录，或在 USER_POTCAR_MAP 中手动指定。"
    )


def build_potcar_from_poscar(workdir: Path, poscar_path: Path):
    with poscar_path.open("r", encoding="utf-8", errors="ignore") as f:
        lines = [line.rstrip("\n") for line in f]

    if len(lines) < 7:
        raise ValueError(f"POSCAR 内容不足: {poscar_path}")

    elements = lines[5].split()
    if not elements:
        raise ValueError(f"POSCAR 第6行元素为空: {poscar_path}")

    potcar_out = workdir / "POTCAR"
    with potcar_out.open("wb") as fout:
        for elem in elements:
            folder = choose_potcar_folder(elem)
            potcar_piece = POTCAR_ROOT / folder / "POTCAR"
            with potcar_piece.open("rb") as fin:
                shutil.copyfileobj(fin, fout)


def write_incar(workdir: Path):
    with (workdir / "INCAR").open("w", encoding="utf-8") as f:
        f.write("PREC = Normal\n")
        f.write(f"ENCUT = {ENCUT}\n")
        f.write("EDIFF = 1E-6\n")
        f.write("IBRION = 2\n")
        f.write("ISIF = 2\n")
        f.write("NSW = 300\n")
        f.write("ISMEAR = 0\n")
        f.write("SIGMA = 0.2\n")
        f.write("LCHARG = .FALSE.\n")
        f.write("LWAVE = .FALSE.\n")
        f.write("EDIFFG = -0.02\n")
        f.write("LREAL = Auto\n")
        f.write("NPAR = 4\n")
        f.write("ALGO = Fast\n")


def write_kpoints(workdir: Path, structure: Structure, spacing: float):
    vacuum_info = validate_vacuum_axis_for_structure(structure, "c")
    rec = structure.lattice.reciprocal_lattice
    b1, b2, b3 = rec.abc

    k1 = max(1, math.ceil(b1 / spacing))
    k2 = max(1, math.ceil(b2 / spacing))
    k3 = 1

    with (workdir / "KPOINTS").open("w", encoding="utf-8") as f:
        f.write(
            f"K-Spacing Value ~ {spacing:.3f} A^-1 (reciprocal vectors include 2pi), "
            f"vacuum_axis=c, vacuum_gap={float(vacuum_info['vacuum_gap_A']):.3f} A\n"
        )
        f.write("0\n")
        f.write("Gamma\n")
        f.write(f"{k1} {k2} {k3}\n")
        f.write("0 0 0\n")


def write_lsf_script(workdir: Path, queue_name: str):
    queue_to_n = {
        "mem64": 24,
        "mem128": 24,
        "mem256": 56,
        "mem384": 48,
    }
    ncores = queue_to_n.get(queue_name, 24)

    lsf_path = workdir / "vasp.lsf"
    with lsf_path.open("w", encoding="utf-8") as f:
        f.write("#!/bin/sh\n")
        f.write(f"#BSUB -q {queue_name}\n")
        f.write(f"#BSUB -n {ncores}\n")
        f.write("#BSUB -e %J.err\n")
        f.write("#BSUB -o %J.out\n")
        f.write(f'#BSUB -R "span[ptile={ncores}]"\n')
        f.write("hostfile=`echo $LSB_DJOB_HOSTFILE`\n")
        f.write("NP=`cat $hostfile | wc -l`\n")
        f.write("cd $LS_SUBCWD\n\n")
        f.write("module load vasp/6.5.0\n")
        f.write("mpirun -np $NP vasp_std > cal.out\n")
    os.chmod(lsf_path, 0o755)


def submit_job_if_requested(workdir: Path, do_submit: bool):
    if not do_submit:
        return

    try:
        result = subprocess.run(
            "bsub < vasp.lsf",
            shell=True,
            cwd=str(workdir),
            check=True,
            capture_output=True,
            text=True,
            executable="/bin/bash",
        )
        stdout = result.stdout.strip()
        stderr = result.stderr.strip()
        print(f"[提交成功] {workdir}")
        if stdout:
            print(stdout)
        if stderr:
            print(stderr)
    except subprocess.CalledProcessError as e:
        print(f"[提交失败] {workdir}")
        if e.stdout:
            print(e.stdout.strip())
        if e.stderr:
            print(e.stderr.strip())


# =========================================================
# 输出结构文件与可视化检查文件
# =========================================================
def write_structure_files(workdir: Path, structure: Structure, selective_dynamics=None):
    poscar_path = workdir / "POSCAR"
    xyz_path = workdir / "slab.xyz"
    cif_path = workdir / "slab.cif"

    poscar = Poscar(structure, selective_dynamics=selective_dynamics)
    poscar.write_file(str(poscar_path))

    XYZ(structure).write_file(str(xyz_path))
    CifWriter(structure).write_file(str(cif_path))

    return poscar_path


def write_layer_visualization_files(workdir: Path, structure: Structure, selective_dynamics, z_tol=0.35):
    atom_to_layer, _ = assign_layer_indices_by_z(structure, z_tol=z_tol)
    cart = np.array([site.coords for site in structure.sites], dtype=float)

    txt_path = workdir / "layer_info.txt"
    with txt_path.open("w", encoding="utf-8") as f:
        f.write("# index  element   x(Ang)       y(Ang)       z(Ang)       layer_from_bottom   fixed\n")
        for i, site in enumerate(structure.sites):
            fixed = 0 if all(selective_dynamics[i]) else 1
            f.write(
                f"{i+1:5d}  "
                f"{site.specie.symbol:>3s}  "
                f"{cart[i,0]:12.6f}  "
                f"{cart[i,1]:12.6f}  "
                f"{cart[i,2]:12.6f}  "
                f"{atom_to_layer[i]:6d}  "
                f"{fixed:3d}\n"
            )

    xyz_path = workdir / "slab_layer_check.xyz"
    with xyz_path.open("w", encoding="utf-8") as f:
        f.write(f"{len(structure.sites)}\n")
        f.write('Properties=species:S:1:pos:R:3:layer:I:1:fixed:I:1\n')
        for i, site in enumerate(structure.sites):
            fixed = 0 if all(selective_dynamics[i]) else 1
            f.write(
                f"{site.specie.symbol} "
                f"{cart[i,0]:.8f} {cart[i,1]:.8f} {cart[i,2]:.8f} "
                f"{atom_to_layer[i]} {fixed}\n"
            )

    return txt_path, xyz_path


def write_metadata(
    workdir: Path,
    source_poscar: Path,
    symm_info: dict,
    hkl,
    term_info,
    layers,
    supercell_label,
    supercell_mode,
    supercell_matrix2d,
    fixed_bottom_layers,
    submitted,
    actual_n_layers,
    primitive_ok,
    primitive_note,
):
    meta = workdir / "surface_info.txt"
    with meta.open("w", encoding="utf-8") as f:
        f.write(f"source_poscar = {source_poscar.resolve()}\n")
        f.write(f"space_group_symbol = {symm_info['space_group_symbol']}\n")
        f.write(f"space_group_number = {symm_info['space_group_number']}\n")
        f.write(f"crystal_system = {symm_info['crystal_system']}\n")
        f.write(f"lattice_type = {symm_info['lattice_type']}\n")
        f.write(f"symprec = {symm_info['symprec']}\n")
        f.write(f"surface_hkl = {hkl}\n")
        f.write(f"termination_index = {term_info['index']}\n")
        f.write(f"termination_shift = {term_info['shift']}\n")
        f.write(f"termination_top = {term_info['top_formula']}\n")
        f.write(f"termination_bottom = {term_info['bottom_formula']}\n")
        f.write(f"requested_layers = {layers}\n")
        f.write(f"actual_detected_layers = {actual_n_layers}\n")
        f.write(f"vacuum_A = {VACUUM_THICKNESS}\n")
        f.write(f"bottom_surface_target_z_A = {BOTTOM_SURFACE_Z}\n")
        f.write(f"supercell_label = {supercell_label}\n")
        f.write(f"supercell_mode = {supercell_mode}\n")
        f.write(f"supercell_matrix2d = [[{supercell_matrix2d[0,0]}, {supercell_matrix2d[0,1]}], [{supercell_matrix2d[1,0]}, {supercell_matrix2d[1,1]}]]\n")
        f.write(f"fixed_bottom_layers = {fixed_bottom_layers}\n")
        f.write("vacuum_direction = z\n")
        f.write("lattice_form = [a11 a12 0; a21 a22 0; 0 0 cz]\n")
        f.write("surface_cell_mode = primitive_surface_cell_attempted\n")
        f.write(f"primitive_surface_check = {primitive_ok}\n")
        f.write(f"primitive_surface_note = {primitive_note}\n")
        f.write(f"submitted = {submitted}\n")


# =========================================================
# slab_summary.csv
# =========================================================
def init_summary_csv(csv_path: Path):
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "path",
            "surface_hkl",
            "termination_index",
            "termination_top",
            "termination_bottom",
            "requested_layers",
            "actual_detected_layers",
            "supercell_label",
            "supercell_mode",
            "supercell_matrix2d",
            "fixed_bottom_layers",
            "submitted",
            "n_atoms",
            "lattice_a",
            "lattice_b",
            "lattice_c",
            "primitive_surface_check",
            "primitive_surface_note",
        ])


def append_summary_csv(
    csv_path: Path,
    workdir: Path,
    hkl,
    term_info,
    requested_layers,
    actual_detected_layers,
    supercell_label,
    supercell_mode,
    supercell_matrix2d,
    fixed_bottom_layers,
    submitted,
    structure: Structure,
    primitive_ok,
    primitive_note,
):
    with csv_path.open("a", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            str(workdir.resolve()),
            hkl_to_str(hkl),
            term_info["index"],
            term_info["top_formula"],
            term_info["bottom_formula"],
            requested_layers,
            actual_detected_layers,
            supercell_label,
            supercell_mode,
            f"[[{supercell_matrix2d[0,0]},{supercell_matrix2d[0,1]}],[{supercell_matrix2d[1,0]},{supercell_matrix2d[1,1]}]]",
            fixed_bottom_layers,
            submitted,
            len(structure.sites),
            f"{structure.lattice.abc[0]:.6f}",
            f"{structure.lattice.abc[1]:.6f}",
            f"{structure.lattice.abc[2]:.6f}",
            primitive_ok,
            primitive_note,
        ])


# =========================================================
# 主程序
# =========================================================
def main():
    current_dir = Path.cwd()
    poscar_path = current_dir / "POSCAR"

    if not poscar_path.is_file():
        print("错误：当前目录下未找到 POSCAR 文件。")
        return

    if not POTCAR_ROOT.is_dir():
        print(f"错误：POTCAR 根目录不存在：{POTCAR_ROOT}")
        return

    print("========== 表面 slab 结构生成脚本 ==========")
    print(f"当前目录: {current_dir}")
    print(f"读取文件: {poscar_path.name}")

    original_structure = Structure.from_file(str(poscar_path))
    original_element_order = get_poscar_element_order_from_file(poscar_path)

    print("\n请输入对称分析 symprec（Å）")
    print("建议：0.01；若结构噪声较大可尝试 0.1")
    symprec = ask_float("symprec = ")

    conv_structure, prim_structure, symm_info = standardize_structures(original_structure, symprec=symprec)

    print("\n对称性分析结果：")
    print(f"  空间群: {symm_info['space_group_symbol']} ({symm_info['space_group_number']})")
    print(f"  晶系:   {symm_info['crystal_system']}")
    print(f"  点阵类型: {symm_info['lattice_type']}")

    print("\n请输入需要列出的最大 Miller 指数")
    print("例如输入 3，则会分析到 (3 3 3) 范围内的对称不等价表面")
    max_miller = ask_int("max_miller = ")

    inequivalent_hkls = get_symmetrically_distinct_miller_indices(conv_structure, max_miller)

    if not inequivalent_hkls:
        print("未找到对称不等价表面。")
        return

    print("\n对称不等价表面列表：")
    print("（注意：这里列出的是在给定 max_miller 范围内的对称不等价表面）")
    for hkl in inequivalent_hkls:
        print(f"  {hkl_to_str(hkl)}   -> {hkl}")

    chosen_hkls = ask_target_surfaces(inequivalent_hkls)

    print("\n接下来设置 VASP 输入参数：")
    print("reciprocal lattice vectors 包含 2π；kspacing 单位为 Å^-1，数值越小 mesh 越密。")
    print("结构优化建议：半导体 L_i*N_i≈15 -> 0.42；金属 L_i*N_i≈25 -> 0.25。")
    print("Surface slab 的真空方向继续固定为 k = 1。")
    kspacing = ask_float("请输入 reciprocal-space spacing（Å^-1，例如 0.42 或 0.25）: ")
    queue_name = ask_queue_name()

    supercell_mode_info = ask_supercell_mode()

    if not supercell_mode_info["enabled"]:
        supercell_mode_info = {
            "enabled": False,
            "mode": None,
            "matrix2d": np.array([[1, 0], [0, 1]], dtype=int),
            "label": "1x1",
        }
    elif supercell_mode_info["mode"] == "diagonal":
        m, label = ask_diagonal_supercell()
        supercell_mode_info["matrix2d"] = m
        supercell_mode_info["label"] = label
    else:
        print("\n命名超胞和 matrix2d 将针对每个表面分别判断当前 1x1 表面基矢后再输入。")

    print("\n是否给 POSCAR 加 Selective dynamics，并固定底部若干层？")
    print("输入 0 表示不固定任何层")
    print("输入 1 表示固定最下面 1 层")
    print("输入 2 表示固定最下面 2 层")
    fixed_bottom_layers = ask_int("请输入固定底部层数: ", allow_zero=True)

    submit_answer = ask_yes_no("\n是否在生成后自动提交计算任务？请输入 yes 或 no: ")
    do_submit = (submit_answer == "yes")

    out_root = current_dir / "generated_surface_slabs"
    out_root.mkdir(exist_ok=True)

    summary_csv = out_root / "slab_summary.csv"
    init_summary_csv(summary_csv)

    bulk_dir = out_root / "bulk_standardized"
    bulk_dir.mkdir(exist_ok=True)
    Poscar(conv_structure).write_file(str(bulk_dir / "POSCAR_conventional"))
    Poscar(prim_structure).write_file(str(bulk_dir / "POSCAR_primitive"))
    CifWriter(conv_structure).write_file(str(bulk_dir / "bulk_standardized_conventional.cif"))
    CifWriter(prim_structure).write_file(str(bulk_dir / "bulk_standardized_primitive.cif"))
    XYZ(conv_structure).write_file(str(bulk_dir / "bulk_standardized_conventional.xyz"))
    XYZ(prim_structure).write_file(str(bulk_dir / "bulk_standardized_primitive.xyz"))

    created_count = 0
    submit_count = 0

    for hkl in chosen_hkls:
        print("\n" + "=" * 60)
        print(f"开始处理表面: {hkl_to_str(hkl)}")

        try:
            candidates = get_termination_candidates(
                conv_structure=conv_structure,
                hkl=hkl,
                probe_layers=8,
                vacuum=VACUUM_THICKNESS,
            )
        except Exception as e:
            print(f"终结面枚举失败，跳过表面 {hkl_to_str(hkl)}: {e}")
            continue

        if not candidates:
            print(f"表面 {hkl_to_str(hkl)} 未枚举到可用终结面，跳过。")
            continue

        try:
            supercell_info = resolve_supercell_choice_for_surface(
                conv_structure=conv_structure,
                hkl=hkl,
                supercell_mode_info=supercell_mode_info,
            )
        except Exception as e:
            print(f"supercell 设置失败，跳过表面 {hkl_to_str(hkl)}: {e}")
            continue

        selected_terms = ask_termination_selection(candidates, hkl)
        layer_list = ask_layer_list()

        for term_info in selected_terms:
            term_idx = term_info["index"]
            shift = term_info["shift"]

            for layers in layer_list:
                try:
                    slab = make_single_slab(
                        conv_structure=conv_structure,
                        hkl=hkl,
                        layers=layers,
                        shift=shift,
                        vacuum=VACUUM_THICKNESS,
                    )

                    slab = apply_surface_supercell_2d_matrix(slab, supercell_info["matrix2d"])

                    slab = orthogonalize_slab_cell_and_set_vacuum(
                        slab,
                        vacuum_thickness=VACUUM_THICKNESS,
                        bottom_surface_z=BOTTOM_SURFACE_Z,
                    )

                    selective_dynamics = get_selective_dynamics_flags(
                        slab,
                        fixed_bottom_layers=fixed_bottom_layers,
                        z_tol=0.35,
                    )

                    slab, selective_dynamics = reorder_structure_by_element_and_z(
                        slab,
                        element_order=original_element_order,
                        selective_dynamics=selective_dynamics,
                    )

                    _, actual_n_layers = assign_layer_indices_by_z(slab, z_tol=0.35)

                    primitive_ok, primitive_note = check_surface_primitive_xy(
                        slab,
                        top_n_layers=3,
                        z_tol=0.35,
                        xy_tol=1e-3,
                        max_denominator=4,
                    )

                    hkl_name = hkl_to_str(hkl)
                    term_name = f"termination_{term_idx}"
                    layer_name = f"{layers}_layers"
                    sc_name = format_supercell_dir_label(supercell_info)

                    workdir = out_root / f"surface_{hkl_name}" / term_name / layer_name / sc_name
                    workdir.mkdir(parents=True, exist_ok=True)

                    generated_poscar = write_structure_files(
                        workdir,
                        slab,
                        selective_dynamics=selective_dynamics,
                    )

                    write_layer_visualization_files(
                        workdir,
                        slab,
                        selective_dynamics=selective_dynamics,
                        z_tol=0.35,
                    )

                    write_incar(workdir)
                    write_kpoints(workdir, slab, kspacing)
                    build_potcar_from_poscar(workdir, generated_poscar)
                    write_lsf_script(workdir, queue_name)

                    write_metadata(
                        workdir=workdir,
                        source_poscar=poscar_path,
                        symm_info=symm_info,
                        hkl=hkl,
                        term_info=term_info,
                        layers=layers,
                        supercell_label=supercell_info["label"],
                        supercell_mode=supercell_info["mode"] if supercell_info["enabled"] else "none",
                        supercell_matrix2d=supercell_info["matrix2d"],
                        fixed_bottom_layers=fixed_bottom_layers,
                        submitted=do_submit,
                        actual_n_layers=actual_n_layers,
                        primitive_ok=primitive_ok,
                        primitive_note=primitive_note,
                    )

                    append_summary_csv(
                        csv_path=summary_csv,
                        workdir=workdir,
                        hkl=hkl,
                        term_info=term_info,
                        requested_layers=layers,
                        actual_detected_layers=actual_n_layers,
                        supercell_label=supercell_info["label"],
                        supercell_mode=supercell_info["mode"] if supercell_info["enabled"] else "none",
                        supercell_matrix2d=supercell_info["matrix2d"],
                        fixed_bottom_layers=fixed_bottom_layers,
                        submitted=do_submit,
                        structure=slab,
                        primitive_ok=primitive_ok,
                        primitive_note=primitive_note,
                    )

                    print(
                        f"[成功] surface={hkl_name}, term={term_idx}, "
                        f"layers={layers}, supercell={sc_name}, "
                        f"fixed_bottom_layers={fixed_bottom_layers}, "
                        f"actual_layers={actual_n_layers}, "
                        f"primitive_surface={primitive_ok}"
                    )
                    created_count += 1

                    if do_submit:
                        submit_job_if_requested(workdir, do_submit=True)
                        submit_count += 1

                except Exception as e:
                    print(
                        f"[失败] surface={hkl_to_str(hkl)}, "
                        f"term={term_idx}, layers={layers} -> {e}"
                    )

    print("\n" + "=" * 60)
    print("全部处理完成。")
    print(f"总共生成结构数: {created_count}")
    if do_submit:
        print(f"尝试提交任务数: {submit_count}")
    print(f"总表 CSV: {summary_csv.resolve()}")
    print(f"输出目录: {out_root.resolve()}")


if __name__ == "__main__":
    main()
