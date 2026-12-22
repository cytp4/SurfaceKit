#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import math
import csv
import json
import shutil
import subprocess
import itertools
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
        return {"enabled": False, "mode": None, "matrix2d": np.array([[1, 0], [0, 1]], dtype=int), "label": "1x1"}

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


def ask_diagonal_supercell(structure=None):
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
            label = f"{n1}x{n2}"
            preview = preview_surface_info_for_matrix(structure, m) if structure is not None else None
            if preview is not None:
                print_supercell_preview(m, m, preview, "current_basis_direct (diagonal)")
                if ask_yes_no("是否确认采用这个 supercell？请输入 yes 或 no: ") != "yes":
                    print("请重新输入 diagonal supercell。")
                    continue
            return m, label
        except ValueError:
            print("输入格式错误，请重新输入。")


def get_abstract_2d_basis(lattice_class: str, angle_tag: str | None):
    if lattice_class == "hexagonal-like":
        if angle_tag == "60":
            return np.array([[1.0, 0.0], [0.5, math.sqrt(3.0) / 2.0]], dtype=float)
        if angle_tag == "120":
            return np.array([[1.0, 0.0], [-0.5, math.sqrt(3.0) / 2.0]], dtype=float)
    if lattice_class == "square-like":
        return np.array([[1.0, 0.0], [0.0, 1.0]], dtype=float)
    raise ValueError(f"不支持的二维基矢类型: lattice_class={lattice_class}, angle_tag={angle_tag}")


def get_2d_cell_metrics_from_basis_and_matrix(basis2d: np.ndarray, matrix2d: np.ndarray):
    cell = np.dot(np.array(matrix2d, dtype=float), np.array(basis2d, dtype=float))
    v1 = cell[0]
    v2 = cell[1]
    l1 = float(np.linalg.norm(v1))
    l2 = float(np.linalg.norm(v2))
    if l1 < 1e-12 or l2 < 1e-12:
        raise ValueError("二维超胞基矢长度过小，无法计算度量。")
    cosang = np.dot(v1, v2) / (l1 * l2)
    cosang = max(-1.0, min(1.0, float(cosang)))
    angle = float(math.degrees(math.acos(cosang)))
    area = float(abs(np.cross(v1, v2)))
    return {
        "a_len": l1,
        "b_len": l2,
        "angle_deg": angle,
        "area": area,
    }


def canonical_hex_matrix_preserves_hex_shape(matrix2d: np.ndarray, tol_len=1e-8, tol_ang=1e-8):
    basis60 = get_abstract_2d_basis("hexagonal-like", "60")
    metrics = get_2d_cell_metrics_from_basis_and_matrix(basis60, matrix2d)
    return abs(metrics["a_len"] - metrics["b_len"]) <= tol_len and abs(metrics["angle_deg"] - 60.0) <= tol_ang


def choose_hex_current_matrix_by_search(canonical_matrix2d: np.ndarray, current_angle_tag: str):
    canonical = np.array(canonical_matrix2d, dtype=int)
    canonical, det_target = validate_matrix2d(canonical)

    if current_angle_tag == "60":
        return canonical
    if current_angle_tag != "120":
        raise ValueError(f"当前 hexagonal-like 表面的 angle_tag 非法: {current_angle_tag}")

    basis60 = get_abstract_2d_basis("hexagonal-like", "60")
    basis120 = get_abstract_2d_basis("hexagonal-like", "120")

    target = get_2d_cell_metrics_from_basis_and_matrix(basis60, canonical)
    target_angle = target["angle_deg"]
    candidate_target_angles = [target_angle]
    supplementary = 180.0 - target_angle
    if abs(supplementary - target_angle) > 1e-10:
        candidate_target_angles.append(supplementary)

    ref_angle = 120.0
    candidate_target_angles = sorted(candidate_target_angles, key=lambda ang: abs(ang - ref_angle))

    max_entry = int(np.max(np.abs(canonical)))
    bound = max(4, max_entry + abs(det_target) + 2)

    best = None
    best_key = None

    for m11 in range(-bound, bound + 1):
        for m12 in range(-bound, bound + 1):
            for m21 in range(-bound, bound + 1):
                for m22 in range(-bound, bound + 1):
                    cand = np.array([[m11, m12], [m21, m22]], dtype=int)
                    det = int(round(np.linalg.det(cand)))
                    if det != det_target:
                        continue

                    try:
                        metrics = get_2d_cell_metrics_from_basis_and_matrix(basis120, cand)
                    except Exception:
                        continue

                    length_score = abs(metrics["a_len"] - target["a_len"]) + abs(metrics["b_len"] - target["b_len"])
                    swap_length_score = abs(metrics["a_len"] - target["b_len"]) + abs(metrics["b_len"] - target["a_len"])
                    length_score = min(length_score, swap_length_score)
                    angle_score = min(abs(metrics["angle_deg"] - ang) for ang in candidate_target_angles)
                    area_score = abs(metrics["area"] - target["area"])

                    max_abs = int(np.max(np.abs(cand)))
                    sum_abs = int(np.sum(np.abs(cand)))
                    sign_penalty = 0
                    if cand[0, 0] < 0:
                        sign_penalty += 1
                    if cand[1, 1] < 0:
                        sign_penalty += 1

                    key = (
                        round(length_score, 12),
                        round(angle_score, 12),
                        round(area_score, 12),
                        sign_penalty,
                        max_abs,
                        sum_abs,
                        abs(cand[0, 1]),
                        abs(cand[1, 0]),
                    )
                    if best is None or key < best_key:
                        best = cand.copy()
                        best_key = key

    if best is None:
        raise ValueError("无法为当前 120° 六角基矢找到与输入矩阵对应的等价二维超胞矩阵。")

    tol_len = 1e-8
    tol_ang = 1e-8
    tol_area = 1e-8
    if best_key[0] > tol_len or best_key[1] > tol_ang or best_key[2] > tol_area:
        raise ValueError(
            "无法可靠地把输入的 60° 六角矩阵转换到当前 120° 基矢。"
            f" best_length_error={best_key[0]}, best_angle_error={best_key[1]}, best_area_error={best_key[2]}"
        )

    return best


def convert_hex_matrix_from_canonical_60_to_current_basis(matrix2d: np.ndarray, basis_angle_tag):
    m = np.array(matrix2d, dtype=int)
    if basis_angle_tag == "120":
        return choose_hex_current_matrix_by_search(m, basis_angle_tag)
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
        print("以下 canonical 矩阵按表面科学中常用的 60° 六角基矢记号给出。")
        print("程序会根据当前 1x1 slab 的实际基矢自动换算为实际应用矩阵，并给出预览。")

    for k, (name, canonical_mtx) in options.items():
        applied_mtx = canonical_mtx.copy()
        if lattice_class == "hexagonal-like":
            applied_mtx = convert_hex_matrix_from_canonical_60_to_current_basis(canonical_mtx, angle_tag)
            print(f"  {k}. {name}   canonical = {matrix2d_to_text(canonical_mtx)}   applied = {matrix2d_to_text(applied_mtx)}")
        else:
            print(f"  {k}. {name}   matrix = {matrix2d_to_text(applied_mtx)}")

    print(f"  {len(options)+1}. custom_matrix")

    while True:
        s = input("请输入编号: ").strip()
        if s in options:
            name, canonical_mtx = options[s]
            applied_mtx = canonical_mtx.copy()
            convention_key = "current_basis_direct"
            convention_desc = "current_basis_direct"
            if lattice_class == "hexagonal-like":
                applied_mtx = convert_hex_matrix_from_canonical_60_to_current_basis(canonical_mtx, angle_tag)
                convention_key = "canonical_hex_60"
                convention_desc = f"named hex cell: canonical_hex_60 -> current {angle_tag}° basis"
            applied_mtx, det = validate_matrix2d(applied_mtx)
            preview = preview_surface_info_for_matrix(structure, applied_mtx)
            print_supercell_preview(canonical_mtx, applied_mtx, preview, convention_desc)
            if ask_yes_no("是否确认采用这个 supercell？请输入 yes 或 no: ") == "yes":
                enforce_hex_shape = (lattice_class == "hexagonal-like")
                return {
                    "matrix2d": np.array(applied_mtx, dtype=int),
                    "label": name,
                    "enforce_hex_shape": enforce_hex_shape,
                    "canonical_matrix2d": np.array(canonical_mtx, dtype=int),
                    "basis_dependent_resolution": (lattice_class == "hexagonal-like"),
                    "canonical_basis_kind": "hex60" if lattice_class == "hexagonal-like" else "current_basis",
                    "input_matrix2d": np.array(canonical_mtx, dtype=int),
                    "convention_key": convention_key,
                    "convention_desc": convention_desc,
                    "preview": preview,
                }
            print("请重新选择超胞。")
            continue
        if s == str(len(options) + 1):
            return ask_matrix2d_supercell(structure)
        print("输入无效，请重新输入。")


def validate_matrix2d(m):
    det = int(round(np.linalg.det(m)))
    if det == 0:
        raise ValueError("二维超胞矩阵行列式为 0，不合法。")
    if det < 0:
        m = np.array([m[0], -m[1]], dtype=int)
        det = int(round(np.linalg.det(m)))
    return m, det


def matrix2d_to_text(m: np.ndarray) -> str:
    m = np.array(m, dtype=int)
    return f"[[{m[0,0]}, {m[0,1]}], [{m[1,0]}, {m[1,1]}]]"


def preview_surface_info_for_matrix(ref_slab: Structure, applied_matrix2d: np.ndarray) -> dict:
    slab_tmp = ref_slab.copy()
    slab_tmp = apply_surface_supercell_2d_matrix(slab_tmp, applied_matrix2d)
    metrics = get_surface_cell_metrics(slab_tmp)
    lattice_class, a_len, b_len, angle, angle_tag = classify_surface_2d_lattice(slab_tmp)
    return {
        "slab": slab_tmp,
        "a": float(a_len),
        "b": float(b_len),
        "gamma": float(angle),
        "area": float(metrics["area"]),
        "lattice_class": lattice_class,
        "angle_tag": angle_tag,
    }


def print_supercell_preview(input_matrix2d: np.ndarray, applied_matrix2d: np.ndarray, preview: dict, convention_desc: str):
    print("\n超胞矩阵预览：")
    print(f"  输入约定 = {convention_desc}")
    print(f"  输入矩阵 = {matrix2d_to_text(input_matrix2d)}")
    print(f"  实际应用矩阵 = {matrix2d_to_text(applied_matrix2d)}")
    print(f"  预测 det = {int(round(abs(np.linalg.det(applied_matrix2d))))}")
    print("  预测 supercell 面内晶格信息：")
    print(f"    |a1| = {preview['a']:.6f} Å")
    print(f"    |a2| = {preview['b']:.6f} Å")
    print(f"    angle = {preview['gamma']:.3f}°")
    print(f"    area = {preview['area']:.6f} Å^2")
    print(f"    二维晶格类型 = {preview['lattice_class']}")
    print(f"    primitive cell angle tag = {preview['angle_tag']}")


def assert_supercell_matches_preview(slab_after_apply: Structure, preview: dict | None, tol_len: float = 1e-6, tol_ang: float = 1e-5):
    if preview is None:
        return
    lattice_class, a_len, b_len, angle, angle_tag = classify_surface_2d_lattice(slab_after_apply)
    metrics = get_surface_cell_metrics(slab_after_apply)
    mismatch = (
        abs(float(a_len) - float(preview["a"])) > tol_len
        or abs(float(b_len) - float(preview["b"])) > tol_len
        or abs(float(angle) - float(preview["gamma"])) > tol_ang
        or abs(float(metrics["area"]) - float(preview["area"])) > max(1e-6, tol_len * max(1.0, float(preview["area"])))
        or lattice_class != preview["lattice_class"]
        or angle_tag != preview["angle_tag"]
    )
    if mismatch:
        lines = [
            "supercell 预览与实际应用结果不一致。",
            f"preview: a={preview['a']:.6f}, b={preview['b']:.6f}, angle={preview['gamma']:.6f}, area={preview['area']:.6f}, class={preview['lattice_class']}, angle_tag={preview['angle_tag']}",
            f"actual : a={a_len:.6f}, b={b_len:.6f}, angle={angle:.6f}, area={metrics['area']:.6f}, class={lattice_class}, angle_tag={angle_tag}",
        ]
        raise RuntimeError("\n".join(lines))


def normalize_hexagonal_surface_basis_to_120(slab: Structure, source_label: str = ""):
    """Normalize hexagonal-like 1x1 surface cells to a 120° in-plane primitive basis.

    等价六角表面有时会被 pymatgen / slab 生成流程表示为 60° primitive 基矢，
    有时又表示为 120° primitive 基矢。若直接在当前基矢上解释 matrix2d，
    同一个输入矩阵可能在不同 layer/termination 下对应不同物理超胞。
    因此这里先把 hexagonal-like 的 1x1 slab 统一到 120° 约定，再进行 supercell 解析和应用。
    """
    lattice_class, a_len, b_len, angle, angle_tag = classify_surface_2d_lattice(slab)
    metrics0 = get_surface_cell_metrics(slab)
    meta = {
        "was_hexagonal_like": bool(lattice_class == "hexagonal-like"),
        "changed": False,
        "normalization_matrix2d": None,
        "before": {
            "a_len": float(a_len),
            "b_len": float(b_len),
            "angle_deg": float(angle),
            "area": float(metrics0["area"]),
            "lattice_class": lattice_class,
            "angle_tag": angle_tag,
        },
        "after": None,
    }

    if lattice_class != "hexagonal-like":
        meta["after"] = dict(meta["before"])
        return slab, meta

    print("\n检测到当前 1x1 表面为 hexagonal-like。")
    if source_label:
        print(f"来源: {source_label}")
    print("为避免等价的 60° / 120° primitive 基矢切换导致 supercell 输入歧义，")
    print("程序会先把 hexagonal-like 的 1x1 表面面内基矢统一规范到 120° 约定。")

    if angle_tag == "120":
        print("当前 1x1 表面基矢已经是 120° 约定，无需换算。")
        meta["after"] = dict(meta["before"])
        return slab, meta

    if angle_tag != "60":
        raise RuntimeError(
            f"hexagonal-like 表面的 primitive cell angle tag 异常: {angle_tag}。"
            "当前版本要求六角表面在 supercell 输入前可被统一到 120° 约定。"
        )

    trial_mats = [
        np.array([[1, 0], [-1, 1]], dtype=int),
        np.array([[1, -1], [0, 1]], dtype=int),
    ]
    slab_norm = None
    used_m = None
    after_info = None
    for m in trial_mats:
        slab_try = apply_surface_supercell_2d_matrix(slab.copy(), m)
        cls1, a1, b1, ang1, tag1 = classify_surface_2d_lattice(slab_try)
        if cls1 == "hexagonal-like" and tag1 == "120":
            slab_norm = slab_try
            used_m = m
            metrics1 = get_surface_cell_metrics(slab_try)
            after_info = {
                "a_len": float(a1),
                "b_len": float(b1),
                "angle_deg": float(ang1),
                "area": float(metrics1["area"]),
                "lattice_class": cls1,
                "angle_tag": tag1,
            }
            break

    if slab_norm is None or used_m is None or after_info is None:
        raise RuntimeError("无法把当前 hexagonal-like 1x1 表面基矢稳定规范到 120° 约定。")

    meta["changed"] = True
    meta["normalization_matrix2d"] = used_m.tolist()
    meta["after"] = after_info

    print("已将 1x1 表面基矢从 60° 约定规范到 120° 约定。")
    print(f"  规范化矩阵 = {matrix2d_to_text(used_m)}")
    print(f"  规范化前: |a1| = {a_len:.6f} Å, |a2| = {b_len:.6f} Å, angle = {angle:.3f}°, angle_tag = {angle_tag}")
    print(f"  规范化后: |a1| = {after_info['a_len']:.6f} Å, |a2| = {after_info['b_len']:.6f} Å, angle = {after_info['angle_deg']:.3f}°, angle_tag = {after_info['angle_tag']}")

    return slab_norm, meta


def ask_matrix2d_supercell(structure=None):
    lattice_class = None
    angle_tag = None
    convention_key = "current_basis_direct"
    convention_desc = "current_basis_direct"

    if structure is not None:
        lattice_class, a_len, b_len, angle, angle_tag = classify_surface_2d_lattice(structure)
        print("\n当前 1x1 表面面内晶格信息：")
        print(f"  类型: {lattice_class}")
        print(f"  |a1| = {a_len:.6f} Å, |a2| = {b_len:.6f} Å, angle = {angle:.3f}°")
        if lattice_class == "hexagonal-like":
            current_basis_desc = f"当前显示的 a1, a2 基矢（夹角 {angle:.3f}°）"
            if angle_tag == "120":
                canonical_desc = "canonical_hex_60：按文献中常见的六角 60° 约定输入；程序会自动转换到当前 120° primitive 基矢"
            else:
                canonical_desc = "canonical_hex_60：按文献中常见的六角 60° 约定输入；当前基矢本身即为 60° 表示，因此不会额外转换"
            print("\n当前表面为 hexagonal-like。请选择 matrix2d 的输入约定：")
            print(f"  1. {canonical_desc}")
            print(f"  2. current_basis_direct：直接按{current_basis_desc}输入；程序不做转换")
            while True:
                ck = input("请输入编号 [1]: ").strip() or "1"
                if ck in ("1", "2"):
                    break
                print("请输入 1 或 2。")
            if ck == "1":
                convention_key = "canonical_hex_60"
                convention_desc = f"canonical_hex_60 -> current {angle_tag}° basis" if angle_tag == "120" else "canonical_hex_60 (current basis already 60°)"
            else:
                convention_key = "current_basis_direct"
                convention_desc = f"current_basis_direct (current displayed basis angle = {angle:.3f}°)"
        else:
            print("matrix2d 输入将直接按当前 1x1 表面基矢解释。")

    while True:
        raw = input("请输入 m11 m12 m21 m22，例如 2 1 -1 3: ").strip().split()
        if len(raw) != 4:
            print("请输入 4 个整数，例如：2 1 -1 3")
            continue
        try:
            m11, m12, m21, m22 = map(int, raw)
            input_m = np.array([[m11, m12], [m21, m22]], dtype=int)
            applied_m = input_m.copy()
            enforce_hex_shape = False
            basis_dependent_resolution = False
            canonical_basis_kind = "current_basis"

            if structure is not None and lattice_class == "hexagonal-like" and convention_key == "canonical_hex_60":
                enforce_hex_shape = canonical_hex_matrix_preserves_hex_shape(input_m)
                applied_m = convert_hex_matrix_from_canonical_60_to_current_basis(input_m, angle_tag)
                basis_dependent_resolution = True
                canonical_basis_kind = "hex60"

            applied_m, det = validate_matrix2d(applied_m)
            preview = preview_surface_info_for_matrix(structure, applied_m) if structure is not None else None
            if preview is not None:
                print_supercell_preview(input_m, applied_m, preview, convention_desc)
                if lattice_class == "hexagonal-like" and convention_key == "current_basis_direct":
                    print(f"  说明：你当前选择的是按显示出来的 {angle:.3f}° 基矢直接解释矩阵；因此结果应以这里的预览为准。")
                if ask_yes_no("是否确认采用这个 supercell？请输入 yes 或 no: ") != "yes":
                    print("请重新输入 supercell 矩阵。")
                    continue

            label = f"matrix_[{applied_m[0,0]},{applied_m[0,1]};{applied_m[1,0]},{applied_m[1,1]}]_det{det}"
            return {
                "matrix2d": np.array(applied_m, dtype=int),
                "label": label,
                "enforce_hex_shape": enforce_hex_shape,
                "canonical_matrix2d": np.array(input_m, dtype=int),
                "basis_dependent_resolution": basis_dependent_resolution,
                "canonical_basis_kind": canonical_basis_kind,
                "input_matrix2d": np.array(input_m, dtype=int),
                "convention_key": convention_key,
                "convention_desc": convention_desc,
                "preview": preview,
            }
        except Exception as e:
            print(f"输入无效：{e}")


def resolve_supercell_choice(base_slab_for_classification: Structure):
    mode_info = ask_supercell_mode()

    if not mode_info["enabled"]:
        return mode_info

    if mode_info["mode"] == "diagonal":
        m, label = ask_diagonal_supercell(base_slab_for_classification)
        mode_info["matrix2d"] = m
        mode_info["label"] = label
        mode_info["enforce_hex_shape"] = False
        mode_info["canonical_matrix2d"] = np.array(m, dtype=int)
        mode_info["basis_dependent_resolution"] = False
        mode_info["canonical_basis_kind"] = "current_basis"
        mode_info["input_matrix2d"] = np.array(m, dtype=int)
        mode_info["convention_key"] = "current_basis_direct"
        mode_info["convention_desc"] = "current_basis_direct (diagonal)"
        mode_info["preview"] = preview_surface_info_for_matrix(base_slab_for_classification, m)
        return mode_info

    if mode_info["mode"] == "named_surface_cell":
        selection = ask_named_supercell(base_slab_for_classification)
        mode_info.update(selection)
        return mode_info

    if mode_info["mode"] == "matrix2d":
        selection = ask_matrix2d_supercell(base_slab_for_classification)
        mode_info.update(selection)
        return mode_info

    raise ValueError("未知 supercell 模式。")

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
    preview_slab, _hex_norm_meta = normalize_hexagonal_surface_basis_to_120(
        preview_slab,
        source_label=f"reference slab for surface {hkl_to_str(hkl)}",
    )
    return preview_slab



def resolve_supercell_choice_for_surface(conv_structure: Structure, hkl, supercell_mode_info):
    if not supercell_mode_info["enabled"]:
        return {
            "enabled": False,
            "mode": None,
            "matrix2d": np.array([[1, 0], [0, 1]], dtype=int),
            "label": "1x1",
            "enforce_hex_shape": False,
            "canonical_matrix2d": np.array([[1, 0], [0, 1]], dtype=int),
            "basis_dependent_resolution": False,
            "canonical_basis_kind": "current_basis",
            "input_matrix2d": np.array([[1, 0], [0, 1]], dtype=int),
            "convention_key": "current_basis_direct",
            "convention_desc": "none",
            "preview": None,
        }

    mode = supercell_mode_info["mode"]

    if mode == "diagonal":
        return {
            "enabled": True,
            "mode": mode,
            "matrix2d": np.array(supercell_mode_info["matrix2d"], dtype=int),
            "label": supercell_mode_info["label"],
            "enforce_hex_shape": supercell_mode_info.get("enforce_hex_shape", False),
            "canonical_matrix2d": np.array(supercell_mode_info.get("canonical_matrix2d", supercell_mode_info["matrix2d"]), dtype=int),
            "basis_dependent_resolution": False,
            "canonical_basis_kind": "current_basis",
        }

    ref_slab = build_reference_slab_for_supercell(
        conv_structure=conv_structure,
        hkl=hkl,
        vacuum=VACUUM_THICKNESS,
    )

    print("\n" + "-" * 60)
    print(f"为表面 {hkl_to_str(hkl)} 选择 supercell。")

    if mode == "named_surface_cell":
        selection = ask_named_supercell(ref_slab)
        out = {"enabled": True, "mode": mode}
        out.update(selection)
        return out

    if mode == "matrix2d":
        selection = ask_matrix2d_supercell(ref_slab)
        out = {"enabled": True, "mode": mode}
        out.update(selection)
        return out

    raise ValueError("未知 supercell 模式。")

def complete_supercell_info_defaults(info: dict) -> dict:
    out = dict(info)
    m = np.array(out.get("matrix2d", [[1, 0], [0, 1]]), dtype=int)
    out.setdefault("matrix2d", m)
    out.setdefault("input_matrix2d", np.array(out.get("canonical_matrix2d", m), dtype=int))
    out.setdefault("convention_key", "current_basis_direct")
    out.setdefault("convention_desc", "current_basis_direct")
    out.setdefault("preview", None)
    out.setdefault("enforce_hex_shape", False)
    out.setdefault("canonical_matrix2d", np.array(m, dtype=int))
    out.setdefault("basis_dependent_resolution", False)
    out.setdefault("canonical_basis_kind", "current_basis")
    return out


def resolve_matrix2d_for_actual_slab(actual_reference_slab_1x1: Structure, supercell_info: dict):
    supercell_info = complete_supercell_info_defaults(supercell_info)
    if not supercell_info.get("enabled", False):
        return np.array([[1, 0], [0, 1]], dtype=int)

    if not supercell_info.get("basis_dependent_resolution", False):
        return np.array(supercell_info["matrix2d"], dtype=int)

    canonical = np.array(supercell_info.get("canonical_matrix2d", supercell_info["matrix2d"]), dtype=int)
    basis_kind = supercell_info.get("canonical_basis_kind", "hex60")

    if basis_kind == "hex60":
        lattice_class, _, _, _, angle_tag = classify_surface_2d_lattice(actual_reference_slab_1x1)
        if lattice_class != "hexagonal-like":
            raise ValueError("当前 supercell 输入按六角 60° 基矢记号解释，但实际 slab 不是 hexagonal-like。")
        return convert_hex_matrix_from_canonical_60_to_current_basis(canonical, angle_tag)

    return np.array(canonical, dtype=int)

def lattice_points_in_2d_supercell_newfrac(matrix2d: np.ndarray, tol=1e-8):
    m = np.array(matrix2d, dtype=int)
    m, det_target = validate_matrix2d(m)
    inv_m = np.linalg.inv(m)

    corners = np.array([[0, 0], [1, 0], [0, 1], [1, 1]], dtype=float) @ m
    mins = np.floor(corners.min(axis=0)).astype(int) - 1
    maxs = np.ceil(corners.max(axis=0)).astype(int) + 1

    points = []
    seen = set()
    for i in range(mins[0], maxs[0] + 1):
        for j in range(mins[1], maxs[1] + 1):
            p = np.dot(np.array([i, j], dtype=float), inv_m)
            if p[0] >= -tol and p[0] < 1.0 - tol and p[1] >= -tol and p[1] < 1.0 - tol:
                key = (round(float(p[0] % 1.0), 12), round(float(p[1] % 1.0), 12))
                if key not in seen:
                    seen.add(key)
                    points.append(np.array([key[0], key[1]], dtype=float))

    if len(points) != det_target:
        raise ValueError(
            f"二维超胞平移点数与 det 不一致：det={det_target}, found={len(points)}。"
            f" 请检查 matrix2d={m.tolist()}"
        )

    points.sort(key=lambda x: (x[0], x[1]))
    return points


def apply_surface_supercell_2d_matrix(slab: Structure, matrix2d: np.ndarray):
    s = slab.copy()
    m = np.array(matrix2d, dtype=int)
    m, _ = validate_matrix2d(m)

    old_lat = np.array(s.lattice.matrix, dtype=float)
    new_a = m[0, 0] * old_lat[0] + m[0, 1] * old_lat[1]
    new_b = m[1, 0] * old_lat[0] + m[1, 1] * old_lat[1]
    new_c = old_lat[2].copy()
    new_lattice = Lattice(np.array([new_a, new_b, new_c], dtype=float))

    inv_m = np.linalg.inv(m)
    shifts_newfrac = lattice_points_in_2d_supercell_newfrac(m)

    new_species = []
    new_frac_coords = []
    site_props = {k: [] for k in s.site_properties}

    for idx, site in enumerate(s.sites):
        frac = np.array(site.frac_coords, dtype=float)
        base_xy = np.dot(frac[:2], inv_m)
        z = float(frac[2])

        for shift in shifts_newfrac:
            xy = base_xy + shift
            xy[0] = xy[0] % 1.0
            xy[1] = xy[1] % 1.0
            new_species.append(site.species)
            new_frac_coords.append([float(xy[0]), float(xy[1]), z])
            for k, values in s.site_properties.items():
                site_props[k].append(values[idx])

    return Structure(
        lattice=new_lattice,
        species=new_species,
        coords=new_frac_coords,
        coords_are_cartesian=False,
        to_unit_cell=True,
        site_properties=site_props if site_props else None,
    )


def format_supercell_dir_label(supercell_info):
    m = supercell_info["matrix2d"]
    m11, m12 = int(m[0, 0]), int(m[0, 1])
    m21, m22 = int(m[1, 0]), int(m[1, 1])

    base_label = supercell_info["label"]
    if supercell_info.get("mode") == "matrix2d":
        base_label = "matrix"

    return f"{base_label}_M_{m11}_{m12}_{m21}_{m22}"


def get_surface_cell_metrics(structure: Structure):
    a_vec = np.array(structure.lattice.matrix[0], dtype=float)
    b_vec = np.array(structure.lattice.matrix[1], dtype=float)
    a_len = float(np.linalg.norm(a_vec))
    b_len = float(np.linalg.norm(b_vec))
    cross = np.linalg.norm(np.cross(a_vec, b_vec))
    if a_len < 1e-12 or b_len < 1e-12:
        angle = float('nan')
    else:
        cosang = np.dot(a_vec, b_vec) / (a_len * b_len)
        cosang = max(-1.0, min(1.0, float(cosang)))
        angle = float(math.degrees(math.acos(cosang)))
    return {
        "a_len": a_len,
        "b_len": b_len,
        "angle_deg": angle,
        "area": float(cross),
    }


def validate_surface_supercell_result(reference_structure: Structure, target_structure: Structure, matrix2d: np.ndarray, label: str = "", enforce_hex_shape: bool = False):
    ref = get_surface_cell_metrics(reference_structure)
    tgt = get_surface_cell_metrics(target_structure)
    det = int(round(abs(np.linalg.det(np.array(matrix2d, dtype=float)))))

    if ref["area"] <= 1e-12:
        raise ValueError("参考 1x1 表面面积过小，无法检查 supercell。")

    ratio = tgt["area"] / ref["area"]
    if abs(ratio - det) > 1e-6:
        raise ValueError(
            f"supercell 面积倍率检查失败{(' (' + label + ')') if label else ''}: "
            f"expected_det={det}, actual_area_ratio={ratio:.10f}"
        )

    ref_class, _, _, ref_angle, ref_angle_tag = classify_surface_2d_lattice(reference_structure)
    if ref_class == "hexagonal-like" and enforce_hex_shape:
        if abs(tgt["a_len"] - tgt["b_len"]) > 1e-6:
            raise ValueError(
                f"hexagonal-like 表面 supercell 检查失败{(' (' + label + ')') if label else ''}: "
                f"|a1|={tgt['a_len']:.10f}, |a2|={tgt['b_len']:.10f} 应相等。"
            )
        if ref_angle_tag in ("60", "120") and abs(tgt["angle_deg"] - ref_angle) > 1e-6:
            raise ValueError(
                f"hexagonal-like 表面 supercell 检查失败{(' (' + label + ')') if label else ''}: "
                f"target angle 应与 1x1 表面一致，expected={ref_angle:.10f}, actual={tgt['angle_deg']:.10f}"
            )


def build_surface_cell_check(reference_structure: Structure, target_structure: Structure, matrix2d=None):
    ref = get_surface_cell_metrics(reference_structure)
    tgt = get_surface_cell_metrics(target_structure)
    area_ratio = float('nan')
    if ref["area"] > 1e-12:
        area_ratio = tgt["area"] / ref["area"]

    check = {
        "reference": ref,
        "target": tgt,
        "area_ratio_vs_reference_1x1": area_ratio,
    }
    if matrix2d is not None:
        det = int(round(np.linalg.det(np.array(matrix2d, dtype=float))))
        check["supercell_matrix2d"] = np.array(matrix2d, dtype=int).tolist()
        check["matrix2d_det"] = det
    return check


def print_surface_cell_check(label: str, check_info: dict):
    ref = check_info["reference"]
    tgt = check_info["target"]
    ratio = check_info["area_ratio_vs_reference_1x1"]

    print(f"\n[表面基矢检查] {label}")
    print(
        f"  参考 1x1: |a1| = {ref['a_len']:.6f} Å, |a2| = {ref['b_len']:.6f} Å, "
        f"angle = {ref['angle_deg']:.3f}°, area = {ref['area']:.6f} Å^2"
    )
    print(
        f"  当前 slab: |a1| = {tgt['a_len']:.6f} Å, |a2| = {tgt['b_len']:.6f} Å, "
        f"angle = {tgt['angle_deg']:.3f}°, area = {tgt['area']:.6f} Å^2"
    )
    if "supercell_matrix2d" in check_info:
        m = check_info["supercell_matrix2d"]
        det = check_info["matrix2d_det"]
        print(f"  matrix2d = {m}, det = {det}")
    print(f"  面积倍率（相对 1x1） = {ratio:.6f}")


def write_surface_cell_check_file(workdir: Path, check_info: dict):
    path = workdir / "surface_cell_check.txt"
    ref = check_info["reference"]
    tgt = check_info["target"]
    ratio = check_info["area_ratio_vs_reference_1x1"]
    with path.open("w", encoding="utf-8") as f:
        f.write("# Surface cell check\n")
        if "supercell_matrix2d" in check_info:
            f.write(f"matrix2d = {check_info['supercell_matrix2d']}\n")
            f.write(f"matrix2d_det = {check_info['matrix2d_det']}\n")
        f.write(
            "reference_1x1: "
            f"a1 = {ref['a_len']:.10f} A, a2 = {ref['b_len']:.10f} A, "
            f"angle = {ref['angle_deg']:.10f} deg, area = {ref['area']:.10f} A^2\n"
        )
        f.write(
            "current_slab: "
            f"a1 = {tgt['a_len']:.10f} A, a2 = {tgt['b_len']:.10f} A, "
            f"angle = {tgt['angle_deg']:.10f} deg, area = {tgt['area']:.10f} A^2\n"
        )
        f.write(f"area_ratio_vs_reference_1x1 = {ratio:.10f}\n")
    return path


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

# =========================================================
# 吸附相关辅助函数
# =========================================================
def ask_float_default(prompt: str, default: float, positive=True):
    while True:
        s = input(prompt).strip()
        if not s:
            return default
        try:
            v = float(s)
            if positive and v <= 0:
                print("请输入正数。")
                continue
            return v
        except ValueError:
            print("输入无效，请重新输入。")


def ask_menu_choice(title: str, options: dict):
    print(f"\n{title}")
    for k, v in options.items():
        print(f"  {k}. {v}")
    while True:
        s = input("请输入编号: ").strip()
        if s in options:
            return s
        print("输入无效，请重新输入。")


def sanitize_token(text: str):
    text = str(text).strip()
    text = re.sub(r"[^A-Za-z0-9_\-\.]+", "_", text)
    text = re.sub(r"_+", "_", text).strip("_")
    return text or "case"


def load_adsorption_tools():
    try:
        from pymatgen.analysis.adsorption import AdsorbateSiteFinder
        from pymatgen.core import Molecule
        return AdsorbateSiteFinder, Molecule
    except Exception as e:
        raise ImportError(
            "当前 pymatgen 环境中无法导入 adsorption 模块。\n"
            "请确认已安装完整的 pymatgen，并可正常导入 pymatgen.analysis.adsorption。\n"
            f"原始错误: {e}"
        )


def ask_main_mode():
    print("\n请选择工作模式：")
    print("  A. slab_mode  : 直接读取当前目录下命名好的表面 POSCAR 文件")
    print("  B. bulk_mode  : 读取当前目录下 bulk 的 POSCAR，并自动切不同表面")
    while True:
        s = input("请输入模式（A/B）: ").strip().upper()
        if s in ("A", "B"):
            return s
        print("请输入 A 或 B。")


def read_named_slab_poscar(current_dir: Path):
    print("\nslab_mode 需要读取当前目录下的表面 POSCAR 文件。")
    print("命名规则：POSCAR + 具体表面，例如：POSCAR111、POSCAR100、POSCAR211")
    print("如果指数中你想自行写成完整文件名，也可以直接输入 POSCAR111 这样的名字。")

    while True:
        raw = input("请输入表面后缀或文件名（例如 111 或 POSCAR111）: ").strip()
        if not raw:
            print("输入不能为空，请重新输入。")
            continue

        if raw.upper().startswith("POSCAR"):
            filename = raw
        else:
            filename = f"POSCAR{raw}"

        poscar_path = current_dir / filename
        if poscar_path.is_file():
            print(f"已读取表面文件: {poscar_path.name}")
            return poscar_path

        print(f"未在当前目录找到文件: {filename}")
        print("请检查 POSCAR 文件命名是否正确，然后重新输入。")


def get_layer_info(structure: Structure, z_tol=0.35):
    atom_to_layer, n_layers = assign_layer_indices_by_z(structure, z_tol=z_tol)
    layer_to_indices = {}
    for idx, layer in atom_to_layer.items():
        layer_to_indices.setdefault(layer, []).append(idx)

    layer_mean_z = {}
    for layer, indices in layer_to_indices.items():
        layer_mean_z[layer] = float(np.mean([structure[i].coords[2] for i in indices]))

    top_layer = n_layers if n_layers >= 1 else None
    second_layer = n_layers - 1 if n_layers >= 2 else None
    third_layer = n_layers - 2 if n_layers >= 3 else None

    return {
        "atom_to_layer": atom_to_layer,
        "n_layers": n_layers,
        "layer_to_indices": layer_to_indices,
        "layer_mean_z": layer_mean_z,
        "top_layer": top_layer,
        "second_layer": second_layer,
        "third_layer": third_layer,
        "top_indices": layer_to_indices.get(top_layer, []),
        "second_indices": layer_to_indices.get(second_layer, []),
        "third_indices": layer_to_indices.get(third_layer, []),
    }


def get_equivalent_groups(structure: Structure, symprec: float):
    try:
        sga = SpacegroupAnalyzer(structure, symprec=symprec, angle_tolerance=5)
        symm = sga.get_symmetrized_structure()
        groups = [sorted(list(g)) for g in symm.equivalent_indices]
        if groups:
            return groups
    except Exception:
        pass
    return [[i] for i in range(len(structure.sites))]


def get_inequivalent_indices_in_target_layer(structure: Structure, target_indices, symprec: float):
    target_set = set(target_indices)
    groups = get_equivalent_groups(structure, symprec=symprec)
    reps = []
    for group in groups:
        inter = sorted([i for i in group if i in target_set])
        if inter:
            reps.append(inter[0])
    reps = sorted(set(reps), key=lambda i: (structure[i].specie.symbol, structure[i].coords[2], i))
    return reps


def periodic_xy_distance_cart(structure: Structure, frac_a, frac_b):
    du = frac_a[0] - frac_b[0]
    dv = frac_a[1] - frac_b[1]
    du -= round(du)
    dv -= round(dv)

    a_vec = np.array(structure.lattice.matrix[0], dtype=float)
    b_vec = np.array(structure.lattice.matrix[1], dtype=float)
    vec = du * a_vec + dv * b_vec
    return float(np.linalg.norm(vec))


def classify_hollow_site(structure: Structure, cart_coord, layer_info, xy_tol=0.65):
    frac = structure.lattice.get_fractional_coords(cart_coord)
    frac[0] %= 1.0
    frac[1] %= 1.0

    second_indices = layer_info.get("second_indices", [])
    third_indices = layer_info.get("third_indices", [])

    def min_xy_dist(indices):
        if not indices:
            return 1e9
        dmin = 1e9
        for idx in indices:
            f2 = np.array(structure[idx].frac_coords, dtype=float)
            d = periodic_xy_distance_cart(structure, frac, f2)
            if d < dmin:
                dmin = d
        return dmin

    d2 = min_xy_dist(second_indices)
    d3 = min_xy_dist(third_indices)

    if d2 < xy_tol and d2 <= d3:
        return "hcp_hollow"
    if d3 < xy_tol and d3 < d2:
        return "fcc_hollow"
    return "hollow"


def normalize_site_label(site_type: str, cart_coord, structure: Structure, layer_info):
    if site_type == "hollow":
        return classify_hollow_site(structure, cart_coord, layer_info)
    return site_type


def build_single_atom_adsorbate_molecule(element_symbol: str):
    _, Molecule = load_adsorption_tools()
    return Molecule([element_symbol], [[0.0, 0.0, 0.0]])


def find_adsorption_sites_on_top_surface(slab: Structure, ads_element: str, adsorption_height: float):
    AdsorbateSiteFinder, _ = load_adsorption_tools()
    asf = AdsorbateSiteFinder(slab)
    raw_sites = asf.find_adsorption_sites(
        distance=adsorption_height,
        put_inside=True,
        symm_reduce=0.01,
        near_reduce=0.01,
        positions=("ontop", "bridge", "hollow"),
        no_obtuse_hollow=False,
    )

    ads_mol = build_single_atom_adsorbate_molecule(ads_element)
    layer_info = get_layer_info(slab)

    records = []
    counter = 1
    for raw_type in ("ontop", "bridge", "hollow"):
        coords_list = raw_sites.get(raw_type, [])
        for coord in coords_list:
            coord = np.array(coord, dtype=float)
            label = normalize_site_label(raw_type, coord, slab, layer_info)
            new_struct = asf.add_adsorbate(ads_mol, coord)
            frac = new_struct.lattice.get_fractional_coords(coord)
            records.append({
                "case_name": f"site_{counter:03d}_{sanitize_token(label)}",
                "site_label": label,
                "raw_site_type": raw_type,
                "cart_coord": coord.tolist(),
                "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
                "structure": new_struct,
            })
            counter += 1
    return records


def find_embedding_sites_between_top_two_layers(slab: Structure, ads_element: str):
    AdsorbateSiteFinder, _ = load_adsorption_tools()
    layer_info = get_layer_info(slab)
    if not layer_info.get("second_indices"):
        raise ValueError("当前 slab 无法识别次表面层，不能执行嵌入到第一层和第二层之间的操作。")

    z_top = layer_info["layer_mean_z"][layer_info["top_layer"]]
    z_second = layer_info["layer_mean_z"][layer_info["second_layer"]]
    embed_z = 0.5 * (z_top + z_second)

    asf = AdsorbateSiteFinder(slab)
    raw_sites = asf.find_adsorption_sites(
        distance=1.5,
        put_inside=True,
        symm_reduce=0.01,
        near_reduce=0.01,
        positions=("ontop", "bridge", "hollow"),
        no_obtuse_hollow=False,
    )

    records = []
    counter = 1
    for raw_type in ("ontop", "bridge", "hollow"):
        coords_list = raw_sites.get(raw_type, [])
        for coord in coords_list:
            coord = np.array(coord, dtype=float)
            coord[2] = embed_z
            label = normalize_site_label(raw_type, coord, slab, layer_info)
            new_struct = slab.copy()
            new_struct.append(ads_element, coord, coords_are_cartesian=True, validate_proximity=False)
            frac = new_struct.lattice.get_fractional_coords(coord)
            records.append({
                "case_name": f"site_{counter:03d}_{sanitize_token(label)}",
                "site_label": label,
                "raw_site_type": raw_type,
                "cart_coord": coord.tolist(),
                "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
                "structure": new_struct,
            })
            counter += 1
    return records


def find_substitution_cases(slab: Structure, substitute_element: str, symprec: float):
    layer_info = get_layer_info(slab)
    top_indices = layer_info.get("top_indices", [])
    second_indices = layer_info.get("second_indices", [])

    if not top_indices:
        raise ValueError("当前 slab 没有识别到最表面层原子，不能执行替换。")

    top_reps = get_inequivalent_indices_in_target_layer(slab, top_indices, symprec=symprec)
    second_reps = get_inequivalent_indices_in_target_layer(slab, second_indices, symprec=symprec) if second_indices else []

    records = []
    counter = 1

    for idx in top_reps:
        original = slab[idx].specie.symbol
        coord = slab[idx].coords
        frac = slab[idx].frac_coords
        new_struct = slab.copy()
        new_struct.replace(idx, substitute_element)
        records.append({
            "case_name": f"site_{counter:03d}_replace_top_{original}_idx{idx+1}",
            "site_label": "replace_top",
            "raw_site_type": "replace_top",
            "cart_coord": [float(coord[0]), float(coord[1]), float(coord[2])],
            "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
            "replaced_index_1based": idx + 1,
            "replaced_element": original,
            "structure": new_struct,
        })
        counter += 1

    for idx in second_reps:
        original = slab[idx].specie.symbol
        coord = slab[idx].coords
        frac = slab[idx].frac_coords
        new_struct = slab.copy()
        new_struct.replace(idx, substitute_element)
        records.append({
            "case_name": f"site_{counter:03d}_replace_subsurface_{original}_idx{idx+1}",
            "site_label": "replace_subsurface",
            "raw_site_type": "replace_subsurface",
            "cart_coord": [float(coord[0]), float(coord[1]), float(coord[2])],
            "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
            "replaced_index_1based": idx + 1,
            "replaced_element": original,
            "structure": new_struct,
        })
        counter += 1

    return records


def enumerate_surface_adsorption_targets(slab: Structure, adsorption_height: float):
    AdsorbateSiteFinder, _ = load_adsorption_tools()
    asf = AdsorbateSiteFinder(slab)
    raw_sites = asf.find_adsorption_sites(
        distance=adsorption_height,
        put_inside=True,
        symm_reduce=0.01,
        near_reduce=0.01,
        positions=("ontop", "bridge", "hollow"),
        no_obtuse_hollow=False,
    )

    layer_info = get_layer_info(slab)
    targets = []
    counter = 1
    for raw_type in ("ontop", "bridge", "hollow"):
        coords_list = raw_sites.get(raw_type, [])
        for coord in coords_list:
            coord = np.array(coord, dtype=float)
            label = normalize_site_label(raw_type, coord, slab, layer_info)
            frac = slab.lattice.get_fractional_coords(coord)
            targets.append({
                "target_name": f"target_{counter:03d}_{sanitize_token(label)}",
                "operation": "surface_adsorption",
                "site_label": label,
                "raw_site_type": raw_type,
                "cart_coord": coord.tolist(),
                "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
            })
            counter += 1
    return targets


def enumerate_embedding_targets(slab: Structure):
    AdsorbateSiteFinder, _ = load_adsorption_tools()
    layer_info = get_layer_info(slab)
    if not layer_info.get("second_indices"):
        raise ValueError("当前 slab 无法识别次表面层，不能执行嵌入到第一层和第二层之间的操作。")

    z_top = layer_info["layer_mean_z"][layer_info["top_layer"]]
    z_second = layer_info["layer_mean_z"][layer_info["second_layer"]]
    embed_z = 0.5 * (z_top + z_second)

    asf = AdsorbateSiteFinder(slab)
    raw_sites = asf.find_adsorption_sites(
        distance=1.5,
        put_inside=True,
        symm_reduce=0.01,
        near_reduce=0.01,
        positions=("ontop", "bridge", "hollow"),
        no_obtuse_hollow=False,
    )

    targets = []
    counter = 1
    for raw_type in ("ontop", "bridge", "hollow"):
        coords_list = raw_sites.get(raw_type, [])
        for coord in coords_list:
            coord = np.array(coord, dtype=float)
            coord[2] = embed_z
            label = normalize_site_label(raw_type, coord, slab, layer_info)
            frac = slab.lattice.get_fractional_coords(coord)
            targets.append({
                "target_name": f"target_{counter:03d}_{sanitize_token(label)}",
                "operation": "embedding",
                "site_label": label,
                "raw_site_type": raw_type,
                "cart_coord": coord.tolist(),
                "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
            })
            counter += 1
    return targets


def enumerate_substitution_targets(slab: Structure, symprec: float):
    layer_info = get_layer_info(slab)
    top_indices = layer_info.get("top_indices", [])
    second_indices = layer_info.get("second_indices", [])

    if not top_indices:
        raise ValueError("当前 slab 没有识别到最表面层原子，不能执行替换。")

    top_reps = get_inequivalent_indices_in_target_layer(slab, top_indices, symprec=symprec)
    second_reps = get_inequivalent_indices_in_target_layer(slab, second_indices, symprec=symprec) if second_indices else []

    targets = []
    counter = 1
    for idx in top_reps:
        coord = slab[idx].coords
        frac = slab[idx].frac_coords
        targets.append({
            "target_name": f"target_{counter:03d}_replace_top_idx{idx+1}",
            "operation": "substitution",
            "site_label": "replace_top",
            "raw_site_type": "replace_top",
            "cart_coord": [float(coord[0]), float(coord[1]), float(coord[2])],
            "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
            "target_index_1based": idx + 1,
            "target_index_0based": idx,
            "target_layer_label": "top",
            "target_element": slab[idx].specie.symbol,
        })
        counter += 1

    for idx in second_reps:
        coord = slab[idx].coords
        frac = slab[idx].frac_coords
        targets.append({
            "target_name": f"target_{counter:03d}_replace_subsurface_idx{idx+1}",
            "operation": "substitution",
            "site_label": "replace_subsurface",
            "raw_site_type": "replace_subsurface",
            "cart_coord": [float(coord[0]), float(coord[1]), float(coord[2])],
            "frac_coord": [float(frac[0]), float(frac[1]), float(frac[2])],
            "target_index_1based": idx + 1,
            "target_index_0based": idx,
            "target_layer_label": "subsurface",
            "target_element": slab[idx].specie.symbol,
        })
        counter += 1

    return targets


def enumerate_operation_targets(slab: Structure, operation: str, symprec: float, adsorption_height: float):
    if operation == "surface_adsorption":
        return enumerate_surface_adsorption_targets(slab, adsorption_height=adsorption_height)
    if operation == "substitution":
        return enumerate_substitution_targets(slab, symprec=symprec)
    if operation == "embedding":
        return enumerate_embedding_targets(slab)
    raise ValueError(f"未知操作类型: {operation}")


def get_two_atom_target_brief(target: dict):
    op = target.get("operation")
    if op == "substitution":
        return f"{target.get('site_label')}_idx{target.get('target_index_1based')}"
    return f"{target.get('site_label')}_{target.get('target_name')}"


def get_two_atom_target_identifier(target: dict):
    op = target.get("operation")
    if op == "substitution":
        return (op, int(target.get("target_index_1based", -1)))
    frac = target.get("frac_coord", [0.0, 0.0, 0.0])
    return (
        op,
        target.get("site_label"),
        round(float(frac[0]), 6),
        round(float(frac[1]), 6),
        round(float(frac[2]), 6),
    )


def get_introduced_atom_cart_coord(slab: Structure, target: dict):
    if target.get("operation") == "substitution":
        idx = int(target["target_index_0based"])
        coord = np.array(slab[idx].coords, dtype=float)
    else:
        coord = np.array(target["cart_coord"], dtype=float)
    return coord


def slab_pair_distance_cart(structure: Structure, coord1, coord2):
    frac1 = np.array(structure.lattice.get_fractional_coords(coord1), dtype=float)
    frac2 = np.array(structure.lattice.get_fractional_coords(coord2), dtype=float)
    du = float(frac1[0] - frac2[0])
    dv = float(frac1[1] - frac2[1])
    du -= round(du)
    dv -= round(dv)
    a_vec = np.array(structure.lattice.matrix[0], dtype=float)
    b_vec = np.array(structure.lattice.matrix[1], dtype=float)
    dxy_vec = du * a_vec + dv * b_vec
    dz = float(np.array(coord1, dtype=float)[2] - np.array(coord2, dtype=float)[2])
    return float(math.sqrt(np.dot(dxy_vec, dxy_vec) + dz * dz))


def precheck_two_atom_pair(slab: Structure, target1: dict, target2: dict, min_distance: float):
    coord1 = get_introduced_atom_cart_coord(slab, target1)
    coord2 = get_introduced_atom_cart_coord(slab, target2)

    if target1.get("operation") == "substitution" and target2.get("operation") == "substitution":
        if int(target1["target_index_0based"]) == int(target2["target_index_0based"]):
            return False, "same_substitution_index", None

    pair_dist = slab_pair_distance_cart(slab, coord1, coord2)
    if pair_dist < min_distance:
        return False, f"pair_distance_too_short_{pair_dist:.4f}_lt_{min_distance:.4f}", pair_dist

    return True, None, pair_dist


def build_two_atom_separate_structure(slab: Structure, element1: str, target1: dict,
                                     element2: str, target2: dict, min_distance: float):
    ok, reason, pair_dist = precheck_two_atom_pair(slab, target1, target2, min_distance=min_distance)
    if not ok:
        return None, reason, pair_dist

    s = slab.copy()

    substitution_targets = []
    append_targets = []
    for element, target in ((element1, target1), (element2, target2)):
        if target.get("operation") == "substitution":
            substitution_targets.append((element, target))
        else:
            append_targets.append((element, target))

    used_sub_indices = set()
    for element, target in substitution_targets:
        idx = int(target["target_index_0based"])
        if idx in used_sub_indices:
            return None, "duplicate_substitution_index", pair_dist
        used_sub_indices.add(idx)
        s.replace(idx, element)

    for element, target in append_targets:
        coord = np.array(target["cart_coord"], dtype=float)
        s.append(element, coord, coords_are_cartesian=True, validate_proximity=False)

    return s, None, pair_dist


def ask_multi_atom_distance_filter(n_atoms: int = 2):
    choice = ask_menu_choice(
        f"{n_atoms} 原子分开吸附的组合筛选方式：",
        {
            "1": "最近邻壳层（按组合中最短的原子-原子距离判定）",
            "2": "次近邻壳层（按组合中最短的原子-原子距离判定）",
            "3": "限定距离范围（按组合中最短的原子-原子距离判定）",
            "4": "不额外筛选（保留所有满足最小距离条件的组合）",
        },
    )
    mode_map = {
        "1": "nearest_neighbor",
        "2": "next_nearest_neighbor",
        "3": "distance_range",
        "4": "all_valid_pairs",
    }
    mode = mode_map[choice]
    dmin = None
    dmax = None
    shell_tol = 0.05
    if mode == "distance_range":
        print(f"请输入 {n_atoms} 个原子组合中最短原子-原子距离允许的范围（基于面内周期边界条件计算）。")
        dmin = ask_nonnegative_float_default("最小距离（Å，默认 0.0）: ", default=0.0)
        dmax = ask_float_default("最大距离（Å，默认 5.0）: ", default=5.0)
        while dmax < dmin:
            print("最大距离不能小于最小距离，请重新输入。")
            dmin = ask_nonnegative_float_default("最小距离（Å，默认 0.0）: ", default=0.0)
            dmax = ask_float_default("最大距离（Å，默认 5.0）: ", default=5.0)
    if mode in ("nearest_neighbor", "next_nearest_neighbor"):
        shell_tol = ask_float_default("距离壳层分组容差（Å，默认 0.05）: ", default=0.05)
        if shell_tol <= 0:
            shell_tol = 0.05
    return {
        "mode": mode,
        "range_min": dmin,
        "range_max": dmax,
        "shell_tol": shell_tol,
    }


def ask_two_atom_distance_filter():
    return ask_multi_atom_distance_filter(n_atoms=2)

def cluster_distance_shells(pair_candidates, tol):
    if not pair_candidates:
        return []
    ordered = sorted(pair_candidates, key=lambda x: (x["pair_distance_A"], x["pair_key_sort"]))
    shells = [[ordered[0]]]
    ref_d = ordered[0]["pair_distance_A"]
    for cand in ordered[1:]:
        d = cand["pair_distance_A"]
        if abs(d - ref_d) <= tol:
            shells[-1].append(cand)
        else:
            shells.append([cand])
            ref_d = d
    return shells


def apply_two_atom_pair_filter(pair_candidates, filter_info):
    mode = filter_info["mode"]
    if mode == "all_valid_pairs":
        return pair_candidates, None
    if mode == "distance_range":
        dmin = filter_info["range_min"]
        dmax = filter_info["range_max"]
        selected = [c for c in pair_candidates if dmin <= c["pair_distance_A"] <= dmax]
        return selected, {"selected_range_A": [dmin, dmax]}

    shells = cluster_distance_shells(pair_candidates, tol=filter_info["shell_tol"])
    if mode == "nearest_neighbor":
        if not shells:
            return [], {"shell_index": 0, "available_shells": 0}
        return shells[0], {"shell_index": 0, "available_shells": len(shells), "shell_distance_center_A": shells[0][0]["pair_distance_A"]}

    if mode == "next_nearest_neighbor":
        if len(shells) < 2:
            return [], {"shell_index": 1, "available_shells": len(shells)}
        return shells[1], {"shell_index": 1, "available_shells": len(shells), "shell_distance_center_A": shells[1][0]["pair_distance_A"]}

    return pair_candidates, None


def build_dimer_adsorbate_molecule(element1: str, element2: str, bond_length: float,
                                   orientation: str = "vertical", tilt_angle_deg: float = 45.0):
    _, Molecule = load_adsorption_tools()
    if orientation == "vertical":
        coords = [[0.0, 0.0, 0.0], [0.0, 0.0, float(bond_length)]]
    elif orientation == "flat":
        coords = [[0.0, 0.0, 0.0], [float(bond_length), 0.0, 0.0]]
    elif orientation == "tilted":
        theta = math.radians(float(tilt_angle_deg))
        coords = [
            [0.0, 0.0, 0.0],
            [float(bond_length) * math.sin(theta), 0.0, float(bond_length) * math.cos(theta)],
        ]
    else:
        raise ValueError(f"未知 dimer 初始取向: {orientation}")
    return Molecule([element1, element2], coords)


def ask_dimer_orientation_mode():
    choice = ask_menu_choice(
        "dimer 的初始取向：",
        {
            "1": "平躺（flat，平行于表面）",
            "2": "竖直（vertical，垂直于表面）",
            "3": "倾斜（tilted）",
            "4": "三种都生成（flat + vertical + tilted）",
        },
    )
    mapping = {
        "1": ["flat"],
        "2": ["vertical"],
        "3": ["tilted"],
        "4": ["flat", "vertical", "tilted"],
    }
    orientations = mapping[choice]
    tilt_angle_deg = 45.0
    if "tilted" in orientations:
        print("tilted 模式下，倾角定义为相对表面法向 z 方向的夹角。")
        print("例如 0° 接近竖直，90° 接近平躺。")
        tilt_angle_deg = ask_float_default("请输入 tilted 倾角（度，默认 45）: ", default=45.0, positive=False)
    return orientations, tilt_angle_deg


def generate_dimer_surface_cases_for_slab(slab_case, element1: str, element2: str,
                                          adsorption_height: float, bond_length: float,
                                          include_swapped_order: bool,
                                          orientations,
                                          tilt_angle_deg: float):
    AdsorbateSiteFinder, _ = load_adsorption_tools()
    slab = slab_case["structure"]
    asf = AdsorbateSiteFinder(slab)
    targets = enumerate_surface_adsorption_targets(slab, adsorption_height=adsorption_height)

    order_list = [(element1, element2, False)]
    if include_swapped_order and (element1 != element2):
        order_list.append((element2, element1, True))

    records = []
    counter = 1
    for lower_element, upper_element, swapped in order_list:
        for orientation in orientations:
            mol = build_dimer_adsorbate_molecule(
                lower_element,
                upper_element,
                bond_length=bond_length,
                orientation=orientation,
                tilt_angle_deg=tilt_angle_deg,
            )
            for target in targets:
                coord = np.array(target["cart_coord"], dtype=float)
                new_struct = asf.add_adsorbate(mol, coord)
                order_tag = f"{lower_element}-{upper_element}"
                swap_tag = "swapped" if swapped else "input_order"
                records.append({
                    "case_name": f"case_{counter:04d}_{sanitize_token(target['site_label'])}_{sanitize_token(order_tag)}_{sanitize_token(orientation)}_{swap_tag}",
                    "lower_element": lower_element,
                    "upper_element": upper_element,
                    "orientation": orientation,
                    "tilt_angle_deg": float(tilt_angle_deg) if orientation == "tilted" else None,
                    "site_label": target.get("site_label"),
                    "raw_site_type": target.get("raw_site_type"),
                    "cart_coord": target.get("cart_coord"),
                    "frac_coord": target.get("frac_coord"),
                    "bond_length_A": float(bond_length),
                    "swapped_order": swapped,
                    "structure": new_struct,
                })
                counter += 1
    return records


def write_json(path: Path, obj):
    with path.open("w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=2)


def prepare_output_package(workdir: Path, structure: Structure, element_order, fixed_bottom_layers: int,
                           kspacing: float, queue_name: str, do_submit: bool, info_dict=None,
                           surface_cell_check_info=None):
    workdir.mkdir(parents=True, exist_ok=True)

    selective_dynamics = get_selective_dynamics_flags(
        structure,
        fixed_bottom_layers=fixed_bottom_layers,
        z_tol=0.35,
    )
    structure_out, selective_dynamics = reorder_structure_by_element_and_z(
        structure,
        element_order=element_order,
        selective_dynamics=selective_dynamics,
    )

    generated_poscar = write_structure_files(workdir, structure_out, selective_dynamics=selective_dynamics)
    write_layer_visualization_files(workdir, structure_out, selective_dynamics=selective_dynamics, z_tol=0.35)
    write_incar(workdir)
    write_kpoints(workdir, structure_out, kspacing)
    build_potcar_from_poscar(workdir, generated_poscar)
    write_lsf_script(workdir, queue_name)

    if info_dict is not None:
        write_json(workdir / "case_info.json", info_dict)

    if surface_cell_check_info is not None:
        write_surface_cell_check_file(workdir, surface_cell_check_info)
        write_json(workdir / "surface_cell_check.json", surface_cell_check_info)

    if do_submit:
        submit_job_if_requested(workdir, do_submit=True)

    return structure_out


def generate_slab_mode_cases(current_dir: Path, symprec: float, kspacing: float, queue_name: str,
                             fixed_bottom_layers: int, do_submit: bool):
    poscar_path = read_named_slab_poscar(current_dir)
    structure = Structure.from_file(str(poscar_path))
    element_order = get_poscar_element_order_from_file(poscar_path)

    print("\n将对该 slab 做可选的表面 supercell 扩展。")
    preview_slab = orthogonalize_slab_cell_and_set_vacuum(
        structure,
        vacuum_thickness=VACUUM_THICKNESS,
        bottom_surface_z=BOTTOM_SURFACE_Z,
    )
    ref_slab_1x1, hex_norm_meta = normalize_hexagonal_surface_basis_to_120(
        preview_slab,
        source_label=f"slab_mode / {poscar_path.stem}",
    )
    supercell_info = complete_supercell_info_defaults(resolve_supercell_choice(ref_slab_1x1))

    actual_matrix2d = resolve_matrix2d_for_actual_slab(ref_slab_1x1, supercell_info)

    slab = ref_slab_1x1.copy()
    slab = apply_surface_supercell_2d_matrix(slab, actual_matrix2d)
    assert_supercell_matches_preview(slab, supercell_info.get("preview"))
    slab = orthogonalize_slab_cell_and_set_vacuum(
        slab,
        vacuum_thickness=VACUUM_THICKNESS,
        bottom_surface_z=BOTTOM_SURFACE_Z,
    )

    validate_surface_supercell_result(
        reference_structure=ref_slab_1x1,
        target_structure=slab,
        matrix2d=actual_matrix2d,
        label=f"slab_mode / {poscar_path.stem}",
        enforce_hex_shape=supercell_info.get("enforce_hex_shape", False),
    )

    surface_cell_check_info = build_surface_cell_check(
        reference_structure=ref_slab_1x1,
        target_structure=slab,
        matrix2d=actual_matrix2d,
    )
    print_surface_cell_check(f"slab_mode / {poscar_path.stem}", surface_cell_check_info)

    out_root = current_dir / "generated_surface_slabs" / "slab_mode"
    sc_name = format_supercell_dir_label({"label": supercell_info["label"], "mode": supercell_info.get("mode"), "matrix2d": actual_matrix2d})
    workdir = out_root / sanitize_token(poscar_path.stem) / sc_name

    info = {
        "mode": "slab_mode",
        "input_poscar": str(poscar_path.resolve()),
        "symprec": symprec,
        "supercell_label": supercell_info["label"],
        "supercell_mode": supercell_info["mode"] if supercell_info["enabled"] else "none",
        "supercell_matrix2d": actual_matrix2d.tolist(),
        "supercell_input_matrix2d": np.array(supercell_info.get("input_matrix2d", actual_matrix2d), dtype=int).tolist(),
        "supercell_convention": supercell_info.get("convention_desc"),
        "hexagonal_basis_normalization": hex_norm_meta,
        "fixed_bottom_layers": fixed_bottom_layers,
        "vacuum_A": VACUUM_THICKNESS,
        "bottom_surface_target_z_A": BOTTOM_SURFACE_Z,
        "surface_cell_check": surface_cell_check_info,
    }

    slab_out = prepare_output_package(
        workdir=workdir,
        structure=slab,
        element_order=element_order,
        fixed_bottom_layers=fixed_bottom_layers,
        kspacing=kspacing,
        queue_name=queue_name,
        do_submit=do_submit,
        info_dict=info,
        surface_cell_check_info=surface_cell_check_info,
    )

    print(f"[成功] slab_mode 基底表面已写出: {workdir}")
    return [{
        "mode": "slab_mode",
        "label": poscar_path.stem,
        "source_poscar": poscar_path,
        "workdir": workdir,
        "structure": slab_out,
        "element_order": element_order,
    }]


def generate_bulk_mode_cases(current_dir: Path, symprec: float, kspacing: float, queue_name: str,
                             fixed_bottom_layers: int, do_submit: bool):
    poscar_path = current_dir / "POSCAR"

    if not poscar_path.is_file():
        print("错误：bulk_mode 需要当前目录下存在 bulk 结构文件 POSCAR。")
        return []

    print(f"\nbulk_mode 读取文件: {poscar_path.name}")

    original_structure = Structure.from_file(str(poscar_path))
    original_element_order = get_poscar_element_order_from_file(poscar_path)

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
        return []

    print("\n对称不等价表面列表：")
    print("（注意：这里列出的是在给定 max_miller 范围内的对称不等价表面）")
    for hkl in inequivalent_hkls:
        print(f"  {hkl_to_str(hkl)}   -> {hkl}")

    chosen_hkls = ask_target_surfaces(inequivalent_hkls)

    print("\n接下来设置表面 supercell 模式。")
    print("对于 diagonal 模式，只需输入一次，会对所有表面沿用同一组对角超胞。")
    print("对于 named_surface_cell 和 matrix2d 模式，会针对每个表面分别读取当前 1x1 slab 的面内基矢后再解释输入矩阵。")
    supercell_mode_info = ask_supercell_mode()
    if supercell_mode_info.get("mode") == "diagonal":
        m, label = ask_diagonal_supercell()
        supercell_mode_info["matrix2d"] = m
        supercell_mode_info["label"] = label
        supercell_mode_info["enforce_hex_shape"] = False
        supercell_mode_info["input_matrix2d"] = np.array(m, dtype=int)
        supercell_mode_info["convention_key"] = "current_basis_direct"
        supercell_mode_info["convention_desc"] = "current_basis_direct (diagonal)"
        supercell_mode_info["preview"] = None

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

    slab_cases = []
    created_count = 0

    for hkl in chosen_hkls:
        print("\n" + "=" * 60)
        print(f"开始处理表面: {hkl_to_str(hkl)}")

        try:
            supercell_info = resolve_supercell_choice_for_surface(
                conv_structure=conv_structure,
                hkl=hkl,
                supercell_mode_info=supercell_mode_info,
            )
            supercell_info = complete_supercell_info_defaults(supercell_info)
        except Exception as e:
            print(f"supercell 设置失败，跳过表面 {hkl_to_str(hkl)}: {e}")
            continue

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

        selected_terms = ask_termination_selection(candidates, hkl)
        layer_list = ask_layer_list()

        for term_info in selected_terms:
            term_idx = term_info["index"]
            shift = term_info["shift"]

            for layers in layer_list:
                try:
                    ref_slab_1x1 = make_single_slab(
                        conv_structure=conv_structure,
                        hkl=hkl,
                        layers=layers,
                        shift=shift,
                        vacuum=VACUUM_THICKNESS,
                    )
                    ref_slab_1x1 = orthogonalize_slab_cell_and_set_vacuum(
                        ref_slab_1x1,
                        vacuum_thickness=VACUUM_THICKNESS,
                        bottom_surface_z=BOTTOM_SURFACE_Z,
                    )
                    ref_slab_1x1, hex_norm_meta = normalize_hexagonal_surface_basis_to_120(
                        ref_slab_1x1,
                        source_label=f"bulk_mode / {hkl_to_str(hkl)} / term={term_idx} / layers={layers}",
                    )

                    actual_matrix2d = resolve_matrix2d_for_actual_slab(ref_slab_1x1, supercell_info)

                    slab = ref_slab_1x1.copy()
                    slab = apply_surface_supercell_2d_matrix(slab, actual_matrix2d)
                    slab = orthogonalize_slab_cell_and_set_vacuum(
                        slab,
                        vacuum_thickness=VACUUM_THICKNESS,
                        bottom_surface_z=BOTTOM_SURFACE_Z,
                    )

                    validate_surface_supercell_result(
                        reference_structure=ref_slab_1x1,
                        target_structure=slab,
                        matrix2d=actual_matrix2d,
                        label=f"bulk_mode / {hkl_to_str(hkl)} / term={term_idx} / layers={layers}",
                        enforce_hex_shape=supercell_info.get("enforce_hex_shape", False),
                    )

                    surface_cell_check_info = build_surface_cell_check(
                        reference_structure=ref_slab_1x1,
                        target_structure=slab,
                        matrix2d=actual_matrix2d,
                    )
                    print_surface_cell_check(
                        f"bulk_mode / {hkl_to_str(hkl)} / term={term_idx} / layers={layers}",
                        surface_cell_check_info,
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
                    sc_name = format_supercell_dir_label({"label": supercell_info["label"], "mode": supercell_info.get("mode"), "matrix2d": actual_matrix2d})
                    workdir = out_root / f"surface_{hkl_name}" / term_name / layer_name / sc_name
                    workdir.mkdir(parents=True, exist_ok=True)
                    write_surface_cell_check_file(workdir, surface_cell_check_info)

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
                        supercell_matrix2d=actual_matrix2d,
                        fixed_bottom_layers=fixed_bottom_layers,
                        submitted=do_submit,
                        actual_n_layers=actual_n_layers,
                        primitive_ok=primitive_ok,
                        primitive_note=primitive_note,
                    )
                    info_json_path = workdir / "surface_cell_check.json"
                    write_json(info_json_path, surface_cell_check_info)
                    append_summary_csv(
                        csv_path=summary_csv,
                        workdir=workdir,
                        hkl=hkl,
                        term_info=term_info,
                        requested_layers=layers,
                        actual_detected_layers=actual_n_layers,
                        supercell_label=supercell_info["label"],
                        supercell_mode=supercell_info["mode"] if supercell_info["enabled"] else "none",
                        supercell_matrix2d=actual_matrix2d,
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
                    if do_submit:
                        submit_job_if_requested(workdir, do_submit=True)

                    slab_cases.append({
                        "mode": "bulk_mode",
                        "label": f"surface_{hkl_name}_{term_name}_{layer_name}_{sc_name}",
                        "source_poscar": poscar_path,
                        "workdir": workdir,
                        "structure": slab.copy(),
                        "element_order": list(original_element_order),
                    })
                    created_count += 1

                except Exception as e:
                    print(
                        f"[失败] surface={hkl_to_str(hkl)}, "
                        f"term={term_idx}, layers={layers} -> {e}"
                    )

    print("\n" + "=" * 60)
    print(f"bulk_mode 基底表面生成完成，总数: {created_count}")
    print(f"总表 CSV: {summary_csv.resolve()}")
    print(f"输出目录: {out_root.resolve()}")
    return slab_cases


def ask_adsorbate_count():
    print("\n接下来设置吸附原子数。")
    print("输入 1 表示吸附 1 个原子")
    print("输入 2 表示吸附 2 个原子")
    print("输入 3 表示吸附 3 个原子")
    print("输入大于 3 的整数表示吸附更多原子")
    return ask_int("请输入吸附原子数: ")


def expand_operation_choice(operation_choice: str):
    if operation_choice == "all_operations":
        return ["surface_adsorption", "substitution", "embedding"]
    return [operation_choice]


def ask_single_atom_operation(title: str = "单原子操作类型："):
    choice = ask_menu_choice(
        title,
        {
            "1": "在表面上吸附（ontop / bridge / hollow；fcc/hcp hollow 尽量区分）",
            "2": "替换表面原子（考虑最表面层与次表面层）",
            "3": "嵌入到第一层与第二层之间",
            "4": "同时生成以上全部 3 种单原子操作类型",
        },
    )
    mapping = {
        "1": "surface_adsorption",
        "2": "substitution",
        "3": "embedding",
        "4": "all_operations",
    }
    return mapping[choice]

def generate_single_atom_cases_for_slab(slab_case, ads_element: str, operation: str, symprec: float, adsorption_height: float):
    slab = slab_case["structure"]
    if operation == "surface_adsorption":
        return find_adsorption_sites_on_top_surface(slab, ads_element=ads_element, adsorption_height=adsorption_height)
    if operation == "substitution":
        return find_substitution_cases(slab, substitute_element=ads_element, symprec=symprec)
    if operation == "embedding":
        return find_embedding_sites_between_top_two_layers(slab, ads_element=ads_element)
    raise ValueError(f"未知单原子操作类型: {operation}")


def run_single_atom_generation(slab_cases, symprec: float, kspacing: float, queue_name: str,
                               fixed_bottom_layers: int, do_submit: bool):
    ads_element = input("\n请输入吸附原子元素（例如 O、P、H）: ").strip()
    if not ads_element:
        print("吸附元素不能为空。")
        return

    operation_choice = ask_single_atom_operation()
    selected_operations = expand_operation_choice(operation_choice)

    adsorption_height = 2.0
    if "surface_adsorption" in selected_operations:
        print("\n只要选择中包含表面吸附，就需要给出吸附原子初始放置高度。")
        print("这里的高度是相对表面位点的初始高度，常用可先试 1.5~2.5 Å。")
        adsorption_height = ask_float_default("请输入初始吸附高度（Å，默认 2.0）: ", default=2.0)

    total_created = 0
    for slab_case in slab_cases:
        print("\n" + "-" * 60)
        print(f"开始在基底表面上生成单原子构型: {slab_case['label']}")
        created_this_slab = 0

        for operation in selected_operations:
            try:
                site_records = generate_single_atom_cases_for_slab(
                    slab_case=slab_case,
                    ads_element=ads_element,
                    operation=operation,
                    symprec=symprec,
                    adsorption_height=adsorption_height,
                )
            except Exception as e:
                print(f"[失败] {slab_case['label']} / {operation} -> {e}")
                continue

            if not site_records:
                print(f"[提示] {slab_case['label']} / {operation} 未生成到任何构型。")
                continue

            op_dir = slab_case["workdir"] / f"single_atom_{sanitize_token(ads_element)}_{sanitize_token(operation)}"
            for record in site_records:
                case_dir = op_dir / record["case_name"]
                info = {
                    "parent_mode": slab_case["mode"],
                    "parent_label": slab_case["label"],
                    "parent_workdir": str(slab_case["workdir"].resolve()),
                    "parent_source_poscar": str(slab_case["source_poscar"].resolve()),
                    "adsorbate_count": 1,
                    "adsorbate_element": ads_element,
                    "operation": operation,
                    "operation_choice": operation_choice,
                    "site_label": record.get("site_label"),
                    "raw_site_type": record.get("raw_site_type"),
                    "cart_coord": record.get("cart_coord"),
                    "frac_coord": record.get("frac_coord"),
                    "replaced_index_1based": record.get("replaced_index_1based"),
                    "replaced_element": record.get("replaced_element"),
                    "symprec": symprec,
                    "adsorption_height_A": adsorption_height if operation == "surface_adsorption" else None,
                    "fixed_bottom_layers": fixed_bottom_layers,
                }
                prepare_output_package(
                    workdir=case_dir,
                    structure=record["structure"],
                    element_order=slab_case["element_order"],
                    fixed_bottom_layers=fixed_bottom_layers,
                    kspacing=kspacing,
                    queue_name=queue_name,
                    do_submit=do_submit,
                    info_dict=info,
                )
                total_created += 1
                created_this_slab += 1

            print(f"[完成] {slab_case['label']} / {operation} 生成构型数: {len(site_records)}")

        if created_this_slab == 0:
            print(f"[提示] {slab_case['label']} 未成功写出任何单原子构型。")

    print("\n" + "=" * 60)
    print(f"单原子构型全部处理完成，总生成数: {total_created}")

def ask_n_atom_elements(n_atoms: int):
    print(f"\n请输入 {n_atoms} 个吸附原子的元素。")
    print("可输入一种元素，表示所有原子都相同。")
    print(f"也可输入 {n_atoms} 种元素，表示依次对应每个原子。")
    if n_atoms == 3:
        print("对于 3 个原子，也可以输入两种元素；脚本会再让你选择是哪一种元素重复一次。")

    while True:
        raw = input("请输入元素（例如 O，或 O P，或 O P H）: ").strip().replace(",", " ")
        tokens = [tok for tok in raw.split() if tok]
        if len(tokens) == 1:
            return [tokens[0]] * n_atoms
        if len(tokens) == n_atoms:
            return tokens
        if n_atoms == 3 and len(tokens) == 2:
            choice = ask_menu_choice(
                "你输入了两种元素，请选择重复方式：",
                {
                    "1": f"{tokens[0]} + {tokens[0]} + {tokens[1]}",
                    "2": f"{tokens[0]} + {tokens[1]} + {tokens[1]}",
                },
            )
            if choice == "1":
                return [tokens[0], tokens[0], tokens[1]]
            return [tokens[0], tokens[1], tokens[1]]
        print(f"请输入 1 种元素，或 {n_atoms} 种元素。")


def ask_two_atom_elements():
    elements = ask_n_atom_elements(2)
    return elements[0], elements[1]


def ask_three_atom_elements():
    return ask_n_atom_elements(3)

def ask_two_atom_mode():
    choice = ask_menu_choice(
        "两个原子的吸附形式：",
        {
            "1": "分开吸附（两个原子分别占据位点，可做表面吸附 / 替换 / 嵌入及混合组合）",
            "2": "以 dimer 形式吸附（当前实现为 dimer 基团在表面不等价位点上的吸附）",
        },
    )
    return {"1": "separate", "2": "dimer"}[choice]


def ask_nonnegative_float_default(prompt: str, default: float):
    while True:
        v = ask_float_default(prompt, default=default, positive=False)
        if v < 0:
            print("请输入大于或等于 0 的数值。")
            continue
        return v


def iter_two_atom_target_pairs(targets1, targets2, element1: str, element2: str, operation1: str, operation2: str):
    if element1 == element2 and operation1 == operation2 and targets1 is targets2:
        for i in range(len(targets1)):
            for j in range(i + 1, len(targets1)):
                yield targets1[i], targets1[j]
    else:
        for target1 in targets1:
            for target2 in targets2:
                yield target1, target2


# ===== 多原子分开吸附通用逻辑 =====
def count_required_targets_by_operation(operations):
    return Counter(operations)


def build_multi_atom_combination_key(elements, operations, targets):
    grouped = {}
    for element, operation, target in zip(elements, operations, targets):
        grouped.setdefault((element, operation), []).append(get_two_atom_target_identifier(target))
    normalized = []
    for (element, operation), identifiers in grouped.items():
        normalized.append((element, operation, tuple(sorted(identifiers))))
    return tuple(sorted(normalized))


def precheck_multi_atom_targets(slab: Structure, targets, min_distance: float):
    coords = []
    used_identifiers = set()
    used_sub_indices = set()

    for target in targets:
        identifier = get_two_atom_target_identifier(target)
        if identifier in used_identifiers:
            return False, "same_target_reused", None, None
        used_identifiers.add(identifier)

        if target.get("operation") == "substitution":
            idx = int(target["target_index_0based"])
            if idx in used_sub_indices:
                return False, "duplicate_substitution_index", None, None
            used_sub_indices.add(idx)

        coords.append(get_introduced_atom_cart_coord(slab, target))

    pair_dists = []
    for i in range(len(coords)):
        for j in range(i + 1, len(coords)):
            dij = slab_pair_distance_cart(slab, coords[i], coords[j])
            pair_dists.append(float(dij))
            if dij < min_distance:
                return False, f"pair_distance_too_short_{dij:.4f}_lt_{min_distance:.4f}", None, pair_dists

    representative_distance = min(pair_dists) if pair_dists else None
    return True, None, representative_distance, pair_dists


def build_multi_atom_separate_structure(slab: Structure, elements, targets, min_distance: float):
    ok, reason, representative_distance, pair_dists = precheck_multi_atom_targets(
        slab=slab,
        targets=targets,
        min_distance=min_distance,
    )
    if not ok:
        return None, reason, representative_distance, pair_dists

    s = slab.copy()
    substitution_targets = []
    append_targets = []
    for element, target in zip(elements, targets):
        if target.get("operation") == "substitution":
            substitution_targets.append((element, target))
        else:
            append_targets.append((element, target))

    used_sub_indices = set()
    for element, target in substitution_targets:
        idx = int(target["target_index_0based"])
        if idx in used_sub_indices:
            return None, "duplicate_substitution_index", representative_distance, pair_dists
        used_sub_indices.add(idx)
        s.replace(idx, element)

    for element, target in append_targets:
        coord = np.array(target["cart_coord"], dtype=float)
        s.append(element, coord, coords_are_cartesian=True, validate_proximity=False)

    return s, None, representative_distance, pair_dists


def ask_n_atom_operations(n_atoms: int):
    operation_choices = []
    for i in range(n_atoms):
        operation_choices.append(ask_single_atom_operation(f"第 {i + 1} 个原子的操作类型："))
    return operation_choices


def generate_n_atom_operation_combinations(operation_choices):
    expanded = [expand_operation_choice(op) for op in operation_choices]
    return list(itertools.product(*expanded))


def run_n_atom_separate_generation(slab_cases, elements, n_atoms: int, symprec: float,
                                   kspacing: float, queue_name: str,
                                   fixed_bottom_layers: int, do_submit: bool):
    print(f"\n{n_atoms} 个原子的分开吸附模式下，每个原子都可以分别选择表面吸附、替换吸附、嵌入吸附。")
    print("如果不同原子选择不同操作类型，就会自动形成混合吸附组合。")
    print("每个原子都新增了选项 4，可同时展开为表面吸附 + 替换吸附 + 嵌入吸附。")

    operation_choices = ask_n_atom_operations(n_atoms)
    operation_combinations = generate_n_atom_operation_combinations(operation_choices)

    adsorption_height = 2.0
    if any("surface_adsorption" in op_combo for op_combo in operation_combinations):
        print("\n只要任一原子的操作选择中包含表面吸附，就需要给出表面吸附初始高度。")
        adsorption_height = ask_float_default("请输入表面吸附初始高度（Å，默认 2.0）: ", default=2.0)

    min_distance = ask_nonnegative_float_default(
        f"请输入 {n_atoms} 个引入原子之间允许的最小初始距离（Å，默认 1.0；输入 0 表示不筛选）: ",
        default=1.0,
    )
    distance_filter_info = ask_multi_atom_distance_filter(n_atoms=n_atoms)

    total_created = 0
    for slab_case in slab_cases:
        print("\n" + "-" * 60)
        print(f"开始在基底表面上生成 {n_atoms} 原子分开吸附构型: {slab_case['label']}")

        required_operations = sorted(set(op for combo in operation_combinations for op in combo))
        target_cache = {}
        for operation in required_operations:
            try:
                target_cache[operation] = enumerate_operation_targets(
                    slab_case["structure"],
                    operation=operation,
                    symprec=symprec,
                    adsorption_height=adsorption_height,
                )
            except Exception as e:
                print(f"[提示] {slab_case['label']} / {operation} 目标位点枚举失败: {e}")
                target_cache[operation] = []

        created_this_slab = 0
        for operation_combo in operation_combinations:
            required_counts = count_required_targets_by_operation(operation_combo)
            insufficient = []
            for operation, need_count in required_counts.items():
                have_count = len(target_cache.get(operation, []))
                if have_count < need_count:
                    insufficient.append((operation, need_count, have_count))
            if insufficient:
                msg = "; ".join([f"{op}: need {need}, have {have}" for op, need, have in insufficient])
                print(f"[提示] {slab_case['label']} / {operation_combo} 当前可用不等价位点不足，无法放置 {n_atoms} 个分开吸附原子。请检查超胞是否过小。详情: {msg}")
                continue

            out_root = slab_case["workdir"] / (
                f"{n_atoms}_atoms_separate_" + "__".join([
                    f"{sanitize_token(element)}_{sanitize_token(operation)}"
                    for element, operation in zip(elements, operation_combo)
                ])
            )

            seen_keys = set()
            combo_candidates = []
            target_lists = [target_cache[operation] for operation in operation_combo]
            for targets_tuple in itertools.product(*target_lists):
                candidate_key = build_multi_atom_combination_key(elements, operation_combo, targets_tuple)
                if candidate_key in seen_keys:
                    continue
                seen_keys.add(candidate_key)

                ok, reason, representative_distance, pair_dists = precheck_multi_atom_targets(
                    slab=slab_case["structure"],
                    targets=targets_tuple,
                    min_distance=min_distance,
                )
                if not ok:
                    continue

                pair_key_sort = tuple(sorted([
                    sanitize_token(get_two_atom_target_brief(target))
                    for target in targets_tuple
                ]))
                combo_candidates.append({
                    "targets": list(targets_tuple),
                    "pair_distance_A": float(representative_distance) if representative_distance is not None else 0.0,
                    "representative_distance_A": float(representative_distance) if representative_distance is not None else None,
                    "pairwise_distances_A": [float(x) for x in (pair_dists or [])],
                    "pair_key_sort": pair_key_sort,
                })

            if not combo_candidates:
                print(f"[提示] {slab_case['label']} / {operation_combo} 没有足够的可行位点组合。请检查超胞是否过小，或最小距离条件是否过严。")
                continue

            selected_candidates, filter_meta = apply_two_atom_pair_filter(combo_candidates, distance_filter_info)
            if not selected_candidates:
                print(f"[提示] {slab_case['label']} / {operation_combo} 在当前距离筛选条件下没有保留下任何组合。请检查超胞是否过小，或放宽筛选条件。")
                continue

            if distance_filter_info["mode"] == "nearest_neighbor":
                d0 = filter_meta.get("shell_distance_center_A") if filter_meta else None
                if d0 is not None:
                    print(f"[筛选] {operation_combo} 采用最近邻壳层，代表最短距离约为 {d0:.4f} Å，保留组合数: {len(selected_candidates)}")
            elif distance_filter_info["mode"] == "next_nearest_neighbor":
                d1 = filter_meta.get("shell_distance_center_A") if filter_meta else None
                if d1 is not None:
                    print(f"[筛选] {operation_combo} 采用次近邻壳层，代表最短距离约为 {d1:.4f} Å，保留组合数: {len(selected_candidates)}")
            elif distance_filter_info["mode"] == "distance_range":
                print(f"[筛选] {operation_combo} 采用限定距离范围 {distance_filter_info['range_min']:.4f} ~ {distance_filter_info['range_max']:.4f} Å（按组合中最短距离），保留组合数: {len(selected_candidates)}")
            else:
                print(f"[筛选] {operation_combo} 不额外做距离壳层筛选，保留组合数: {len(selected_candidates)}")

            case_counter = 1
            created_this_combo = 0
            for combo_info in selected_candidates:
                targets = combo_info["targets"]
                new_struct, reason, representative_distance, pair_dists = build_multi_atom_separate_structure(
                    slab=slab_case["structure"],
                    elements=elements,
                    targets=targets,
                    min_distance=min_distance,
                )
                if new_struct is None:
                    continue

                atom_tags = []
                for idx, (element, target) in enumerate(zip(elements, targets), start=1):
                    atom_tags.append(f"a{idx}_{sanitize_token(element)}_{sanitize_token(get_two_atom_target_brief(target))}")
                case_name = f"case_{case_counter:04d}_" + "__".join(atom_tags)
                case_counter += 1
                case_dir = out_root / case_name
                info = {
                    "parent_mode": slab_case["mode"],
                    "parent_label": slab_case["label"],
                    "parent_workdir": str(slab_case["workdir"].resolve()),
                    "parent_source_poscar": str(slab_case["source_poscar"].resolve()),
                    "adsorbate_count": n_atoms,
                    "adsorption_form": "separate",
                    "elements": list(elements),
                    "operation_choices": list(operation_choices),
                    "operations": list(operation_combo),
                    "targets": list(targets),
                    "representative_distance_A": representative_distance,
                    "pairwise_distances_A": [float(x) for x in (pair_dists or [])],
                    "distance_filter": distance_filter_info,
                    "distance_filter_meta": filter_meta,
                    "symprec": symprec,
                    "adsorption_height_A": adsorption_height if "surface_adsorption" in operation_combo else None,
                    "min_pair_distance_A": min_distance,
                    "fixed_bottom_layers": fixed_bottom_layers,
                }
                prepare_output_package(
                    workdir=case_dir,
                    structure=new_struct,
                    element_order=slab_case["element_order"],
                    fixed_bottom_layers=fixed_bottom_layers,
                    kspacing=kspacing,
                    queue_name=queue_name,
                    do_submit=do_submit,
                    info_dict=info,
                )
                created_this_combo += 1
                created_this_slab += 1
                total_created += 1

            if created_this_combo == 0:
                print(f"[提示] {slab_case['label']} / {operation_combo} 没有成功写出任何构型。请检查超胞是否过小。")
            else:
                print(f"[完成] {slab_case['label']} / {operation_combo} 生成构型数: {created_this_combo}")

        if created_this_slab == 0:
            print(f"[提示] {slab_case['label']} 没有成功写出任何 {n_atoms} 原子分开吸附构型。请检查超胞是否过小。")

    print("\n" + "=" * 60)
    print(f"{n_atoms} 原子分开吸附构型全部处理完成，总生成数: {total_created}")


def run_two_atom_separate_generation(slab_cases, element1: str, element2: str, symprec: float,
                                     kspacing: float, queue_name: str,
                                     fixed_bottom_layers: int, do_submit: bool):
    run_n_atom_separate_generation(
        slab_cases=slab_cases,
        elements=[element1, element2],
        n_atoms=2,
        symprec=symprec,
        kspacing=kspacing,
        queue_name=queue_name,
        fixed_bottom_layers=fixed_bottom_layers,
        do_submit=do_submit,
    )


def run_three_atom_generation(slab_cases, symprec: float, kspacing: float, queue_name: str,
                              fixed_bottom_layers: int, do_submit: bool):
    elements = ask_three_atom_elements()
    print("\n3 个原子的情况当前只考虑分开吸附，不考虑 dimer / trimer。")
    run_n_atom_separate_generation(
        slab_cases=slab_cases,
        elements=elements,
        n_atoms=3,
        symprec=symprec,
        kspacing=kspacing,
        queue_name=queue_name,
        fixed_bottom_layers=fixed_bottom_layers,
        do_submit=do_submit,
    )

def run_two_atom_dimer_generation(slab_cases, element1: str, element2: str,
                                  kspacing: float, queue_name: str,
                                  fixed_bottom_layers: int, do_submit: bool):
    print("\ndimer 模式当前实现为：把双原子基团作为一个整体，放置在表面不等价吸附位点上。")
    print("输入元素顺序默认表示：第一个元素更靠近表面，第二个元素在其上方。")

    include_swapped_order = False
    if element1 != element2:
        ans = ask_yes_no("是否同时生成交换上下顺序的异核 dimer（例如 O-P 和 P-O）？请输入 yes 或 no: ")
        include_swapped_order = (ans == "yes")

    adsorption_height = ask_float_default("请输入 dimer 锚定原子的初始吸附高度（Å，默认 2.0）: ", default=2.0)
    bond_length = ask_float_default("请输入 dimer 的初始键长（Å，默认 1.5）: ", default=1.5)
    orientations, tilt_angle_deg = ask_dimer_orientation_mode()

    total_created = 0
    for slab_case in slab_cases:
        print("\n" + "-" * 60)
        print(f"开始在基底表面上生成 dimer 构型: {slab_case['label']}")
        try:
            records = generate_dimer_surface_cases_for_slab(
                slab_case=slab_case,
                element1=element1,
                element2=element2,
                adsorption_height=adsorption_height,
                bond_length=bond_length,
                include_swapped_order=include_swapped_order,
                orientations=orientations,
                tilt_angle_deg=tilt_angle_deg,
            )
        except Exception as e:
            print(f"[失败] {slab_case['label']} -> {e}")
            continue

        if not records:
            print(f"[提示] {slab_case['label']} 未生成到任何 dimer 构型。请检查超胞是否过小。")
            continue

        out_root = slab_case["workdir"] / f"two_atoms_dimer_{sanitize_token(element1)}_{sanitize_token(element2)}"
        for record in records:
            case_dir = out_root / record["case_name"]
            info = {
                "parent_mode": slab_case["mode"],
                "parent_label": slab_case["label"],
                "parent_workdir": str(slab_case["workdir"].resolve()),
                "parent_source_poscar": str(slab_case["source_poscar"].resolve()),
                "adsorbate_count": 2,
                "adsorption_form": "dimer",
                "element_1_input": element1,
                "element_2_input": element2,
                "lower_element": record.get("lower_element"),
                "upper_element": record.get("upper_element"),
                "swapped_order": record.get("swapped_order"),
                "orientation": record.get("orientation"),
                "tilt_angle_deg": record.get("tilt_angle_deg"),
                "site_label": record.get("site_label"),
                "raw_site_type": record.get("raw_site_type"),
                "cart_coord": record.get("cart_coord"),
                "frac_coord": record.get("frac_coord"),
                "bond_length_A": record.get("bond_length_A"),
                "adsorption_height_A": adsorption_height,
                "fixed_bottom_layers": fixed_bottom_layers,
            }
            prepare_output_package(
                workdir=case_dir,
                structure=record["structure"],
                element_order=slab_case["element_order"],
                fixed_bottom_layers=fixed_bottom_layers,
                kspacing=kspacing,
                queue_name=queue_name,
                do_submit=do_submit,
                info_dict=info,
            )
            total_created += 1

        print(f"[完成] {slab_case['label']} 生成 dimer 构型数: {len(records)}")

    print("\n" + "=" * 60)
    print(f"双原子 dimer 构型全部处理完成，总生成数: {total_created}")


def run_two_atom_generation(slab_cases, symprec: float, kspacing: float, queue_name: str,
                            fixed_bottom_layers: int, do_submit: bool):
    element1, element2 = ask_two_atom_elements()
    two_atom_mode = ask_two_atom_mode()

    if two_atom_mode == "separate":
        run_two_atom_separate_generation(
            slab_cases=slab_cases,
            element1=element1,
            element2=element2,
            symprec=symprec,
            kspacing=kspacing,
            queue_name=queue_name,
            fixed_bottom_layers=fixed_bottom_layers,
            do_submit=do_submit,
        )
        return

    run_two_atom_dimer_generation(
        slab_cases=slab_cases,
        element1=element1,
        element2=element2,
        kspacing=kspacing,
        queue_name=queue_name,
        fixed_bottom_layers=fixed_bottom_layers,
        do_submit=do_submit,
    )


def run_multi_atom_placeholder(slab_cases, n_ads: int):
    ads_element = input(f"\n请输入 {n_ads} 个吸附原子的元素（例如 O、P）: ").strip()
    if not ads_element:
        print("吸附元素不能为空。")
        return

    operation = ask_menu_choice(
        f"{n_ads} 原子情形的操作类型（当前先搭好选项接口，后续再补全具体生成逻辑）：",
        {
            "1": "表面吸附",
            "2": "替换表面原子",
            "3": "嵌入到表面中",
            "4": "同时生成以上全部 3 种操作类型",
        },
    )

    strategy = ask_menu_choice(
        "当前占位接口中，再记录一个后续扩展策略：",
        {
            "1": "优先枚举对称不等价位点组合",
            "2": "优先枚举相邻位点/团簇构型",
            "3": "后续手动指定位点组合",
        },
    )

    op_map = {"1": "surface_adsorption", "2": "substitution", "3": "embedding", "4": "all_operations"}
    strategy_map = {
        "1": "symmetry_unique_combinations",
        "2": "neighbor_cluster_combinations",
        "3": "manual_selection_later",
    }

    for slab_case in slab_cases:
        placeholder_dir = slab_case["workdir"] / f"TODO_{n_ads}atoms_{sanitize_token(ads_element)}_{sanitize_token(op_map[operation])}"
        placeholder_dir.mkdir(parents=True, exist_ok=True)
        info = {
            "status": "placeholder_only_not_implemented_yet",
            "parent_mode": slab_case["mode"],
            "parent_label": slab_case["label"],
            "parent_workdir": str(slab_case["workdir"].resolve()),
            "adsorbate_count": n_ads,
            "adsorbate_element": ads_element,
            "operation": op_map[operation],
            "future_strategy": strategy_map[strategy],
            "note": "当前版本已实现单原子、双原子和三原子分开吸附功能；4 个及更多原子的构型生成逻辑后续可继续扩展。",
        }
        write_json(placeholder_dir / "multi_atom_placeholder.json", info)

    print("\n已为更多原子情况写出占位配置文件，但尚未生成具体结构。")
    print("后续你给出 4 个及更多原子的具体构型规则后，我可以继续把这部分补全。")

def main():
    current_dir = Path.cwd()

    if not POTCAR_ROOT.is_dir():
        print(f"错误：POTCAR 根目录不存在：{POTCAR_ROOT}")
        return

    print("========== 表面 slab + 吸附原子结构生成脚本 ==========")
    print(f"当前目录: {current_dir}")

    print("\n请输入对称分析 symprec（Å）")
    print("建议：0.01；若结构噪声较大可尝试 0.05 或 0.1")
    symprec = ask_float("symprec = ")

    print("\n接下来设置 VASP 输入参数：")
    print("reciprocal lattice vectors 包含 2π；kspacing 单位为 Å^-1，数值越小 mesh 越密。")
    print("结构优化建议：半导体 L_i*N_i≈15 -> 0.42；金属 L_i*N_i≈25 -> 0.25。")
    print("Surface/adsorption 的真空方向继续固定为 k = 1。")
    kspacing = ask_float("请输入 reciprocal-space spacing（Å^-1，例如 0.42 或 0.25）: ")
    queue_name = ask_queue_name()

    print("\n是否给 POSCAR 加 Selective dynamics，并固定底部若干层？")
    print("输入 0 表示不固定任何层")
    print("输入 1 表示固定最下面 1 层")
    print("输入 2 表示固定最下面 2 层")
    fixed_bottom_layers = ask_int("请输入固定底部层数: ", allow_zero=True)

    submit_answer = ask_yes_no("\n是否在生成后自动提交计算任务？请输入 yes 或 no: ")
    do_submit = (submit_answer == "yes")

    mode = ask_main_mode()
    if mode == "A":
        slab_cases = generate_slab_mode_cases(
            current_dir=current_dir,
            symprec=symprec,
            kspacing=kspacing,
            queue_name=queue_name,
            fixed_bottom_layers=fixed_bottom_layers,
            do_submit=do_submit,
        )
    else:
        slab_cases = generate_bulk_mode_cases(
            current_dir=current_dir,
            symprec=symprec,
            kspacing=kspacing,
            queue_name=queue_name,
            fixed_bottom_layers=fixed_bottom_layers,
            do_submit=do_submit,
        )

    if not slab_cases:
        print("未生成任何可用于后续吸附操作的表面结构，程序结束。")
        return

    n_ads = ask_adsorbate_count()
    if n_ads == 1:
        run_single_atom_generation(
            slab_cases=slab_cases,
            symprec=symprec,
            kspacing=kspacing,
            queue_name=queue_name,
            fixed_bottom_layers=fixed_bottom_layers,
            do_submit=do_submit,
        )
    elif n_ads == 2:
        run_two_atom_generation(
            slab_cases=slab_cases,
            symprec=symprec,
            kspacing=kspacing,
            queue_name=queue_name,
            fixed_bottom_layers=fixed_bottom_layers,
            do_submit=do_submit,
        )
    elif n_ads == 3:
        run_three_atom_generation(
            slab_cases=slab_cases,
            symprec=symprec,
            kspacing=kspacing,
            queue_name=queue_name,
            fixed_bottom_layers=fixed_bottom_layers,
            do_submit=do_submit,
        )
    else:
        run_multi_atom_placeholder(slab_cases=slab_cases, n_ads=n_ads)

    print("\n全部处理完成。")


if __name__ == "__main__":
    main()
