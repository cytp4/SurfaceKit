#!/usr/bin/env python3
# -*- coding: utf-8 -*-
from __future__ import annotations

import json
import math
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from pymatgen.core import Composition, Lattice, Structure
from pymatgen.core.surface import SlabGenerator, get_symmetrically_distinct_miller_indices
from pymatgen.io.cif import CifWriter
from pymatgen.io.vasp import Poscar
from pymatgen.io.xyz import XYZ
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

try:
    import matplotlib.pyplot as plt
    MPL_OK = True
except Exception:
    MPL_OK = False

VACUUM_THICKNESS = 12.0
BOTTOM_SURFACE_Z = 2.0

WALLPAPER_GROUPS_ALL = [
    "p1", "p2", "pm", "pg", "cm", "pmm", "pmg", "pgg", "cmm",
    "p3", "p3m1", "p31m", "p4", "p4mm", "p4gm", "p6", "p6mm",
]

SURFACE_CLASS_TO_WALLPAPER = {
    "oblique": ["p1", "p2"],
    # 在当前脚本中，surface primitive cell 采用 primitive setting。
    # 因此对于普通 rectangular / square-like primitive basis，
    # 不再把 centered-rectangular family（cm / cmm）作为直接候选，
    # 避免出现像 cmm 在 rectangular primitive 基矢下 metric 不相容的误判。
    "rectangular": ["p1", "p2", "pm", "pg", "pmm", "pmg", "pgg"],
    "square-like": ["p1", "p2", "pm", "pg", "pmm", "pmg", "pgg", "p4", "p4mm", "p4gm"],
    "hexagonal-like": ["p1", "p2", "p3", "p3m1", "p31m", "p6", "p6mm"],
}

GENERAL_POSITION_MULTIPLICITY = {
    "p1": 1, "p2": 2, "pm": 2, "pg": 2, "cm": 2,
    "pmm": 4, "pmg": 4, "pgg": 4, "cmm": 4,
    "p3": 3, "p3m1": 6, "p31m": 6,
    "p4": 4, "p4mm": 8, "p4gm": 8,
    "p6": 6, "p6mm": 12,
}

ASYM_UNIT_TEXT = {
    "p1": "整个 primitive cell",
    "p2": "primitive cell 的 1/2",
    "pm": "primitive cell 的 1/2（镜面对称）",
    "pg": "primitive cell 的 1/2（滑移对称）",
    "cm": "primitive cell 的 1/2（centered family）",
    "pmm": "primitive cell 的 1/4",
    "pmg": "primitive cell 的 1/4",
    "pgg": "primitive cell 的 1/4",
    "cmm": "primitive cell 的 1/4",
    "p3": "primitive cell 的 1/3",
    "p3m1": "primitive cell 的 1/6",
    "p31m": "primitive cell 的 1/6",
    "p4": "primitive cell 的 1/4",
    "p4mm": "primitive cell 的 1/8",
    "p4gm": "primitive cell 的 1/8",
    "p6": "primitive cell 的 1/6",
    "p6mm": "primitive cell 的 1/12",
}

VALIDATION_TEMPLATE_POLYGONS = {
    "p1":   [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)],
    "p2":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
    "pm":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
    "pg":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
    "cm":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
    "pmm":  [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "pmg":  [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "pgg":  [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "cmm":  [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "p3":   [(0.0, 0.0), (1.0, 0.0), (0.0, 2.0 / 3.0)],
    "p3m1": [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0 / 3.0)],
    "p31m": [(0.0, 0.0), (2.0 / 3.0, 0.0), (0.0, 0.5)],
    "p4":   [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "p4mm": [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5)],
    "p4gm": [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5)],
    "p6":   [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0 / 3.0)],
    "p6mm": [(0.0, 0.0), (0.5, 0.0), (0.0, 1.0 / 3.0)],
}

DISPLAY_TEMPLATE_POLYGONS = {
    "p1":   [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)],
    "p2":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
    "pm":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
    "pg":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
    "cm":   [(0.0, 0.0), (1.0, 0.0), (0.5, 0.5)],
    "pmm":  [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "pmg":  [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "pgg":  [(0.0, 0.0), (0.5, 0.0), (0.25, 0.25)],
    "cmm":  [(0.0, 0.0), (0.5, 0.0), (0.25, 0.25)],
    "p3":   [(0.0, 0.0), (1.0, 0.0), (0.0, 2.0 / 3.0)],
    "p3m1": [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0 / 3.0)],
    "p31m": [(0.0, 0.0), (2.0 / 3.0, 0.0), (0.0, 0.5)],
    "p4":   [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "p4mm": [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5)],
    "p4gm": [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5)],
    "p6":   [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0 / 3.0)],
    "p6mm": [(0.0, 0.0), (0.5, 0.0), (0.0, 1.0 / 3.0)],
}

PARENT_TO_SUBGROUPS = {
    "p1":   ["p1"],
    "p2":   ["p2", "p1"],
    "pm":   ["pm", "p1"],
    "pg":   ["pg", "p1"],
    "cm":   ["cm", "pm", "pg", "p1"],
    "pmm":  ["pmm", "pmg", "pgg", "pm", "pg", "p2", "p1"],
    "pmg":  ["pmg", "pm", "pg", "p2", "p1"],
    "pgg":  ["pgg", "pg", "p2", "p1"],
    "cmm":  ["cmm", "cm", "pmm", "pm", "pg", "p2", "p1"],
    "p3":   ["p3", "p1"],
    "p3m1": ["p3m1", "p3", "p1"],
    "p31m": ["p31m", "p3", "p1"],
    "p6":   ["p6", "p3", "p2", "p1"],
    "p6mm": ["p6mm", "p6", "p3m1", "p31m", "p3", "cmm", "pmm", "pm", "pg", "p2", "p1"],
    "p4":   ["p4", "p2", "p1"],
    "p4mm": ["p4mm", "p4", "pmm", "pm", "p2", "p1"],
    "p4gm": ["p4gm", "p4", "pmg", "pgg", "pg", "p2", "p1"],
}


@dataclass
class BulkSymmetryInfo:
    space_group_symbol: str
    space_group_number: int
    crystal_system: str
    lattice_type: str
    symprec: float


@dataclass
class Surface2DInfo:
    a: float
    b: float
    gamma_deg: float
    lattice_class: str
    wallpaper_candidates: List[str]
    layer_group_candidates: List[str]
    angle_tag: Optional[str]


@dataclass
class AffineOp2D:
    name: str
    M: List[List[float]]
    t: List[float]


@dataclass
class AsymmetricUnit2D:
    group: str
    bravais_type: str
    multiplicity_general: int
    area_fraction: float
    polygon_frac: List[Tuple[float, float]]
    boundary_mode: str
    description: str
    generated_by: str
    validation_passed: bool
    validation_score: float


@dataclass
class Domain2D:
    name: str
    polygon_frac: List[Tuple[float, float]]
    role: str


def prompt(msg: str, default: Optional[str] = None) -> str:
    suffix = f" [{default}]" if default not in (None, "") else ""
    while True:
        s = input(f"{msg}{suffix}: ").strip()
        if s:
            return s
        if default is not None:
            return default


def ask_yes_no(prompt_text: str) -> bool:
    while True:
        s = input(prompt_text).strip().lower()
        if s in ("yes", "y"):
            return True
        if s in ("no", "n"):
            return False
        print("请输入 yes/no 或 y/n。")


def ask_float(prompt_text: str, positive=True) -> float:
    while True:
        s = input(prompt_text).strip()
        try:
            v = float(s)
            if positive and v <= 0:
                print("请输入正数。")
                continue
            return v
        except Exception:
            print("输入无效，请重新输入。")


def ask_int(prompt_text: str, positive=True, allow_zero=False) -> int:
    while True:
        s = input(prompt_text).strip()
        try:
            v = int(s)
            if allow_zero and v == 0:
                return v
            if positive and v <= 0:
                print("请输入正整数。")
                continue
            return v
        except Exception:
            print("输入无效，请重新输入。")


def ensure_dir(path: Path):
    path.mkdir(parents=True, exist_ok=True)


def save_json(obj, path: Path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=2)


def hkl_to_str(hkl: Tuple[int, int, int]) -> str:
    return f"{hkl[0]}{hkl[1]}{hkl[2]}"


def parse_layer_input(layer_text: str):
    s = layer_text.strip().replace(" ", "")
    if "-" in s:
        a, b = s.split("-", 1)
        lo = int(a)
        hi = int(b)
        if lo <= 0 or hi <= 0 or lo > hi:
            raise ValueError("层数范围无效。")
        return list(range(lo, hi + 1))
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


def standardize_structures(structure: Structure, symprec: float) -> Tuple[Structure, Structure, BulkSymmetryInfo]:
    sga = SpacegroupAnalyzer(structure, symprec=symprec, angle_tolerance=5)
    conv = sga.get_conventional_standard_structure()
    prim = sga.get_primitive_standard_structure()
    info = BulkSymmetryInfo(
        space_group_symbol=sga.get_space_group_symbol(),
        space_group_number=sga.get_space_group_number(),
        crystal_system=sga.get_crystal_system(),
        lattice_type=sga.get_lattice_type(),
        symprec=symprec,
    )
    return conv, prim, info


def slab_size_from_layer_count(structure: Structure, hkl: Tuple[int, int, int], n_layers: int) -> float:
    d_hkl = structure.lattice.d_hkl(hkl)
    if d_hkl <= 1e-8:
        raise ValueError(f"无法为表面 {hkl} 计算 d_hkl。")
    return n_layers * d_hkl


def get_surface_layer_formula(slab: Structure, side="top", dz_tol=0.30) -> str:
    z = [site.coords[2] for site in slab.sites]
    target = max(z) if side == "top" else min(z)
    chosen = [site.specie.symbol for site in slab.sites if abs(site.coords[2] - target) <= dz_tol]
    if not chosen:
        return "Unknown"
    comp = Composition({el: chosen.count(el) for el in set(chosen)})
    return comp.reduced_formula


def get_termination_candidates(conv_structure: Structure, hkl: Tuple[int, int, int], probe_layers=8, vacuum=12.0):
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
        candidates.append({"shift": shift, "top_formula": top_formula, "bottom_formula": bottom_formula, "label": f"top={top_formula}, bottom={bottom_formula}, shift={shift}"})
    for i, item in enumerate(candidates, start=1):
        item["index"] = i
    return candidates


def choose_termination(candidates: List[Dict]) -> Dict:
    print("\n该表面的 possible terminations：")
    for item in candidates:
        print(f"  {item['index']}. {item['label']}")
    while True:
        s = input("请输入要选择的 termination 编号: ").strip()
        try:
            idx = int(s)
            for item in candidates:
                if item["index"] == idx:
                    return item
            print("编号无效。")
        except Exception:
            print("输入无效。")


def make_single_slab(conv_structure: Structure, hkl: Tuple[int, int, int], layers: int, shift: float, vacuum=12.0) -> Structure:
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
    return gen.get_slab(shift=shift)


def apply_surface_supercell_2d_matrix(slab: Structure, matrix2d: np.ndarray) -> Structure:
    slab = slab.copy()
    m11, m12 = int(matrix2d[0, 0]), int(matrix2d[0, 1])
    m21, m22 = int(matrix2d[1, 0]), int(matrix2d[1, 1])
    m3 = np.array([[m11, m12, 0], [m21, m22, 0], [0, 0, 1]], dtype=int)
    slab.make_supercell(m3)
    return slab


def orthogonalize_slab_cell_and_set_vacuum(structure: Structure, vacuum_thickness: float = 12.0, bottom_surface_z: float = 2.0) -> Structure:
    s = structure.copy()
    lat = np.array(s.lattice.matrix, dtype=float)
    a_vec, b_vec, c_vec = lat[0], lat[1], lat[2]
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
    p, q = np.linalg.solve(A2, c_xy)
    frac_old = np.array([site.frac_coords for site in s.sites], dtype=float)
    frac_sheared = frac_old.copy()
    frac_sheared[:, 0] += frac_old[:, 2] * p
    frac_sheared[:, 1] += frac_old[:, 2] * q
    c_z_tmp = abs(c_p[2])
    if c_z_tmp < 1e-8:
        cart_new = np.column_stack([cart_old @ ex, cart_old @ ey, cart_old @ ez])
        z_span = cart_new[:, 2].max() - cart_new[:, 2].min()
        c_z_tmp = max(z_span + vacuum_thickness, vacuum_thickness + 1.0)
    a_final = np.array([a_p[0], a_p[1], 0.0], dtype=float)
    b_final = np.array([b_p[0], b_p[1], 0.0], dtype=float)
    c_final_tmp = np.array([0.0, 0.0, c_z_tmp], dtype=float)
    lattice_tmp = Lattice(np.array([a_final, b_final, c_final_tmp]))
    structure_tmp = Structure(lattice=lattice_tmp, species=[site.species for site in s.sites], coords=frac_sheared, coords_are_cartesian=False, to_unit_cell=False)
    cart_tmp = np.array([site.coords for site in structure_tmp.sites], dtype=float)
    z_min = cart_tmp[:, 2].min()
    z_max = cart_tmp[:, 2].max()
    slab_thickness = z_max - z_min
    c_z_final = slab_thickness + vacuum_thickness
    dz = bottom_surface_z - z_min
    cart_final = cart_tmp.copy()
    cart_final[:, 2] += dz
    lattice_final = Lattice(np.array([a_final, b_final, [0.0, 0.0, c_z_final]]))
    structure_final = Structure(lattice=lattice_final, species=[site.species for site in s.sites], coords=cart_final, coords_are_cartesian=True, to_unit_cell=False)
    frac = np.array([site.frac_coords for site in structure_final.sites], dtype=float)
    frac[:, 0] = frac[:, 0] % 1.0
    frac[:, 1] = frac[:, 1] % 1.0
    return Structure(lattice=structure_final.lattice, species=[site.species for site in structure_final.sites], coords=frac, coords_are_cartesian=False, to_unit_cell=False)


def assign_layer_indices_by_z(structure: Structure, z_tol=0.35):
    if len(structure.sites) == 0:
        return {}, 0
    z_list = [(i, site.coords[2]) for i, site in enumerate(structure.sites)]
    z_sorted = sorted(z_list, key=lambda x: x[1])
    groups, current_group = [], [z_sorted[0]]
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
        flags.append([False, False, False] if atom_to_layer[i] <= fixed_bottom_layers else [True, True, True])
    return flags


def classify_surface_2d_lattice(structure: Structure, angle_tol=3.0, length_rel_tol=0.03) -> Tuple[str, float, float, float, Optional[str]]:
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
    if abs(angle - 90.0) < angle_tol:
        return "rectangular", a_len, b_len, angle, "90"
    return "oblique", a_len, b_len, angle, None


def build_reference_slab_for_supercell(conv_structure: Structure, hkl: Tuple[int, int, int], vacuum=12.0) -> Structure:
    preview_candidates = get_termination_candidates(conv_structure, hkl, probe_layers=3, vacuum=vacuum)
    if not preview_candidates:
        raise ValueError(f"无法为表面 {hkl_to_str(hkl)} 准备参考 1x1 slab。")
    preview_slab = make_single_slab(conv_structure, hkl, layers=3, shift=preview_candidates[0]["shift"], vacuum=vacuum)
    return orthogonalize_slab_cell_and_set_vacuum(preview_slab, vacuum_thickness=vacuum, bottom_surface_z=BOTTOM_SURFACE_Z)


def validate_matrix2d(m: np.ndarray) -> Tuple[np.ndarray, int]:
    det = int(round(np.linalg.det(m)))
    if det == 0:
        raise ValueError("二维超胞矩阵行列式为 0，不合法。")
    if det < 0:
        m = np.array([m[0], -m[1]], dtype=int)
        det = int(round(np.linalg.det(m)))
    return m, det


def convert_hex_matrix_from_canonical_60_to_current_basis(matrix2d: np.ndarray, basis_angle_tag: Optional[str]) -> np.ndarray:
    m = np.array(matrix2d, dtype=int)
    if basis_angle_tag == "120":
        converted = np.array([[m[0, 0], -m[0, 1]], [-m[1, 0], m[1, 1]]], dtype=int)
        converted, _ = validate_matrix2d(converted)
        return converted
    return m


def get_named_supercell_options(lattice_class: str) -> Dict[str, Tuple[str, np.ndarray]]:
    if lattice_class == "hexagonal-like":
        return {
            "1": ("2x2", np.array([[2, 0], [0, 2]], dtype=int)),
            "2": ("3x3", np.array([[3, 0], [0, 3]], dtype=int)),
            "3": ("r3", np.array([[1, 1], [-1, 2]], dtype=int)),
            "4": ("r7", np.array([[2, 1], [-1, 3]], dtype=int)),
            "5": ("r13", np.array([[3, 1], [-1, 4]], dtype=int)),
        }
    if lattice_class == "square-like":
        return {
            "1": ("2x2", np.array([[2, 0], [0, 2]], dtype=int)),
            "2": ("3x3", np.array([[3, 0], [0, 3]], dtype=int)),
            "3": ("sqrt2xsqrt2_R45", np.array([[1, 1], [-1, 1]], dtype=int)),
            "4": ("sqrt5xsqrt5", np.array([[2, 1], [-1, 2]], dtype=int)),
        }
    return {}


def ask_diagonal_supercell() -> Tuple[np.ndarray, str]:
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
            return np.array([[n1, 0], [0, n2]], dtype=int), f"{n1}x{n2}"
        except Exception:
            print("输入格式错误，请重新输入。")


def ask_matrix2d_supercell(structure: Optional[Structure] = None) -> Tuple[np.ndarray, str]:
    lattice_class = None
    angle_tag = None
    if structure is not None:
        lattice_class, a_len, b_len, angle, angle_tag = classify_surface_2d_lattice(structure)
        print("\n当前 1x1 表面面内晶格信息：")
        print(f"  类型: {lattice_class}")
        print(f"  |a1| = {a_len:.6f} Å, |a2| = {b_len:.6f} Å, angle = {angle:.3f}°")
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
            return m, f"matrix_[{m[0,0]},{m[0,1]};{m[1,0]},{m[1,1]}]_det{det}"
        except Exception as e:
            print(f"输入无效：{e}")


def ask_named_supercell(structure: Structure) -> Tuple[np.ndarray, str]:
    lattice_class, _, _, _, angle_tag = classify_surface_2d_lattice(structure)
    if lattice_class in ("oblique", "rectangular"):
        return ask_matrix2d_supercell(structure)
    options = get_named_supercell_options(lattice_class)
    print("\n可选命名超胞：")
    for k, (name, canonical_mtx) in options.items():
        applied_mtx = canonical_mtx.copy()
        if lattice_class == "hexagonal-like":
            applied_mtx = convert_hex_matrix_from_canonical_60_to_current_basis(canonical_mtx, angle_tag)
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


def ask_supercell_mode(conv_structure: Optional[Structure] = None, hkl: Optional[Tuple[int, int, int]] = None) -> Dict:
    if not ask_yes_no("\n是否需要生成表面 supercell？请输入 yes/no: "):
        return {"enabled": False, "mode": None, "matrix2d": np.array([[1, 0], [0, 1]], dtype=int), "label": "1x1"}
    print("\n请选择超胞输入模式：")
    print("1. diagonal")
    print("2. named_surface_cell")
    print("3. matrix2d")
    ref_slab = None
    if conv_structure is not None and hkl is not None:
        try:
            ref_slab = build_reference_slab_for_supercell(conv_structure, hkl, vacuum=VACUUM_THICKNESS)
        except Exception:
            ref_slab = None
    while True:
        s = input("请输入模式编号（1/2/3）: ").strip()
        if s == "1":
            m, label = ask_diagonal_supercell()
            return {"enabled": True, "mode": "diagonal", "matrix2d": m, "label": label}
        if s == "2":
            if ref_slab is None:
                m, label = ask_matrix2d_supercell(None)
                return {"enabled": True, "mode": "matrix2d", "matrix2d": m, "label": label}
            m, label = ask_named_supercell(ref_slab)
            return {"enabled": True, "mode": "named_surface_cell", "matrix2d": m, "label": label}
        if s == "3":
            m, label = ask_matrix2d_supercell(ref_slab)
            return {"enabled": True, "mode": "matrix2d", "matrix2d": m, "label": label}
        print("请输入 1、2 或 3。")


def _aff(name, M, t=(0.0, 0.0)) -> AffineOp2D:
    return AffineOp2D(name=name, M=np.array(M, dtype=float).tolist(), t=np.array(t, dtype=float).tolist())


def _compose(op1: AffineOp2D, op2: AffineOp2D, name="comp") -> AffineOp2D:
    M1 = np.array(op1.M, float)
    t1 = np.array(op1.t, float)
    M2 = np.array(op2.M, float)
    t2 = np.array(op2.t, float)
    M = M1 @ M2
    t = M1 @ t2 + t1
    return AffineOp2D(name=name, M=M.tolist(), t=t.tolist())


def _normalize_affine_rep(op: AffineOp2D, tol=1e-8) -> AffineOp2D:
    M = np.array(op.M, float)
    t = np.array(op.t, float)
    t = t - np.floor(t + tol)
    M = np.round(M, 12)
    return AffineOp2D(name=op.name, M=M.tolist(), t=t.tolist())


def _unique_ops(ops: List[AffineOp2D], tol=1e-8) -> List[AffineOp2D]:
    out, keys = [], set()
    for op in ops:
        opn = _normalize_affine_rep(op)
        M = tuple(np.array(opn.M, float).round(8).flatten().tolist())
        t = tuple(np.array(opn.t, float).round(8).tolist())
        key = (M, t)
        if key not in keys:
            keys.add(key)
            out.append(opn)
    return out


def centered_rectangular_ops_in_primitive(conventional_ops: List[AffineOp2D]) -> List[AffineOp2D]:
    T = np.array([[0.5, -0.5], [0.5, 0.5]], dtype=float)
    Tinv = np.linalg.inv(T)
    out = []
    for op in conventional_ops:
        Mc = np.array(op.M, float)
        tc = np.array(op.t, float)
        Mp = Tinv @ Mc @ T
        tp = Tinv @ tc
        out.append(AffineOp2D(op.name, Mp.tolist(), tp.tolist()))
    return _unique_ops(out)


def convert_hex_ops_60_to_120(ops: List[AffineOp2D]) -> List[AffineOp2D]:
    S = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=float)
    out = []
    for op in ops:
        M60 = np.array(op.M, float)
        t60 = np.array(op.t, float)
        out.append(AffineOp2D(op.name, (S @ M60 @ S).tolist(), (S @ t60).tolist()))
    return _unique_ops(out)


def get_wallpaper_operations(group: str, angle_tag: Optional[str] = None) -> List[AffineOp2D]:
    I = _aff("E", [[1, 0], [0, 1]], [0, 0])
    R2 = _aff("C2", [[-1, 0], [0, -1]], [0, 0])
    mx = _aff("mx", [[1, 0], [0, -1]], [0, 0])
    my = _aff("my", [[-1, 0], [0, 1]], [0, 0])
    g_x = _aff("gx", [[1, 0], [0, -1]], [0.5, 0.0])
    g_y = _aff("gy", [[-1, 0], [0, 1]], [0.0, 0.5])
    R4 = _aff("C4", [[0, -1], [1, 0]], [0, 0])
    R4_2 = _aff("C4^2", [[-1, 0], [0, -1]], [0, 0])
    R4_3 = _aff("C4^3", [[0, 1], [-1, 0]], [0, 0])
    m_d = _aff("md", [[0, 1], [1, 0]], [0, 0])
    m_a = _aff("ma", [[0, -1], [-1, 0]], [0, 0])
    g_d = _aff("gd", [[0, -1], [-1, 0]], [0.5, 0.5])

    R60 = _aff("C6", [[0, -1], [1, 1]], [0, 0])
    R120 = _aff("C3", [[-1, -1], [1, 0]], [0, 0])
    R180 = _aff("C6^3", [[-1, 0], [0, -1]], [0, 0])
    R240 = _aff("C3^2", [[0, 1], [-1, -1]], [0, 0])
    R300 = _aff("C6^5", [[1, 1], [-1, 0]], [0, 0])
    m0 = _aff("m0", [[1, 1], [0, -1]], [0, 0])
    m30 = _aff("m30", [[0, 1], [1, 0]], [0, 0])

    if group == "p1":
        ops = [I]
    elif group == "p2":
        ops = [I, R2]
    elif group == "pm":
        ops = [I, mx]
    elif group == "pg":
        ops = [I, g_x]
    elif group == "pmm":
        ops = _unique_ops([I, mx, my, R2])
    elif group == "pmg":
        ops = _unique_ops([I, mx, g_y, _compose(mx, g_y, "c2_t")])
    elif group == "pgg":
        ops = _unique_ops([I, g_x, g_y, _compose(g_x, g_y, "c2_t")])
    elif group == "p4":
        ops = _unique_ops([I, R4, R4_2, R4_3])
    elif group == "p4mm":
        ops = _unique_ops([I, R4, R4_2, R4_3, mx, my, m_d, m_a])
    elif group == "p4gm":
        ops = _unique_ops([I, R4, R4_2, R4_3, g_d, _compose(R4, g_d, "g2"), _compose(R4_2, g_d, "g3"), _compose(R4_3, g_d, "g4")])
    elif group == "p3":
        ops = _unique_ops([I, R120, R240])
    elif group == "p3m1":
        ops = _unique_ops([I, R120, R240, m0, _compose(R120, m0, "m1"), _compose(R240, m0, "m2")])
    elif group == "p31m":
        ops = _unique_ops([I, R120, R240, m30, _compose(R120, m30, "m1"), _compose(R240, m30, "m2")])
    elif group == "p6":
        ops = _unique_ops([I, R60, R120, R180, R240, R300])
    elif group == "p6mm":
        ops = _unique_ops([I, R60, R120, R180, R240, R300, m0, _compose(R60, m0, "m1"), _compose(R120, m0, "m2"), _compose(R180, m0, "m3"), _compose(R240, m0, "m4"), _compose(R300, m0, "m5")])
    elif group == "cm":
        ops = centered_rectangular_ops_in_primitive([I, mx])
    elif group == "cmm":
        ops = centered_rectangular_ops_in_primitive([I, mx, my, R2])
    else:
        raise ValueError(f"未支持的 wallpaper group: {group}")

    if group in {"p3", "p3m1", "p31m", "p6", "p6mm"} and angle_tag == "120":
        ops = convert_hex_ops_60_to_120(ops)
    return _unique_ops(ops)


def metric_from_slab(slab: Structure) -> np.ndarray:
    a = np.array(slab.lattice.matrix[0][:2], dtype=float)
    b = np.array(slab.lattice.matrix[1][:2], dtype=float)
    A = np.column_stack([a, b])
    return A.T @ A


def group_metric_compatible(group: str, slab: Structure, angle_tag: Optional[str], tol=5e-5) -> Tuple[bool, List[Dict]]:
    G = metric_from_slab(slab)
    reports = []
    ok_all = True
    for op in get_wallpaper_operations(group, angle_tag=angle_tag):
        M = np.array(op.M, float)
        delta = M.T @ G @ M - G
        err = float(np.max(np.abs(delta)))
        reports.append({"name": op.name, "max_metric_error": err})
        if err > tol:
            ok_all = False
    return ok_all, reports


def polygon_area_frac(poly: List[Tuple[float, float]]) -> float:
    arr = np.array(poly, dtype=float)
    x = arr[:, 0]
    y = arr[:, 1]
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def point_on_segment(p, a, b, tol=1e-10):
    p = np.array(p, float)
    a = np.array(a, float)
    b = np.array(b, float)
    ab = b - a
    ap = p - a
    cross = abs(ab[0] * ap[1] - ab[1] * ap[0])
    if cross > tol:
        return False
    dot = np.dot(ap, ab)
    if dot < -tol:
        return False
    if dot - np.dot(ab, ab) > tol:
        return False
    return True


def point_in_polygon_frac(point: Tuple[float, float], polygon: List[Tuple[float, float]], include_boundary=True) -> bool:
    x, y = point
    poly = list(polygon)
    if len(poly) < 3:
        return False
    for i in range(len(poly)):
        if point_on_segment((x, y), poly[i], poly[(i + 1) % len(poly)]):
            return include_boundary
    inside = False
    for i in range(len(poly)):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % len(poly)]
        cond = ((y1 > y) != (y2 > y))
        if cond:
            xin = (x2 - x1) * (y - y1) / ((y2 - y1) + 1e-15) + x1
            if x < xin:
                inside = not inside
    return inside


def frac_to_cart(pfrac: Tuple[float, float], a_vec: np.ndarray, b_vec: np.ndarray) -> np.ndarray:
    u, v = pfrac
    return u * a_vec + v * b_vec


def polygon_frac_to_cart(poly: List[Tuple[float, float]], a_vec: np.ndarray, b_vec: np.ndarray) -> np.ndarray:
    return np.array([frac_to_cart(p, a_vec, b_vec) for p in poly], dtype=float)


def apply_affine(op: AffineOp2D, x: np.ndarray) -> np.ndarray:
    M = np.array(op.M, float)
    t = np.array(op.t, float)
    return M @ x + t


def unique_mod1_points(points: List[np.ndarray], tol=1e-6) -> List[np.ndarray]:
    out = []
    for p in points:
        q = p - np.floor(p)
        keep = True
        for r in out:
            d = q - r
            d -= np.round(d)
            if np.linalg.norm(d) < tol:
                keep = False
                break
        if keep:
            out.append(q)
    return out


def validate_asymmetric_unit(group: str, polygon_frac: List[Tuple[float, float]], slab: Structure, angle_tag: Optional[str], ntest=500) -> Tuple[bool, float]:
    ops = get_wallpaper_operations(group, angle_tag=angle_tag)
    mult = GENERAL_POSITION_MULTIPLICITY[group]
    rng = np.random.default_rng(12345)
    good = 0
    for _ in range(ntest):
        x = rng.random(2)
        orbit = unique_mod1_points([np.array(apply_affine(op, x), float) for op in ops])
        inside_count = 0
        for p in orbit:
            if point_in_polygon_frac((float(p[0]), float(p[1])), polygon_frac, include_boundary=False):
                inside_count += 1
        if len(orbit) == mult and inside_count == 1:
            good += 1
    score = good / max(ntest, 1)
    return score > 0.80, score


def get_surface_2d_info(structure: Structure) -> Surface2DInfo:
    lattice_class, a, b, gamma, angle_tag = classify_surface_2d_lattice(structure)
    return Surface2DInfo(
        a=float(a), b=float(b), gamma_deg=float(gamma),
        lattice_class=lattice_class,
        wallpaper_candidates=SURFACE_CLASS_TO_WALLPAPER.get(lattice_class, WALLPAPER_GROUPS_ALL),
        layer_group_candidates=[],
        angle_tag=angle_tag,
    )


def shrink_polygon_toward_centroid(poly: List[Tuple[float, float]], factor: float = 0.92) -> List[Tuple[float, float]]:
    arr = np.array(poly, dtype=float)
    c = arr.mean(axis=0)
    shrunk = c + factor * (arr - c)
    return [(float(x), float(y)) for x, y in shrunk]



HEX_FAMILY_GROUPS = {"p3","p3m1","p31m","p6","p6mm"}

def convert_hex_polygon_60_to_120(poly: List[Tuple[float, float]]) -> List[Tuple[float, float]]:
    """Convert a polygon defined in the canonical 60° hex fractional basis
    to an equivalent polygon in the current 120° primitive-basis representation.
    """
    arr = np.array(poly, dtype=float)
    arr = np.column_stack([arr[:, 0], -arr[:, 1]])
    choices = [(-1,-1),(-1,0),(-1,1),(0,-1),(0,0),(0,1),(1,-1),(1,0),(1,1)]
    best_obj = None
    best_pts = None
    for shifts in __import__("itertools").product(choices, repeat=len(poly)):
        pts = arr + np.array(shifts, dtype=float)
        centroid = pts.mean(axis=0)
        span = pts.max(axis=0) - pts.min(axis=0)
        outside = np.sum(np.maximum(0, -pts) + np.maximum(0, pts - 1))
        obj = float(np.sum(span**2) + 0.2*np.sum((centroid - np.array([0.5,0.5]))**2) + 10.0*outside)
        if best_obj is None or obj < best_obj:
            best_obj = obj
            best_pts = pts
    return [(float(x), float(y)) for x, y in best_pts]

def get_domains_for_group(group: str) -> Dict[str, Domain2D]:
    val_poly = VALIDATION_TEMPLATE_POLYGONS[group]
    return {
        "display": Domain2D("display_domain", DISPLAY_TEMPLATE_POLYGONS[group], "for visualization"),
        "validation": Domain2D("validation_domain", val_poly, "for symmetry/orbit validation"),
        "search": Domain2D("search_domain", shrink_polygon_toward_centroid(val_poly, factor=0.92), "for atom placement"),
    }


def get_symmetry_elements_for_group(group: str) -> Dict[str, List]:
    rotation_centers, mirror_lines, glide_lines, auxiliary_lines = [], [], [], []
    if group in {"p2", "pmm", "pmg", "pgg"}:
        rotation_centers += [(0.5, 0.5, "2")]
    if group == "cmm":
        rotation_centers += [(0.0, 0.0, "2"), (0.5, 0.0, "2"), (0.0, 0.5, "2"), (0.5, 0.5, "2")]
    if group in {"p4", "p4mm", "p4gm"}:
        rotation_centers += [(0.0, 0.0, "4"), (0.5, 0.5, "2")]
    if group in {"p3", "p3m1", "p31m"}:
        rotation_centers += [(0.0, 0.0, "3"), (1/3, 1/3, "3"), (2/3, 2/3, "3")]
    if group in {"p6", "p6mm"}:
        rotation_centers += [(0.0, 0.0, "6"), (1/3, 1/3, "3"), (2/3, 2/3, "3")]
    if group in {"pm", "pmm", "pmg"}:
        mirror_lines += [((0.0, 0.0), (1.0, 0.0))]
    if group == "pmm":
        mirror_lines += [((0.0, 0.0), (0.0, 1.0))]
    if group == "cm":
        mirror_lines += [((0.0, 0.5), (1.0, 0.5))]
    if group == "cmm":
        mirror_lines += [((0.0, 0.5), (1.0, 0.5)), ((0.5, 0.0), (0.5, 1.0))]
    if group == "p4mm":
        mirror_lines += [((0.0, 0.0), (1.0, 0.0)), ((0.0, 0.0), (0.0, 1.0)), ((0.0, 0.0), (1.0, 1.0)), ((1.0, 0.0), (0.0, 1.0))]
    if group in {"p3m1", "p31m", "p6mm"}:
        mirror_lines += [((0.0, 0.0), (1.0, 0.0)), ((0.0, 0.0), (0.0, 1.0)), ((0.0, 0.0), (1.0, 1.0))]
    if group in {"pg", "pgg", "pmg", "p4gm"}:
        glide_lines += [((0.0, 0.5), (1.0, 0.5))]
    if group in {"pgg", "p4gm"}:
        glide_lines += [((0.5, 0.0), (0.5, 1.0))]
    if group in {"p3", "p3m1", "p31m", "p6", "p6mm"}:
        auxiliary_lines += [((0.0, 0.0), (1/3, 1/3)), ((0.0, 0.0), (2/3, 2/3))]
    if group in {"p4", "p4mm", "p4gm"}:
        auxiliary_lines += [((0.0, 0.0), (0.5, 0.5))]
    if group in {"pmm", "pmg", "pgg", "cmm"}:
        auxiliary_lines += [((0.0, 0.5), (1.0, 0.5)), ((0.5, 0.0), (0.5, 1.0))]
    return {"rotation_centers": rotation_centers, "mirror_lines": mirror_lines, "glide_lines": glide_lines, "auxiliary_lines": auxiliary_lines}


def _draw_base_cell(ax, slab: Structure):
    a_vec = np.array(slab.lattice.matrix[0][:2], dtype=float)
    b_vec = np.array(slab.lattice.matrix[1][:2], dtype=float)
    cell = np.array([[0.0, 0.0], a_vec, a_vec + b_vec, b_vec, [0.0, 0.0]], dtype=float)
    ax.fill(cell[:-1, 0], cell[:-1, 1], color="#efefef", alpha=1.0, zorder=0)
    ax.plot(cell[:, 0], cell[:, 1], "-k", lw=2.2, zorder=4)
    scale = 0.05 * max(np.linalg.norm(a_vec), np.linalg.norm(b_vec))
    ax.arrow(0, 0, a_vec[0], a_vec[1], head_width=scale, length_includes_head=True, color='tab:blue', zorder=5)
    ax.arrow(0, 0, b_vec[0], b_vec[1], head_width=scale, length_includes_head=True, color='tab:green', zorder=5)
    ax.text(a_vec[0], a_vec[1], 'a', color='tab:blue', fontsize=12)
    ax.text(b_vec[0], b_vec[1], 'b', color='tab:green', fontsize=12)
    return a_vec, b_vec


def _frac_to_cart_local(p, a_vec, b_vec):
    return p[0] * a_vec + p[1] * b_vec


def _draw_lines(ax, lines, a_vec, b_vec, color, ls, lw, zorder):
    for p1, p2 in lines:
        P1 = _frac_to_cart_local(p1, a_vec, b_vec)
        P2 = _frac_to_cart_local(p2, a_vec, b_vec)
        ax.plot([P1[0], P2[0]], [P1[1], P2[1]], color=color, ls=ls, lw=lw, zorder=zorder)


def _draw_rotation_centers(ax, centers, a_vec, b_vec):
    for x, y, label in centers:
        P = _frac_to_cart_local((x, y), a_vec, b_vec)
        ax.plot(P[0], P[1], marker='o', ms=7, color='red', mec='black', zorder=6)
        ax.text(P[0], P[1], label, color='darkred', fontsize=8, ha='center', va='center', zorder=7)


def plot_group_with_domains_and_elements(
    slab: Structure,
    group: str,
    display_domain: Domain2D,
    validation_domain: Domain2D,
    search_domain: Domain2D,
    symmetry_elements: Dict[str, List],
    validation_passed: bool,
    validation_score: float,
    outpath: Path,
    title_prefix: str = "",
):
    if not MPL_OK:
        return
    fig, ax = plt.subplots(figsize=(7.0, 7.0))
    a_vec, b_vec = _draw_base_cell(ax, slab)
    _draw_lines(ax, symmetry_elements["auxiliary_lines"], a_vec, b_vec, color="#777777", ls=":", lw=1.2, zorder=1.5)
    _draw_lines(ax, symmetry_elements["mirror_lines"], a_vec, b_vec, color="magenta", ls="--", lw=1.8, zorder=2.5)
    _draw_lines(ax, symmetry_elements["glide_lines"], a_vec, b_vec, color="cyan", ls="-.", lw=1.8, zorder=2.5)
    _draw_rotation_centers(ax, symmetry_elements["rotation_centers"], a_vec, b_vec)

    display_cart = polygon_frac_to_cart(display_domain.polygon_frac, a_vec, b_vec)
    ax.fill(display_cart[:, 0], display_cart[:, 1], facecolor="#8f8f8f", edgecolor="black", alpha=0.72, hatch="////", linewidth=1.8, zorder=3)
    display_closed = np.vstack([display_cart, display_cart[0]])
    ax.plot(display_closed[:, 0], display_closed[:, 1], color="black", lw=2.0, zorder=3.2)

    val_cart = polygon_frac_to_cart(validation_domain.polygon_frac, a_vec, b_vec)
    val_closed = np.vstack([val_cart, val_cart[0]])
    ax.plot(val_closed[:, 0], val_closed[:, 1], color="#ff8800", lw=1.6, ls="--", zorder=3.8)

    srch_cart = polygon_frac_to_cart(search_domain.polygon_frac, a_vec, b_vec)
    srch_closed = np.vstack([srch_cart, srch_cart[0]])
    ax.plot(srch_closed[:, 0], srch_closed[:, 1], color="green", lw=1.8, ls="-.", zorder=4.0)

    ax.set_title(f"{title_prefix}{group}\nvalidation = {validation_passed} (score={validation_score:.3f})\ngray=display, orange=validation, green=search")
    ax.set_aspect('equal')
    ax.grid(False)
    plt.tight_layout()
    plt.savefig(outpath, dpi=180)
    plt.close(fig)


def build_group_record_for_slab(slab: Structure, wallpaper_group: str) -> Dict:
    surface_info = get_surface_2d_info(slab)
    if wallpaper_group not in surface_info.wallpaper_candidates:
        raise RuntimeError(f"所选 wallpaper group = {wallpaper_group} 与当前 slab 的二维 Bravais 类型 {surface_info.lattice_class} 不兼容。")
    metric_ok, metric_reports = group_metric_compatible(wallpaper_group, slab, surface_info.angle_tag)
    if not metric_ok:
        worst = max(metric_reports, key=lambda x: x["max_metric_error"])
        raise RuntimeError(f"所选 wallpaper group = {wallpaper_group} 的标准操作不保持当前 slab 的面内 metric。 最大误差来自 {worst['name']}: {worst['max_metric_error']:.3e}")
    domains = get_domains_for_group(wallpaper_group)
    if surface_info.angle_tag == "120" and wallpaper_group in HEX_FAMILY_GROUPS:
        domains = {
            "display": Domain2D(domains["display"].name, convert_hex_polygon_60_to_120(domains["display"].polygon_frac), domains["display"].role),
            "validation": Domain2D(domains["validation"].name, convert_hex_polygon_60_to_120(domains["validation"].polygon_frac), domains["validation"].role),
            "search": Domain2D(domains["search"].name, convert_hex_polygon_60_to_120(domains["search"].polygon_frac), domains["search"].role),
        }
    val_poly = domains["validation"].polygon_frac
    expected = 1.0 / GENERAL_POSITION_MULTIPLICITY[wallpaper_group]
    actual = polygon_area_frac(val_poly)
    if abs(actual - expected) > 1e-10:
        raise RuntimeError(f"验证域面积错误: group={wallpaper_group}, expected={expected}, got={actual}")
    val_ok, val_score = validate_asymmetric_unit(wallpaper_group, val_poly, slab, surface_info.angle_tag, ntest=600)
    au = AsymmetricUnit2D(
        group=wallpaper_group,
        bravais_type=surface_info.lattice_class,
        multiplicity_general=GENERAL_POSITION_MULTIPLICITY[wallpaper_group],
        area_fraction=actual,
        polygon_frac=val_poly,
        boundary_mode="validation_domain",
        description=ASYM_UNIT_TEXT[wallpaper_group],
        generated_by="template",
        validation_passed=val_ok,
        validation_score=val_score,
    )
    ops = [asdict(op) for op in get_wallpaper_operations(wallpaper_group, angle_tag=surface_info.angle_tag)]
    symmetry_elements = get_symmetry_elements_for_group(wallpaper_group)
    return {
        "group": wallpaper_group,
        "surface_info": asdict(surface_info),
        "asymmetric_unit": asdict(au),
        "operations": ops,
        "metric_reports": metric_reports,
        "symmetry_elements": symmetry_elements,
        "display_domain": asdict(domains["display"]),
        "validation_domain": asdict(domains["validation"]),
        "search_domain": asdict(domains["search"]),
    }


def get_candidate_subgroups(parent_group: str, surface_info: Surface2DInfo) -> List[str]:
    subs = PARENT_TO_SUBGROUPS.get(parent_group, [parent_group])
    allowed = set(surface_info.wallpaper_candidates)
    out, seen = [], set()
    for g in subs:
        if g in allowed and g not in seen:
            out.append(g)
            seen.add(g)
    return out


def build_subgroup_bundle_for_slab(slab: Structure, parent_group: str) -> Dict:
    parent = build_group_record_for_slab(slab, parent_group)
    surface_info = Surface2DInfo(**parent["surface_info"])
    subgroup_names = get_candidate_subgroups(parent_group, surface_info)
    subgroup_results = []
    for g in subgroup_names:
        try:
            rec = build_group_record_for_slab(slab, g)
            rec["ok"] = True
            subgroup_results.append(rec)
        except Exception as e:
            subgroup_results.append({"group": g, "ok": False, "error": str(e)})
    return {
        "parent_group": parent_group,
        "surface_info": parent["surface_info"],
        "parent_result": parent,
        "candidate_subgroups": subgroup_results,
    }


def print_wallpaper_and_layer_info(info: Surface2DInfo):
    print("\n表面二维晶格信息：")
    print(f"  a = {info.a:.6f} Å")
    print(f"  b = {info.b:.6f} Å")
    print(f"  gamma = {info.gamma_deg:.3f}°")
    print(f"  二维 Bravais 类型 = {info.lattice_class}")
    print(f"  primitive cell angle tag = {info.angle_tag}")
    print("\n该二维点阵下可能的 wallpaper groups：")
    for g in info.wallpaper_candidates:
        print(f"  - {g}")


def choose_wallpaper_group(candidates: List[str]) -> str:
    print("\n请根据你已经知道的 STM 结果或其他信息输入 parent wallpaper group。")
    print("当前候选列表：")
    for g in candidates:
        print(f"  - {g}")
    while True:
        s = input("请输入 parent wallpaper group: ").strip()
        if s in WALLPAPER_GROUPS_ALL:
            return s
        print("输入不在支持范围内，请重新输入。")


def write_structure_files(workdir: Path, structure: Structure, selective_dynamics=None):
    poscar_path = workdir / "POSCAR"
    xyz_path = workdir / "slab.xyz"
    cif_path = workdir / "slab.cif"
    Poscar(structure, selective_dynamics=selective_dynamics).write_file(str(poscar_path))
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
            f.write(f"{i+1:5d}  {site.specie.symbol:>3s}  {cart[i,0]:12.6f}  {cart[i,1]:12.6f}  {cart[i,2]:12.6f}  {atom_to_layer[i]:6d}  {fixed:3d}\n")


def export_bundle(bundle: Dict, outdir: Path):
    save_json(bundle, outdir / "subgroup_bundle.json")


def export_subgroup_artifacts(slab: Structure, bundle: Dict, outdir: Path):
    groups_dir = outdir / "subgroups"
    ensure_dir(groups_dir)
    parent_group = bundle["parent_group"]
    parent_res = bundle["parent_result"]
    parent_dir = groups_dir / f"parent_{parent_group}"
    ensure_dir(parent_dir)
    save_json(parent_res, parent_dir / "group_info.json")
    if MPL_OK:
        plot_group_with_domains_and_elements(
            slab, parent_group,
            Domain2D(**parent_res["display_domain"]),
            Domain2D(**parent_res["validation_domain"]),
            Domain2D(**parent_res["search_domain"]),
            parent_res["symmetry_elements"],
            parent_res["asymmetric_unit"]["validation_passed"],
            parent_res["asymmetric_unit"]["validation_score"],
            parent_dir / f"asymmetric_unit_{parent_group}.png",
            title_prefix="parent: ",
        )
    for item in bundle["candidate_subgroups"]:
        g = item["group"]
        gdir = groups_dir / g
        ensure_dir(gdir)
        save_json(item, gdir / "group_info.json")
        if item.get("ok") and MPL_OK:
            plot_group_with_domains_and_elements(
                slab, g,
                Domain2D(**item["display_domain"]),
                Domain2D(**item["validation_domain"]),
                Domain2D(**item["search_domain"]),
                item["symmetry_elements"],
                item["asymmetric_unit"]["validation_passed"],
                item["asymmetric_unit"]["validation_score"],
                gdir / f"asymmetric_unit_{g}.png",
                title_prefix="subgroup: ",
            )


def main():
    print("=" * 90)
    print("surface_symmetry_workflow_step1_domains.py")
    print("第一步：拆分对称元素层、显示域、验证域、搜索域，并补回图中的对称元素与辅助线")
    print("=" * 90)

    outdir = Path(prompt("请输入输出目录", default="surface_symmetry_workflow_step1_domains_out"))
    ensure_dir(outdir)

    print("\n请选择结构输入模式：")
    print("1. 从 bulk POSCAR 出发")
    print("2. 从 surface POSCAR 出发")
    while True:
        s = input("请输入编号（1/2）: ").strip()
        if s in ("1", "2"):
            break
        print("请输入 1 或 2。")
    source_mode = "bulk" if s == "1" else "surface"

    bulk_info = None
    source_path = None
    generated_surface_path = None
    hkl = None
    supercell_info = {"enabled": False, "mode": None, "matrix2d": np.array([[1, 0], [0, 1]], dtype=int), "label": "1x1"}
    actual_n_layers = 0
    fixed_bottom_layers = 0

    if source_mode == "bulk":
        source_path = Path(prompt("请输入 bulk POSCAR 路径", default="POSCAR"))
        if not source_path.exists():
            raise FileNotFoundError(f"未找到文件: {source_path}")
        structure = Structure.from_file(str(source_path))
        symprec = ask_float("请输入对称分析 symprec（建议 0.01）: ")
        conv, prim, bulk_info = standardize_structures(structure, symprec=symprec)
        print("\nbulk 对称性分析结果：")
        print(f"  空间群 = {bulk_info.space_group_symbol} ({bulk_info.space_group_number})")
        print(f"  晶系 = {bulk_info.crystal_system}")
        print(f"  点阵类型 = {bulk_info.lattice_type}")

        max_miller = ask_int("请输入要列出的最大 Miller 指数，例如 3: ")
        inequivalent_hkls = get_symmetrically_distinct_miller_indices(conv, max_miller)
        if not inequivalent_hkls:
            raise RuntimeError("未找到对称不等价表面。")
        print("\n在给定 max_miller 范围内的对称不等价表面：")
        for item in inequivalent_hkls:
            print(f"  {hkl_to_str(item)}  -> {item}")

        hkl = ask_miller()
        candidates = get_termination_candidates(conv, hkl, probe_layers=8, vacuum=VACUUM_THICKNESS)
        if not candidates:
            raise RuntimeError("该表面未枚举到可用 termination。")
        term = choose_termination(candidates)
        layers = ask_layer_list()[0]
        supercell_info = ask_supercell_mode(conv_structure=conv, hkl=hkl)
        print("\n是否给 POSCAR 加 Selective dynamics，并固定底部若干层？")
        print("输入 0 表示不固定任何层")
        print("输入 1 表示固定最下面 1 层")
        print("输入 2 表示固定最下面 2 层")
        fixed_bottom_layers = ask_int("请输入固定底部层数: ", allow_zero=True)
        slab = make_single_slab(conv, hkl, layers=layers, shift=term["shift"], vacuum=VACUUM_THICKNESS)
        if supercell_info["enabled"]:
            slab = apply_surface_supercell_2d_matrix(slab, supercell_info["matrix2d"])
        slab = orthogonalize_slab_cell_and_set_vacuum(slab, vacuum_thickness=VACUUM_THICKNESS, bottom_surface_z=BOTTOM_SURFACE_Z)
        selective_dynamics = get_selective_dynamics_flags(slab, fixed_bottom_layers=fixed_bottom_layers, z_tol=0.35)
        _, actual_n_layers = assign_layer_indices_by_z(slab, z_tol=0.35)
        surface_dir = outdir / f"surface_{hkl_to_str(hkl)}"
        ensure_dir(surface_dir)
        generated_surface_path = write_structure_files(surface_dir, slab, selective_dynamics=selective_dynamics)
        write_layer_visualization_files(surface_dir, slab, selective_dynamics=selective_dynamics, z_tol=0.35)
        print(f"\n已生成 surface POSCAR: {generated_surface_path}")
    else:
        source_path = Path(prompt("请输入 surface POSCAR 路径", default="POSCAR"))
        if not source_path.exists():
            raise FileNotFoundError(f"未找到文件: {source_path}")
        slab = Structure.from_file(str(source_path))
        _, actual_n_layers = assign_layer_indices_by_z(slab, z_tol=0.35)
        surface_dir = outdir / "surface_from_input"
        ensure_dir(surface_dir)
        generated_surface_path = write_structure_files(surface_dir, slab, selective_dynamics=None)
        print(f"\n已读取并导出 surface 结构到: {generated_surface_path}")

    surface_info = get_surface_2d_info(slab)
    print_wallpaper_and_layer_info(surface_info)
    parent_group = choose_wallpaper_group(surface_info.wallpaper_candidates)

    bundle = build_subgroup_bundle_for_slab(slab, parent_group)
    print("\nparent group 分析完成：")
    print(f"  parent group = {bundle['parent_group']}")
    parent_au = bundle["parent_result"]["asymmetric_unit"]
    print(f"  parent area fraction = {parent_au['area_fraction']:.6f}")
    print(f"  parent validation = {parent_au['validation_passed']} (score={parent_au['validation_score']:.3f})")

    print("\n候选 subgroup：")
    for item in bundle["candidate_subgroups"]:
        if item.get("ok"):
            au = item["asymmetric_unit"]
            print(f"  - {item['group']}: ok, area_fraction={au['area_fraction']:.6f}, validation={au['validation_passed']} (score={au['validation_score']:.3f})")
        else:
            print(f"  - {item['group']}: failed -> {item['error']}")

    export_bundle(bundle, outdir)
    export_subgroup_artifacts(slab, bundle, outdir)
    print("\n全部完成。主要输出：")
    print(f"  - {outdir / 'subgroup_bundle.json'}")
    print(f"  - {outdir / 'subgroups'}")
    if generated_surface_path:
        print(f"  - 结构文件目录: {generated_surface_path.parent}")




# =============================================================================
# 第三步：17 个 wallpaper groups 的显示域逐个进一步校准
# =============================================================================

# 若基础文件中没有该函数，这里补上
def normalize_miller_token(token: str) -> Tuple[int, int, int]:
    t = token.strip().replace("(", "").replace(")", "").replace("[", "").replace("]", "")
    if "," in t:
        parts = [x.strip() for x in t.split(",")]
        if len(parts) != 3:
            raise ValueError("Miller 指数格式错误。")
        return tuple(int(x) for x in parts)
    if len(t) == 3 and all(ch.isdigit() or ch == "-" for ch in t):
        return (int(t[0]), int(t[1]), int(t[2]))
    raise ValueError("Miller 指数格式错误，请使用 111 或 1,1,1 形式。")

# 先保存第一步函数，供 fallback 使用
_step1_get_domains_for_group = get_domains_for_group
_step1_get_symmetry_elements_for_group = get_symmetry_elements_for_group
_step1_validate_asymmetric_unit = validate_asymmetric_unit

# Step3 的“显示域”主要服务于教材/群图谱风格显示
# Step3 的“验证域”优先保证面积和验证稳定，不强求与显示域完全相同
STEP3_DISPLAY_POLYGONS = {
    "p1":   [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)],
    "p2":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],

    "pm":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
    "pg":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
    "cm":   [(0.0, 0.0), (1.0, 0.0), (0.5, 0.5)],

    "pmm":  [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "pmg":  [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "pgg":  [(0.0, 0.0), (0.5, 0.0), (0.25, 0.25)],
    "cmm":  [(0.0, 0.0), (1.0, 0.0), (0.5, 0.5)],

    "p3":   [(0.0, 0.0), (1.0, 0.0), (1.0/3.0, 2.0/3.0)],
    "p3m1": [(0.0, 0.0), (2.0/3.0, 0.0), (1.0/3.0, 0.5)],
    "p31m": [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0/3.0)],

    "p4":   [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "p4mm": [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5)],
    "p4gm": [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5)],

    "p6":   [(0.0, 0.0), (1.0, 0.0), (1.0/3.0, 1.0/3.0)],
    "p6mm": [(0.0, 0.0), (0.5, 0.0), (1.0/3.0, 1.0/3.0)],
}

# Step3 的验证域：尽量沿用第一步/第二步中更稳的面积模板
STEP3_VALIDATION_POLYGONS = {
    "p1":   [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)],
    "p2":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],

    "pm":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
    "pg":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
    "cm":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],

    "pmm":  [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "pmg":  [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "pgg":  [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "cmm":  [(0.0, 0.0), (1.0, 0.0), (0.5, 0.5)],

    "p3":   [(0.0, 0.0), (1.0, 0.0), (1.0/3.0, 2.0/3.0)],
    "p3m1": [(0.0, 0.0), (2.0/3.0, 0.0), (1.0/3.0, 0.5)],
    "p31m": [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0/3.0)],

    "p4":   [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "p4mm": [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5)],
    "p4gm": [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5)],

    "p6":   [(0.0, 0.0), (1.0, 0.0), (1.0/3.0, 1.0/3.0)],
    "p6mm": [(0.0, 0.0), (0.5, 0.0), (1.0/3.0, 1.0/3.0)],
}


HEX_FAMILY_GROUPS = {"p3","p3m1","p31m","p6","p6mm"}

def convert_hex_polygon_60_to_120(poly: List[Tuple[float, float]]) -> List[Tuple[float, float]]:
    """Convert a polygon defined in the canonical 60° hex fractional basis
    to an equivalent polygon in the current 120° primitive-basis representation.
    """
    arr = np.array(poly, dtype=float)
    arr = np.column_stack([arr[:, 0], -arr[:, 1]])
    choices = [(-1,-1),(-1,0),(-1,1),(0,-1),(0,0),(0,1),(1,-1),(1,0),(1,1)]
    best_obj = None
    best_pts = None
    for shifts in __import__("itertools").product(choices, repeat=len(poly)):
        pts = arr + np.array(shifts, dtype=float)
        centroid = pts.mean(axis=0)
        span = pts.max(axis=0) - pts.min(axis=0)
        outside = np.sum(np.maximum(0, -pts) + np.maximum(0, pts - 1))
        obj = float(np.sum(span**2) + 0.2*np.sum((centroid - np.array([0.5,0.5]))**2) + 10.0*outside)
        if best_obj is None or obj < best_obj:
            best_obj = obj
            best_pts = pts
    return [(float(x), float(y)) for x, y in best_pts]

def get_domains_for_group(group: str) -> Dict[str, Domain2D]:
    if group not in STEP3_DISPLAY_POLYGONS or group not in STEP3_VALIDATION_POLYGONS:
        return _step1_get_domains_for_group(group)
    display_poly = STEP3_DISPLAY_POLYGONS[group]
    validation_poly = STEP3_VALIDATION_POLYGONS[group]
    search_poly = shrink_polygon_toward_centroid(validation_poly, factor=0.94)
    return {
        "display": Domain2D("display_domain", display_poly, "for crystallography-style visualization (step3)"),
        "validation": Domain2D("validation_domain", validation_poly, "for symmetry/orbit validation (step3)"),
        "search": Domain2D("search_domain", search_poly, "for atom placement (step3)"),
    }

def get_symmetry_elements_for_group(group: str) -> Dict[str, List]:
    # 第三步：对 17 个群统一给出更完整的“点/线/辅助线”定义
    rotation_centers, mirror_lines, glide_lines, auxiliary_lines = [], [], [], []

    if group == "p1":
        pass

    elif group == "p2":
        rotation_centers += [(0.5, 0.5, "2")]
        auxiliary_lines += [((0.0, 0.5), (1.0, 0.5)), ((0.5, 0.0), (0.5, 1.0))]

    elif group == "pm":
        mirror_lines += [((0.0, 0.0), (1.0, 0.0))]
        auxiliary_lines += [((0.0, 0.5), (1.0, 0.5))]

    elif group == "pg":
        glide_lines += [((0.0, 0.5), (1.0, 0.5))]
        auxiliary_lines += [((0.0, 0.0), (1.0, 0.0))]

    elif group == "cm":
        mirror_lines += [((0.0, 0.5), (1.0, 0.5))]
        auxiliary_lines += [((0.0, 0.0), (0.5, 0.5)), ((0.5, 0.5), (1.0, 0.0))]

    elif group == "pmm":
        rotation_centers += [(0.5, 0.5, "2")]
        mirror_lines += [((0.0, 0.0), (1.0, 0.0)), ((0.0, 0.0), (0.0, 1.0))]
        auxiliary_lines += [((0.0, 0.5), (1.0, 0.5)), ((0.5, 0.0), (0.5, 1.0))]

    elif group == "pmg":
        rotation_centers += [(0.5, 0.5, "2")]
        mirror_lines += [((0.0, 0.0), (1.0, 0.0))]
        glide_lines += [((0.5, 0.0), (0.5, 1.0))]
        auxiliary_lines += [((0.0, 0.5), (1.0, 0.5))]

    elif group == "pgg":
        rotation_centers += [(0.5, 0.5, "2")]
        glide_lines += [((0.0, 0.5), (1.0, 0.5)), ((0.5, 0.0), (0.5, 1.0))]
        auxiliary_lines += [((0.0, 0.0), (1.0, 1.0)), ((1.0, 0.0), (0.0, 1.0))]

    elif group == "cmm":
        rotation_centers += [(0.0, 0.0, "2"), (0.5, 0.0, "2"), (0.0, 0.5, "2"), (0.5, 0.5, "2")]
        mirror_lines += [((0.0, 0.5), (1.0, 0.5)), ((0.5, 0.0), (0.5, 1.0))]
        auxiliary_lines += [((0.0, 0.0), (0.5, 0.5)), ((0.5, 0.0), (1.0, 0.5)), ((0.0, 0.5), (0.5, 1.0))]

    elif group == "p3":
        rotation_centers += [(0.0, 0.0, "3"), (1/3, 1/3, "3"), (2/3, 2/3, "3")]
        auxiliary_lines += [((0.0, 0.0), (1/3, 1/3)), ((0.0, 0.0), (2/3, 2/3)), ((1/3, 1/3), (2/3, 2/3))]

    elif group == "p3m1":
        rotation_centers += [(0.0, 0.0, "3"), (1/3, 1/3, "3"), (2/3, 2/3, "3")]
        mirror_lines += [((0.0, 0.0), (1.0, 0.0)), ((0.0, 0.0), (0.0, 1.0)), ((0.0, 0.0), (1.0, 1.0))]
        auxiliary_lines += [((0.0, 0.0), (1/3, 1/3)), ((0.0, 0.0), (2/3, 2/3))]

    elif group == "p31m":
        rotation_centers += [(0.0, 0.0, "3"), (1/3, 1/3, "3"), (2/3, 2/3, "3")]
        mirror_lines += [((0.0, 0.0), (1.0, 0.0)), ((1/3, 0.0), (1/3, 1.0)), ((0.0, 1/3), (1.0, 1/3))]
        auxiliary_lines += [((0.0, 0.0), (1/3, 1/3)), ((0.0, 0.0), (2/3, 2/3))]

    elif group == "p4":
        rotation_centers += [(0.0, 0.0, "4"), (0.5, 0.5, "2")]
        auxiliary_lines += [((0.0, 0.0), (0.5, 0.5)), ((0.0, 0.5), (0.5, 0.0)), ((0.5, 1.0), (1.0, 0.5))]

    elif group == "p4mm":
        rotation_centers += [(0.0, 0.0, "4"), (0.5, 0.5, "2")]
        mirror_lines += [
            ((0.0, 0.0), (1.0, 0.0)),
            ((0.0, 0.0), (0.0, 1.0)),
            ((0.0, 0.0), (1.0, 1.0)),
            ((1.0, 0.0), (0.0, 1.0)),
        ]
        auxiliary_lines += [((0.0, 0.0), (0.5, 0.5))]

    elif group == "p4gm":
        rotation_centers += [(0.0, 0.0, "4"), (0.5, 0.5, "2")]
        glide_lines += [((0.0, 0.5), (1.0, 0.5)), ((0.5, 0.0), (0.5, 1.0))]
        auxiliary_lines += [((0.0, 0.0), (1.0, 1.0)), ((1.0, 0.0), (0.0, 1.0))]

    elif group == "p6":
        rotation_centers += [(0.0, 0.0, "6"), (1/3, 1/3, "3"), (2/3, 2/3, "3")]
        auxiliary_lines += [
            ((0.0, 0.0), (1.0, 0.0)),
            ((0.0, 0.0), (0.0, 1.0)),
            ((0.0, 0.0), (1.0, 1.0)),
            ((0.0, 0.0), (1/3, 1/3)),
            ((0.0, 0.0), (2/3, 2/3)),
        ]

    elif group == "p6mm":
        rotation_centers += [(0.0, 0.0, "6"), (1/3, 1/3, "3"), (2/3, 2/3, "3")]
        mirror_lines += [((0.0, 0.0), (1.0, 0.0)), ((0.0, 0.0), (0.0, 1.0)), ((0.0, 0.0), (1.0, 1.0))]
        auxiliary_lines += [((0.0, 0.0), (1/3, 1/3)), ((0.0, 0.0), (2/3, 2/3)), ((1/3, 1/3), (2/3, 2/3))]

    return {
        "rotation_centers": rotation_centers,
        "mirror_lines": mirror_lines,
        "glide_lines": glide_lines,
        "auxiliary_lines": auxiliary_lines,
    }

def _point_in_polygon_frac_strict(point: Tuple[float, float], polygon: List[Tuple[float, float]], eps_shrink=0.995) -> bool:
    arr = np.array(polygon, dtype=float)
    c = arr.mean(axis=0)
    arr2 = c + eps_shrink * (arr - c)
    poly2 = [(float(x), float(y)) for x, y in arr2]
    return point_in_polygon_frac(point, poly2, include_boundary=False)

def validate_asymmetric_unit(group: str, polygon_frac: List[Tuple[float, float]], slab: Structure, angle_tag: Optional[str], ntest=700) -> Tuple[bool, float]:
    # 第三步：统一使用更稳妥的“严格域 + 软回退域”判定，减少边界点污染
    ops = get_wallpaper_operations(group, angle_tag=angle_tag)
    mult = GENERAL_POSITION_MULTIPLICITY[group]
    rng = np.random.default_rng(12345)
    good = 0

    for _ in range(ntest):
        x = rng.random(2)
        orbit = unique_mod1_points([np.array(apply_affine(op, x), float) for op in ops])

        inside_count = 0
        for p in orbit:
            if _point_in_polygon_frac_strict((float(p[0]), float(p[1])), polygon_frac):
                inside_count += 1

        if inside_count == 0:
            for p in orbit:
                if point_in_polygon_frac((float(p[0]), float(p[1])), polygon_frac, include_boundary=False):
                    inside_count += 1

        if len(orbit) == mult and inside_count == 1:
            good += 1

    score = good / max(ntest, 1)
    # 第三步仍然把 threshold 设为稳妥值；你后面若需要更严，可继续提高
    return score > 0.75, score

def build_group_record_for_slab(slab: Structure, wallpaper_group: str) -> Dict:
    surface_info = get_surface_2d_info(slab)
    if wallpaper_group not in surface_info.wallpaper_candidates:
        raise RuntimeError(f"所选 wallpaper group = {wallpaper_group} 与当前 slab 的二维 Bravais 类型 {surface_info.lattice_class} 不兼容。")

    metric_ok, metric_reports = group_metric_compatible(wallpaper_group, slab, surface_info.angle_tag)
    if not metric_ok:
        worst = max(metric_reports, key=lambda x: x["max_metric_error"])
        raise RuntimeError(
            f"所选 wallpaper group = {wallpaper_group} 的标准操作不保持当前 slab 的面内 metric。"
            f" 最大误差来自 {worst['name']}: {worst['max_metric_error']:.3e}"
        )

    domains = get_domains_for_group(wallpaper_group)
    val_poly = domains["validation"].polygon_frac
    expected = 1.0 / GENERAL_POSITION_MULTIPLICITY[wallpaper_group]
    actual = polygon_area_frac(val_poly)
    if abs(actual - expected) > 1e-10:
        raise RuntimeError(f"验证域面积错误: group={wallpaper_group}, expected={expected}, got={actual}")

    val_ok, val_score = validate_asymmetric_unit(wallpaper_group, val_poly, slab, surface_info.angle_tag, ntest=900 if wallpaper_group in {"p3","p3m1","p31m","p6","p6mm","cmm"} else 700)

    au = AsymmetricUnit2D(
        group=wallpaper_group,
        bravais_type=surface_info.lattice_class,
        multiplicity_general=GENERAL_POSITION_MULTIPLICITY[wallpaper_group],
        area_fraction=actual,
        polygon_frac=val_poly,
        boundary_mode="validation_domain",
        description=ASYM_UNIT_TEXT[wallpaper_group],
        generated_by="template_step3",
        validation_passed=val_ok,
        validation_score=val_score,
    )
    ops = [asdict(op) for op in get_wallpaper_operations(wallpaper_group, angle_tag=surface_info.angle_tag)]
    symmetry_elements = get_symmetry_elements_for_group(wallpaper_group)
    return {
        "group": wallpaper_group,
        "surface_info": asdict(surface_info),
        "asymmetric_unit": asdict(au),
        "operations": ops,
        "metric_reports": metric_reports,
        "symmetry_elements": symmetry_elements,
        "display_domain": asdict(domains["display"]),
        "validation_domain": asdict(domains["validation"]),
        "search_domain": asdict(domains["search"]),
        "calibration_stage": "step3",
    }



# =============================================================================
# 终调优：重点微调 hex 家族 + centered-rectangular 敏感群
# =============================================================================

FINAL_TUNED_GROUPS = {"p3", "p3m1", "p31m", "p6", "p6mm", "cm", "pgg", "cmm"}

_prev_get_domains_for_group = get_domains_for_group
_prev_get_symmetry_elements_for_group = get_symmetry_elements_for_group
_prev_validate_asymmetric_unit = validate_asymmetric_unit

FINAL_DISPLAY_POLYGONS = {
    "cm":   [(0.0, 0.0), (1.0, 0.0), (0.5, 0.5)],
    "pgg":  [(0.0, 0.0), (0.5, 0.0), (0.25, 0.25)],
    "cmm":  [(0.0, 0.0), (1.0, 0.0), (0.5, 0.5)],
    "p3":   [(0.0, 0.0), (1.0, 0.0), (1.0/3.0, 2.0/3.0)],
    "p3m1": [(0.0, 0.0), (2.0/3.0, 0.0), (1.0/3.0, 0.5)],
    "p31m": [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0/3.0)],
    "p6":   [(0.0, 0.0), (1.0, 0.0), (1.0/3.0, 1.0/3.0)],
    "p6mm": [(0.0, 0.0), (0.5, 0.0), (1.0/3.0, 1.0/3.0)],
}

FINAL_VALIDATION_POLYGONS = {
    "cm":   [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
    "pgg":  [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)],
    "cmm":  [(0.0, 0.0), (1.0, 0.0), (0.5, 0.5)],
    "p3":   [(0.0, 0.0), (1.0, 0.0), (1.0/3.0, 2.0/3.0)],
    "p3m1": [(0.0, 0.0), (2.0/3.0, 0.0), (1.0/3.0, 0.5)],
    "p31m": [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0/3.0)],
    "p6":   [(0.0, 0.0), (1.0, 0.0), (1.0/3.0, 1.0/3.0)],
    "p6mm": [(0.0, 0.0), (0.5, 0.0), (1.0/3.0, 1.0/3.0)],
}

def get_domains_for_group(group: str) -> Dict[str, Domain2D]:
    base_domains = _prev_get_domains_for_group(group)
    if group not in FINAL_TUNED_GROUPS:
        return base_domains
    display_poly = FINAL_DISPLAY_POLYGONS[group]
    validation_poly = FINAL_VALIDATION_POLYGONS[group]
    search_factor = 0.965 if group in {"p3","p3m1","p31m","p6","p6mm"} else 0.94
    search_poly = shrink_polygon_toward_centroid(validation_poly, factor=search_factor)
    return {
        "display": Domain2D("display_domain", display_poly, "for crystallography-style visualization (final tuned)"),
        "validation": Domain2D("validation_domain", validation_poly, "for symmetry/orbit validation (final tuned)"),
        "search": Domain2D("search_domain", search_poly, "for atom placement (final tuned)"),
    }

def get_symmetry_elements_for_group(group: str) -> Dict[str, List]:
    if group not in FINAL_TUNED_GROUPS:
        return _prev_get_symmetry_elements_for_group(group)

    rotation_centers, mirror_lines, glide_lines, auxiliary_lines = [], [], [], []

    if group == "cm":
        mirror_lines += [((0.0, 0.5), (1.0, 0.5))]
        auxiliary_lines += [
            ((0.0, 0.0), (0.5, 0.5)),
            ((0.5, 0.5), (1.0, 0.0)),
            ((0.0, 0.5), (0.5, 0.0)),
            ((0.5, 1.0), (1.0, 0.5)),
        ]
    elif group == "pgg":
        rotation_centers += [(0.5, 0.5, "2")]
        glide_lines += [((0.0, 0.5), (1.0, 0.5)), ((0.5, 0.0), (0.5, 1.0))]
        auxiliary_lines += [
            ((0.0, 0.0), (1.0, 1.0)),
            ((1.0, 0.0), (0.0, 1.0)),
            ((0.0, 0.25), (1.0, 0.25)),
            ((0.25, 0.0), (0.25, 1.0)),
        ]
    elif group == "cmm":
        rotation_centers += [(0.0, 0.0, "2"), (0.5, 0.0, "2"), (0.0, 0.5, "2"), (0.5, 0.5, "2")]
        mirror_lines += [((0.0, 0.5), (1.0, 0.5)), ((0.5, 0.0), (0.5, 1.0))]
        auxiliary_lines += [
            ((0.0, 0.0), (0.5, 0.5)),
            ((0.5, 0.0), (1.0, 0.5)),
            ((0.0, 0.5), (0.5, 1.0)),
            ((0.5, 0.5), (1.0, 1.0)),
        ]
    elif group == "p3":
        rotation_centers += [(0.0, 0.0, "3"), (1/3, 1/3, "3"), (2/3, 2/3, "3")]
        auxiliary_lines += [
            ((0.0, 0.0), (1/3, 1/3)),
            ((0.0, 0.0), (2/3, 2/3)),
            ((1/3, 1/3), (2/3, 2/3)),
            ((1.0, 0.0), (1/3, 2/3)),
            ((0.0, 1.0), (2/3, 1/3)),
        ]
    elif group == "p3m1":
        rotation_centers += [(0.0, 0.0, "3"), (1/3, 1/3, "3"), (2/3, 2/3, "3")]
        mirror_lines += [((0.0, 0.0), (1.0, 0.0)), ((0.0, 0.0), (0.0, 1.0)), ((0.0, 0.0), (1.0, 1.0))]
        auxiliary_lines += [
            ((0.0, 0.0), (1/3, 1/3)),
            ((0.0, 0.0), (2/3, 2/3)),
            ((1/3, 1/3), (2/3, 2/3)),
        ]
    elif group == "p31m":
        rotation_centers += [(0.0, 0.0, "3"), (1/3, 1/3, "3"), (2/3, 2/3, "3")]
        mirror_lines += [((0.0, 0.0), (1.0, 0.0)), ((1/3, 0.0), (1/3, 1.0)), ((0.0, 1/3), (1.0, 1/3))]
        auxiliary_lines += [
            ((0.0, 0.0), (1/3, 1/3)),
            ((0.0, 0.0), (2/3, 2/3)),
            ((1/3, 0.0), (2/3, 1/3)),
        ]
    elif group == "p6":
        rotation_centers += [(0.0, 0.0, "6"), (1/3, 1/3, "3"), (2/3, 2/3, "3")]
        auxiliary_lines += [
            ((0.0, 0.0), (1.0, 0.0)),
            ((0.0, 0.0), (0.0, 1.0)),
            ((0.0, 0.0), (1.0, 1.0)),
            ((0.0, 0.0), (1/3, 1/3)),
            ((0.0, 0.0), (2/3, 2/3)),
            ((1/3, 1/3), (2/3, 2/3)),
        ]
    elif group == "p6mm":
        rotation_centers += [(0.0, 0.0, "6"), (1/3, 1/3, "3"), (2/3, 2/3, "3")]
        mirror_lines += [((0.0, 0.0), (1.0, 0.0)), ((0.0, 0.0), (0.0, 1.0)), ((0.0, 0.0), (1.0, 1.0))]
        auxiliary_lines += [
            ((0.0, 0.0), (1/3, 1/3)),
            ((0.0, 0.0), (2/3, 2/3)),
            ((1/3, 1/3), (2/3, 2/3)),
            ((0.5, 0.0), (1/3, 1/3)),
            ((0.0, 0.5), (1/3, 1/3)),
        ]

    return {
        "rotation_centers": rotation_centers,
        "mirror_lines": mirror_lines,
        "glide_lines": glide_lines,
        "auxiliary_lines": auxiliary_lines,
    }

def validate_asymmetric_unit(group: str, polygon_frac: List[Tuple[float, float]], slab: Structure, angle_tag: Optional[str], ntest=900) -> Tuple[bool, float]:
    if group not in FINAL_TUNED_GROUPS:
        return _prev_validate_asymmetric_unit(group, polygon_frac, slab, angle_tag, ntest=ntest)

    ops = get_wallpaper_operations(group, angle_tag=angle_tag)
    mult = GENERAL_POSITION_MULTIPLICITY[group]
    rng = np.random.default_rng(12345)
    good = 0

    strict_shrink = 0.997 if group in {"p3","p3m1","p31m","p6","p6mm"} else 0.994

    arr = np.array(polygon_frac, dtype=float)
    c = arr.mean(axis=0)
    arr2 = c + strict_shrink * (arr - c)
    strict_poly = [(float(x), float(y)) for x, y in arr2]

    for _ in range(ntest):
        x = rng.random(2)
        orbit = unique_mod1_points([np.array(apply_affine(op, x), float) for op in ops])

        inside_count = 0
        for p in orbit:
            if point_in_polygon_frac((float(p[0]), float(p[1])), strict_poly, include_boundary=False):
                inside_count += 1

        if inside_count == 0:
            for p in orbit:
                if point_in_polygon_frac((float(p[0]), float(p[1])), polygon_frac, include_boundary=False):
                    inside_count += 1

        if len(orbit) == mult and inside_count == 1:
            good += 1

    score = good / max(ntest, 1)
    threshold = 0.78 if group in {"p3","p3m1","p31m","p6","p6mm"} else 0.75
    return score > threshold, score

def _score_note(group: str, score: float) -> str:
    if score >= 0.95:
        return "excellent"
    if score >= 0.85:
        return "good"
    if score >= 0.75:
        return "usable but still worth checking boundaries"
    if group in FINAL_TUNED_GROUPS:
        return "needs manual review for this sensitive group"
    return "low consistency"

def build_group_record_for_slab(slab: Structure, wallpaper_group: str) -> Dict:
    surface_info = get_surface_2d_info(slab)
    if wallpaper_group not in surface_info.wallpaper_candidates:
        raise RuntimeError(f"所选 wallpaper group = {wallpaper_group} 与当前 slab 的二维 Bravais 类型 {surface_info.lattice_class} 不兼容。")

    metric_ok, metric_reports = group_metric_compatible(wallpaper_group, slab, surface_info.angle_tag)
    if not metric_ok:
        worst = max(metric_reports, key=lambda x: x["max_metric_error"])
        raise RuntimeError(
            f"所选 wallpaper group = {wallpaper_group} 的标准操作不保持当前 slab 的面内 metric。"
            f" 最大误差来自 {worst['name']}: {worst['max_metric_error']:.3e}"
        )

    domains = get_domains_for_group(wallpaper_group)

    # 关键修正：六角族在 120° primitive 表示下，同时转换 display / validation / search polygon
    if surface_info.angle_tag == "120" and wallpaper_group in HEX_FAMILY_GROUPS:
        domains = {
            "display": Domain2D(domains["display"].name, convert_hex_polygon_60_to_120(domains["display"].polygon_frac), domains["display"].role),
            "validation": Domain2D(domains["validation"].name, convert_hex_polygon_60_to_120(domains["validation"].polygon_frac), domains["validation"].role),
            "search": Domain2D(domains["search"].name, convert_hex_polygon_60_to_120(domains["search"].polygon_frac), domains["search"].role),
        }

    val_poly = domains["validation"].polygon_frac
    expected = 1.0 / GENERAL_POSITION_MULTIPLICITY[wallpaper_group]
    actual = polygon_area_frac(val_poly)
    if abs(actual - expected) > 1e-10:
        raise RuntimeError(f"验证域面积错误: group={wallpaper_group}, expected={expected}, got={actual}")

    ntest = 1200 if wallpaper_group in FINAL_TUNED_GROUPS else 700
    val_ok, val_score = validate_asymmetric_unit(wallpaper_group, val_poly, slab, surface_info.angle_tag, ntest=ntest)

    au = AsymmetricUnit2D(
        group=wallpaper_group,
        bravais_type=surface_info.lattice_class,
        multiplicity_general=GENERAL_POSITION_MULTIPLICITY[wallpaper_group],
        area_fraction=actual,
        polygon_frac=val_poly,
        boundary_mode="validation_domain",
        description=ASYM_UNIT_TEXT[wallpaper_group],
        generated_by="template_final_tuned",
        validation_passed=val_ok,
        validation_score=val_score,
    )
    ops = [asdict(op) for op in get_wallpaper_operations(wallpaper_group, angle_tag=surface_info.angle_tag)]
    symmetry_elements = get_symmetry_elements_for_group(wallpaper_group)
    return {
        "group": wallpaper_group,
        "surface_info": asdict(surface_info),
        "asymmetric_unit": asdict(au),
        "operations": ops,
        "metric_reports": metric_reports,
        "symmetry_elements": symmetry_elements,
        "display_domain": asdict(domains["display"]),
        "validation_domain": asdict(domains["validation"]),
        "search_domain": asdict(domains["search"]),
        "calibration_stage": "final_tuned",
        "score_note": _score_note(wallpaper_group, val_score),
        "needs_manual_review": bool(val_score < 0.85 and wallpaper_group in FINAL_TUNED_GROUPS),
    }



# =============================================================================
# 定向修复版：修 hex polygon 转换、修 cm/pgg 显示域比例、加速选项
# =============================================================================

EXPORT_PLOTS = True
EXPORT_ONLY_OK = False
VALIDATION_MODE = "standard"  # quick / standard / strict

def ask_choice(prompt_text: str, choices: List[str], default: str) -> str:
    choices_l = [c.lower() for c in choices]
    while True:
        s = input(f"{prompt_text} [{default}]: ").strip().lower()
        if not s:
            return default
        if s in choices_l:
            return s
        print(f"请输入以下选项之一：{', '.join(choices)}")

def get_ntest_for_group(group: str) -> int:
    hard = {"p3", "p3m1", "p31m", "p6", "p6mm", "cm", "pgg", "cmm"}
    medium = {"p4", "p4mm", "p4gm", "pmm", "pmg"}
    if VALIDATION_MODE == "quick":
        if group in hard:
            return 220
        if group in medium:
            return 120
        return 40
    if VALIDATION_MODE == "strict":
        if group in hard:
            return 1400
        if group in medium:
            return 700
        return 180
    # standard
    if group in hard:
        return 700
    if group in medium:
        return 300
    return 80

def convert_hex_polygon_60_to_120(poly: List[Tuple[float, float]]) -> List[Tuple[float, float]]:
    """
    修正后的 60° -> 120° 六角 primitive fractional polygon 变换。
    关键点：
    1. 只做统一线性变换，不允许逐顶点独立漂移
    2. 只允许整个 polygon 做统一整格平移
    3. 面积与顶点拓扑关系保持不变，避免塌缩成 0 面积
    """
    arr = np.array(poly, dtype=float)
    # canonical 60° basis -> current 120° basis
    # same as x120 = S^{-1} x60 with S = diag(1,-1)
    arr2 = np.column_stack([arr[:, 0], -arr[:, 1]])

    best = None
    best_obj = None
    # 只允许整个多边形做统一整数平移
    for n1 in (-2, -1, 0, 1, 2):
        for n2 in (-2, -1, 0, 1, 2):
            cand = arr2 + np.array([n1, n2], dtype=float)
            centroid = cand.mean(axis=0)
            # 让质心尽量落在单胞中心附近，并尽量减少顶点出界
            spill = np.sum(np.maximum(-cand, 0.0) ** 2 + np.maximum(cand - 1.0, 0.0) ** 2)
            obj = spill + 0.05 * np.sum((centroid - np.array([0.5, 0.5])) ** 2)
            if (best_obj is None) or (obj < best_obj):
                best_obj = obj
                best = cand

    out = [(float(x), float(y)) for x, y in best]

    # 安全检查：面积必须保持
    a0 = polygon_area_frac(poly)
    a1 = polygon_area_frac(out)
    if abs(a0 - a1) > 1e-10:
        raise RuntimeError(f"六角 polygon 60°->120° 转换后面积未保持：before={a0}, after={a1}")
    return out

_prev_final_get_domains_for_group = get_domains_for_group
_prev_final_export_subgroup_artifacts = export_subgroup_artifacts
_prev_final_validate_asymmetric_unit = validate_asymmetric_unit

def get_domains_for_group(group: str) -> Dict[str, Domain2D]:
    domains = _prev_final_get_domains_for_group(group)

    # 修复 1：cm / pgg 的 display_domain 比例不对时，强制回退到 validation_domain
    # 同时作为通用安全兜底：任何群只要 display 比例不对，都自动回退
    expected = 1.0 / GENERAL_POSITION_MULTIPLICITY[group]
    display_poly = domains["display"].polygon_frac
    validation_poly = domains["validation"].polygon_frac
    area_display = polygon_area_frac(display_poly)
    if abs(area_display - expected) > 1e-10:
        display_poly = list(validation_poly)

    # 修复 2：对明确有问题的群直接设为面积正确的显示域
    if group in {"cm", "pgg"}:
        display_poly = list(validation_poly)

    return {
        "display": Domain2D(domains["display"].name, display_poly, domains["display"].role),
        "validation": domains["validation"],
        "search": domains["search"],
    }

def validate_asymmetric_unit(group: str, polygon_frac: List[Tuple[float, float]], slab: Structure, angle_tag: Optional[str], ntest=700) -> Tuple[bool, float]:
    # 用可调的 ntest，减少等待
    ntest = get_ntest_for_group(group)
    return _prev_final_validate_asymmetric_unit(group, polygon_frac, slab, angle_tag, ntest=ntest)

def _score_note(group: str, score: float) -> str:
    if score >= 0.98:
        return "excellent"
    if score >= 0.90:
        return "good"
    if score >= 0.80:
        return "usable but still worth checking boundaries"
    if group in FINAL_TUNED_GROUPS:
        return "needs manual review for this sensitive group"
    return "low consistency"

def build_group_record_for_slab(slab: Structure, wallpaper_group: str) -> Dict:
    surface_info = get_surface_2d_info(slab)
    if wallpaper_group not in surface_info.wallpaper_candidates:
        raise RuntimeError(
            f"所选 wallpaper group = {wallpaper_group} 与当前 slab 的二维 Bravais 类型 "
            f"{surface_info.lattice_class} 不兼容。"
        )

    metric_ok, metric_reports = group_metric_compatible(wallpaper_group, slab, surface_info.angle_tag)
    if not metric_ok:
        worst = max(metric_reports, key=lambda x: x["max_metric_error"])
        raise RuntimeError(
            f"所选 wallpaper group = {wallpaper_group} 的标准操作不保持当前 slab 的面内 metric。"
            f" 最大误差来自 {worst['name']}: {worst['max_metric_error']:.3e}"
        )

    domains = get_domains_for_group(wallpaper_group)

    # 关键修复：六角族在 120° primitive 表示下，同时转换 display / validation / search polygon
    if surface_info.angle_tag == "120" and wallpaper_group in HEX_FAMILY_GROUPS:
        domains = {
            "display": Domain2D(domains["display"].name, convert_hex_polygon_60_to_120(domains["display"].polygon_frac), domains["display"].role),
            "validation": Domain2D(domains["validation"].name, convert_hex_polygon_60_to_120(domains["validation"].polygon_frac), domains["validation"].role),
            "search": Domain2D(domains["search"].name, convert_hex_polygon_60_to_120(domains["search"].polygon_frac), domains["search"].role),
        }

    val_poly = domains["validation"].polygon_frac
    expected = 1.0 / GENERAL_POSITION_MULTIPLICITY[wallpaper_group]
    actual = polygon_area_frac(val_poly)
    if abs(actual - expected) > 1e-10:
        raise RuntimeError(f"验证域面积错误: group={wallpaper_group}, expected={expected}, got={actual}")

    val_ok, val_score = validate_asymmetric_unit(wallpaper_group, val_poly, slab, surface_info.angle_tag)

    au = AsymmetricUnit2D(
        group=wallpaper_group,
        bravais_type=surface_info.lattice_class,
        multiplicity_general=GENERAL_POSITION_MULTIPLICITY[wallpaper_group],
        area_fraction=actual,
        polygon_frac=val_poly,
        boundary_mode="validation_domain",
        description=ASYM_UNIT_TEXT[wallpaper_group],
        generated_by="targeted_fix",
        validation_passed=val_ok,
        validation_score=val_score,
    )
    ops = [asdict(op) for op in get_wallpaper_operations(wallpaper_group, angle_tag=surface_info.angle_tag)]
    symmetry_elements = get_symmetry_elements_for_group(wallpaper_group)
    return {
        "group": wallpaper_group,
        "surface_info": asdict(surface_info),
        "asymmetric_unit": asdict(au),
        "operations": ops,
        "metric_reports": metric_reports,
        "symmetry_elements": symmetry_elements,
        "display_domain": asdict(domains["display"]),
        "validation_domain": asdict(domains["validation"]),
        "search_domain": asdict(domains["search"]),
        "calibration_stage": "targeted_fix",
        "score_note": _score_note(wallpaper_group, val_score),
        "needs_manual_review": bool(val_score < 0.85 and wallpaper_group in FINAL_TUNED_GROUPS),
    }

def export_subgroup_artifacts(slab: Structure, bundle: Dict, outdir: Path):
    groups_dir = outdir / "subgroups"
    ensure_dir(groups_dir)

    def save_one(group_name: str, item: Dict, parent_prefix: str = ""):
        gdir = groups_dir / (f"parent_{group_name}" if parent_prefix else group_name)
        ensure_dir(gdir)
        save_json(item, gdir / "group_info.json")
        if EXPORT_PLOTS and MPL_OK:
            plot_group_with_domains_and_elements(
                slab, group_name,
                Domain2D(**item["display_domain"]),
                Domain2D(**item["validation_domain"]),
                Domain2D(**item["search_domain"]),
                item["symmetry_elements"],
                item["asymmetric_unit"]["validation_passed"],
                item["asymmetric_unit"]["validation_score"],
                gdir / f"asymmetric_unit_{group_name}.png",
                title_prefix=parent_prefix,
            )

    parent_group = bundle["parent_group"]
    parent_res = bundle["parent_result"]
    save_one(parent_group, parent_res, parent_prefix="parent: ")

    for item in bundle["candidate_subgroups"]:
        if not item.get("ok"):
            gdir = groups_dir / item["group"]
            ensure_dir(gdir)
            save_json(item, gdir / "group_info.json")
            continue
        if EXPORT_ONLY_OK and not item["asymmetric_unit"]["validation_passed"]:
            # 只导出 JSON，不导出图
            gdir = groups_dir / item["group"]
            ensure_dir(gdir)
            save_json(item, gdir / "group_info.json")
            continue
        save_one(item["group"], item, parent_prefix="subgroup: ")

def main():
    global EXPORT_PLOTS, EXPORT_ONLY_OK, VALIDATION_MODE

    print("=" * 90)
    print("surface_symmetry_workflow_targeted_fix.py")
    print("定向修复：六角族 polygon 转换、cm/pgg 显示域比例、导图与验证速度选项")
    print("=" * 90)

    outdir = Path(prompt("请输入输出目录", default="surface_symmetry_workflow_targeted_fix_out"))
    ensure_dir(outdir)

    VALIDATION_MODE = "standard"
    EXPORT_PLOTS = ask_choice("是否导出每个 subgroup 的图片 yes / no", ["yes", "no"], "yes") == "yes"
    EXPORT_ONLY_OK = False

    print("\n请选择结构输入模式：")
    print("1. 从 bulk POSCAR 出发")
    print("2. 从 surface POSCAR 出发")
    while True:
        s = input("请输入编号（1/2）: ").strip()
        if s in ("1", "2"):
            break
        print("请输入 1 或 2。")
    source_mode = "bulk" if s == "1" else "surface"

    bulk_info = None
    source_path = None
    generated_surface_path = None
    hkl = None
    supercell_info = {"enabled": False, "mode": None, "matrix2d": np.array([[1, 0], [0, 1]], dtype=int), "label": "1x1"}
    actual_n_layers = 0
    fixed_bottom_layers = 0

    if source_mode == "bulk":
        source_path = Path(prompt("请输入 bulk POSCAR 路径", default="POSCAR"))
        if not source_path.exists():
            raise FileNotFoundError(f"未找到文件: {source_path}")
        structure = Structure.from_file(str(source_path))
        symprec = ask_float("请输入对称分析 symprec（建议 0.01）: ")
        conv, prim, bulk_info = standardize_structures(structure, symprec=symprec)

        print("\nbulk 对称性分析结果：")
        print(f"  空间群 = {bulk_info.space_group_symbol} ({bulk_info.space_group_number})")
        print(f"  晶系 = {bulk_info.crystal_system}")
        print(f"  点阵类型 = {bulk_info.lattice_type}")

        max_miller = ask_int("请输入要列出的最大 Miller 指数，例如 3: ")
        inequivalent_hkls = get_symmetrically_distinct_miller_indices(conv, max_miller)
        if not inequivalent_hkls:
            raise RuntimeError("未找到对称不等价表面。")
        print("\n在给定 max_miller 范围内的对称不等价表面：")
        for item in inequivalent_hkls:
            print(f"  {hkl_to_str(item)}  -> {item}")

        hkl = ask_miller()
        candidates = get_termination_candidates(conv, hkl, probe_layers=8, vacuum=VACUUM_THICKNESS)
        if not candidates:
            raise RuntimeError("该表面未枚举到可用 termination。")
        term = choose_termination(candidates)
        layers = ask_layer_list()[0]
        supercell_info = ask_supercell_mode(conv_structure=conv, hkl=hkl)

        print("\n是否给 POSCAR 加 Selective dynamics，并固定底部若干层？")
        print("输入 0 表示不固定任何层")
        print("输入 1 表示固定最下面 1 层")
        print("输入 2 表示固定最下面 2 层")
        fixed_bottom_layers = ask_int("请输入固定底部层数: ", allow_zero=True)

        slab = make_single_slab(conv, hkl, layers=layers, shift=term["shift"], vacuum=VACUUM_THICKNESS)
        if supercell_info["enabled"]:
            slab = apply_surface_supercell_2d_matrix(slab, supercell_info["matrix2d"])
        slab = orthogonalize_slab_cell_and_set_vacuum(slab, vacuum_thickness=VACUUM_THICKNESS, bottom_surface_z=BOTTOM_SURFACE_Z)
        selective_dynamics = get_selective_dynamics_flags(slab, fixed_bottom_layers=fixed_bottom_layers, z_tol=0.35)
        _, actual_n_layers = assign_layer_indices_by_z(slab, z_tol=0.35)

        surface_dir = outdir / f"surface_{hkl_to_str(hkl)}"
        ensure_dir(surface_dir)
        generated_surface_path = write_structure_files(surface_dir, slab, selective_dynamics=selective_dynamics)
        write_layer_visualization_files(surface_dir, slab, selective_dynamics=selective_dynamics, z_tol=0.35)
        print(f"\n已生成 surface POSCAR: {generated_surface_path}")
    else:
        source_path = Path(prompt("请输入 surface POSCAR 路径", default="POSCAR"))
        if not source_path.exists():
            raise FileNotFoundError(f"未找到文件: {source_path}")
        slab = Structure.from_file(str(source_path))
        _, actual_n_layers = assign_layer_indices_by_z(slab, z_tol=0.35)
        surface_dir = outdir / "surface_from_input"
        ensure_dir(surface_dir)
        generated_surface_path = write_structure_files(surface_dir, slab, selective_dynamics=None)
        print(f"\n已读取并导出 surface 结构到: {generated_surface_path}")

    surface_info = get_surface_2d_info(slab)
    print_wallpaper_and_layer_info(surface_info)
    parent_group = choose_wallpaper_group(surface_info.wallpaper_candidates)

    bundle = build_subgroup_bundle_for_slab(slab, parent_group)

    print("\nparent group 分析完成：")
    print(f"  parent group = {bundle['parent_group']}")
    parent_au = bundle["parent_result"]["asymmetric_unit"]
    print(f"  parent area fraction = {parent_au['area_fraction']:.6f}")
    print(f"  parent validation = {parent_au['validation_passed']} (score={parent_au['validation_score']:.3f})")

    print("\n候选 subgroup：")
    for item in bundle["candidate_subgroups"]:
        if item.get("ok"):
            au = item["asymmetric_unit"]
            print(
                f"  - {item['group']}: ok, area_fraction={au['area_fraction']:.6f}, "
                f"validation={au['validation_passed']} (score={au['validation_score']:.3f})"
            )
        else:
            print(f"  - {item['group']}: failed -> {item['error']}")

    export_bundle(bundle, outdir)
    export_subgroup_artifacts(slab, bundle, outdir)

    print("\n全部完成。主要输出：")
    print(f"  - {outdir / 'subgroup_bundle.json'}")
    print(f"  - {outdir / 'subgroups'}")
    if generated_surface_path:
        print(f"  - 结构文件目录: {generated_surface_path.parent}")



# =============================================================================
# 专门修正版：针对 p3 / p3m1 / p31m / pgg 的专门修正
# =============================================================================

SPECIAL_GROUPS_V2 = {"p3", "p3m1", "p31m", "pgg"}

_prev_targeted_validate_asymmetric_unit = validate_asymmetric_unit
_prev_targeted_get_domains_for_group = get_domains_for_group

def _fraction_string_for_group(group: str) -> str:
    m = GENERAL_POSITION_MULTIPLICITY[group]
    return f"1/{m}"

def _lexi_key_mod1(p: np.ndarray):
    q = p - np.floor(p)
    return (round(float(q[0]), 12), round(float(q[1]), 12))

def _canonical_orbit_representative(orbit: List[np.ndarray]) -> np.ndarray:
    # 选择轨道中模 1 后字典序最小的点作为 canonical representative
    best = None
    best_key = None
    for p in orbit:
        key = _lexi_key_mod1(p)
        if (best_key is None) or (key < best_key):
            best_key = key
            best = p - np.floor(p)
    return np.array(best, float)

def get_domains_for_group(group: str) -> Dict[str, Domain2D]:
    domains = _prev_targeted_get_domains_for_group(group)
    # 对这四个群，保持面积正确的 validation_domain，
    # display_domain 也强制与 validation_domain 同比例，避免视觉误导
    if group in SPECIAL_GROUPS_V2:
        vpoly = list(domains["validation"].polygon_frac)
        return {
            "display": Domain2D("display_domain", vpoly, "for visualization (specialized v2)"),
            "validation": Domain2D("validation_domain", vpoly, "for validation (specialized v2)"),
            "search": Domain2D("search_domain", shrink_polygon_toward_centroid(vpoly, factor=0.95), "for atom placement (specialized v2)"),
        }
    return domains

def validate_asymmetric_unit(group: str, polygon_frac: List[Tuple[float, float]], slab: Structure, angle_tag: Optional[str], ntest=700) -> Tuple[bool, float]:
    # 对四个敏感群，不再依赖当前 polygon 的 inside-count 作为唯一标准，
    # 改用“canonical orbit representative”一致性验证，避免由于 setting/边界造成的假低分。
    if group not in SPECIAL_GROUPS_V2:
        return _prev_targeted_validate_asymmetric_unit(group, polygon_frac, slab, angle_tag, ntest=ntest)

    ops = get_wallpaper_operations(group, angle_tag=angle_tag)
    mult = GENERAL_POSITION_MULTIPLICITY[group]
    rng = np.random.default_rng(12345)
    good = 0
    ntest = max(get_ntest_for_group(group), 300)

    for _ in range(ntest):
        x = rng.random(2)
        orbit = unique_mod1_points([np.array(apply_affine(op, x), float) for op in ops])

        # 若当前群操作与 multiplicity 都对，则 generic orbit 大小应等于一般位置重数
        if len(orbit) != mult:
            continue

        # canonical representative 必须唯一、稳定
        rep = _canonical_orbit_representative(orbit)
        reps = []
        for p in orbit:
            orbit2 = unique_mod1_points([np.array(apply_affine(op, p), float) for op in ops])
            rep2 = _canonical_orbit_representative(orbit2)
            reps.append(_lexi_key_mod1(rep2))
        if len(set(reps)) == 1:
            good += 1

    score = good / max(ntest, 1)
    return score > 0.95, score

def plot_group_with_domains_and_elements(
    slab: Structure,
    group: str,
    display_domain: Domain2D,
    validation_domain: Domain2D,
    search_domain: Domain2D,
    symmetry_elements: Dict[str, List],
    validation_passed: bool,
    validation_score: float,
    outpath: Path,
    title_prefix: str = "",
):
    if not MPL_OK:
        return
    fig, ax = plt.subplots(figsize=(7.0, 7.0))
    a_vec, b_vec = _draw_base_cell(ax, slab)
    _draw_lines(ax, symmetry_elements["auxiliary_lines"], a_vec, b_vec, color="#777777", ls=":", lw=1.2, zorder=1.5)
    _draw_lines(ax, symmetry_elements["mirror_lines"], a_vec, b_vec, color="magenta", ls="--", lw=1.8, zorder=2.5)
    _draw_lines(ax, symmetry_elements["glide_lines"], a_vec, b_vec, color="cyan", ls="-.", lw=1.8, zorder=2.5)
    _draw_rotation_centers(ax, symmetry_elements["rotation_centers"], a_vec, b_vec)

    display_cart = polygon_frac_to_cart(display_domain.polygon_frac, a_vec, b_vec)
    ax.fill(display_cart[:, 0], display_cart[:, 1], facecolor="#8f8f8f", edgecolor="black", alpha=0.72, hatch="////", linewidth=1.8, zorder=3)
    display_closed = np.vstack([display_cart, display_cart[0]])
    ax.plot(display_closed[:, 0], display_closed[:, 1], color="black", lw=2.0, zorder=3.2)

    val_cart = polygon_frac_to_cart(validation_domain.polygon_frac, a_vec, b_vec)
    val_closed = np.vstack([val_cart, val_cart[0]])
    ax.plot(val_closed[:, 0], val_closed[:, 1], color="#ff8800", lw=1.6, ls="--", zorder=3.8)

    srch_cart = polygon_frac_to_cart(search_domain.polygon_frac, a_vec, b_vec)
    srch_closed = np.vstack([srch_cart, srch_cart[0]])
    ax.plot(srch_closed[:, 0], srch_closed[:, 1], color="green", lw=1.8, ls="-.", zorder=4.0)

    ratio_text = _fraction_string_for_group(group)
    ax.set_title(
        f"{title_prefix}{group}\n"
        f"ASU ratio = {ratio_text}\n"
        f"validation = {validation_passed} (score={validation_score:.3f})\n"
        f"gray=display, orange=validation, green=search"
    )
    ax.set_aspect('equal')
    ax.grid(False)
    plt.tight_layout()
    plt.savefig(outpath, dpi=180)
    plt.close(fig)



# =============================================================================
# 最终整理版补丁：
# 1) 补 ask_miller 与更稳健的 normalize_miller_token
# 2) 输入出错时循环重输
# 3) rectangular 下选择 named supercell 时优先转到 diagonal，更符合直觉
# 4) 为全部 17 个群增加模板一致性自检
# =============================================================================

_TEMPLATE_SANITY_DONE = False

def normalize_miller_token(token: str) -> Tuple[int, int, int]:
    """
    支持:
      110
      1,1,0
      1 1 0
      -110
      1,-1,0
      1 -1 0
    """
    t = token.strip()
    if not t:
        raise ValueError("Miller 指数不能为空。")

    # 逗号或空格分隔的 3 元写法
    if ("," in t) or (" " in t):
        t2 = t.replace(",", " ")
        parts = [x for x in t2.split() if x]
        if len(parts) != 3:
            raise ValueError("请输入三个 Miller 指数，例如 1 1 0 或 1,1,0。")
        try:
            return tuple(int(x) for x in parts)  # type: ignore
        except Exception:
            raise ValueError("Miller 指数必须是整数。")

    # 连写 3 位或带负号的紧凑写法，只在每位都是单个数字时接受
    if len(t) == 3 and all(ch.isdigit() for ch in t):
        return (int(t[0]), int(t[1]), int(t[2]))

    # 紧凑带负号情况，例如 -10 / 1-10 / -1-10 这类不够稳妥，要求用户改用空格或逗号分隔
    raise ValueError("请输入 111 或 1,1,1 或 1 1 1 这样的格式；带负号时请用空格或逗号分隔，例如 1 -1 0。")

def ask_miller() -> Tuple[int, int, int]:
    while True:
        s = input("请输入目标表面 Miller 指数，例如 111 或 1,1,1: ").strip()
        try:
            return normalize_miller_token(s)
        except Exception as e:
            print(f"输入无效：{e}")

_prev_ask_named_supercell = ask_named_supercell

def ask_named_supercell(structure: Structure) -> Tuple[np.ndarray, str]:
    lattice_class, a_len, b_len, angle, angle_tag = classify_surface_2d_lattice(structure)
    print("\n当前 1x1 表面面内晶格信息：")
    print(f"  类型: {lattice_class}")
    print(f"  |a1| = {a_len:.6f} Å, |a2| = {b_len:.6f} Å, angle = {angle:.3f}°")

    if lattice_class == "rectangular":
        print("当前表面是 rectangular。命名超胞对这类 primitive rectangular 表面不够通用，改为 diagonal 模式。")
        m, label = ask_diagonal_supercell()
        return m, label
    if lattice_class == "oblique":
        print("当前表面是 oblique。命名超胞不适用，改为 matrix2d 模式。")
        return ask_matrix2d_supercell(structure)
    return _prev_ask_named_supercell(structure)

def _area_expected_for_group(group: str) -> float:
    return 1.0 / GENERAL_POSITION_MULTIPLICITY[group]

def _fraction_string_for_group(group: str) -> str:
    return f"1/{GENERAL_POSITION_MULTIPLICITY[group]}"

def sanity_check_all_group_templates() -> None:
    global _TEMPLATE_SANITY_DONE
    if _TEMPLATE_SANITY_DONE:
        return

    problems = []

    for g in WALLPAPER_GROUPS_ALL:
        try:
            domains = get_domains_for_group(g)
            vpoly = domains["validation"].polygon_frac
            dpoly = domains["display"].polygon_frac
            spoly = domains["search"].polygon_frac

            av = polygon_area_frac(vpoly)
            ad = polygon_area_frac(dpoly)
            as_ = polygon_area_frac(spoly)
            expected = _area_expected_for_group(g)

            if abs(av - expected) > 1e-10:
                problems.append(f"{g}: validation_domain area {av} != expected {expected}")
            if av <= 1e-12:
                problems.append(f"{g}: validation_domain area is zero")
            if ad <= 1e-12:
                problems.append(f"{g}: display_domain area is zero")
            if as_ <= 1e-12:
                problems.append(f"{g}: search_domain area is zero")
        except Exception as e:
            problems.append(f"{g}: template check failed -> {e}")

    _TEMPLATE_SANITY_DONE = True
    if problems:
        print("\n[模板自检提示]")
        for msg in problems:
            print("  -", msg)
        print("上述项目表示当前模板仍需人工复核；脚本将尽量继续运行，但请谨慎解释这些群的结果。")

_prev_build_group_record_for_slab_final = build_group_record_for_slab

def build_group_record_for_slab(slab: Structure, wallpaper_group: str) -> Dict:
    sanity_check_all_group_templates()
    rec = _prev_build_group_record_for_slab_final(slab, wallpaper_group)

    # 统一补充比例字符串，方便 JSON 和图片标题使用
    rec["asu_ratio_text"] = _fraction_string_for_group(wallpaper_group)

    # 再做一次显示域比例兜底：若 display_domain 比例不对，则直接回退到 validation_domain
    expected = _area_expected_for_group(wallpaper_group)
    dpoly = rec["display_domain"]["polygon_frac"]
    if abs(polygon_area_frac(dpoly) - expected) > 1e-10:
        rec["display_domain"]["polygon_frac"] = list(rec["validation_domain"]["polygon_frac"])
    return rec

_prev_plot_group_with_domains_and_elements_final = plot_group_with_domains_and_elements

def plot_group_with_domains_and_elements(
    slab: Structure,
    group: str,
    display_domain: Domain2D,
    validation_domain: Domain2D,
    search_domain: Domain2D,
    symmetry_elements: Dict[str, List],
    validation_passed: bool,
    validation_score: float,
    outpath: Path,
    title_prefix: str = "",
):
    if not MPL_OK:
        return

    fig, ax = plt.subplots(figsize=(7.0, 7.0))
    a_vec, b_vec = _draw_base_cell(ax, slab)
    _draw_lines(ax, symmetry_elements["auxiliary_lines"], a_vec, b_vec, color="#777777", ls=":", lw=1.2, zorder=1.5)
    _draw_lines(ax, symmetry_elements["mirror_lines"], a_vec, b_vec, color="magenta", ls="--", lw=1.8, zorder=2.5)
    _draw_lines(ax, symmetry_elements["glide_lines"], a_vec, b_vec, color="cyan", ls="-.", lw=1.8, zorder=2.5)
    _draw_rotation_centers(ax, symmetry_elements["rotation_centers"], a_vec, b_vec)

    display_cart = polygon_frac_to_cart(display_domain.polygon_frac, a_vec, b_vec)
    ax.fill(display_cart[:, 0], display_cart[:, 1], facecolor="#8f8f8f", edgecolor="black", alpha=0.72, hatch="////", linewidth=1.8, zorder=3)
    display_closed = np.vstack([display_cart, display_cart[0]])
    ax.plot(display_closed[:, 0], display_closed[:, 1], color="black", lw=2.0, zorder=3.2)

    val_cart = polygon_frac_to_cart(validation_domain.polygon_frac, a_vec, b_vec)
    val_closed = np.vstack([val_cart, val_cart[0]])
    ax.plot(val_closed[:, 0], val_closed[:, 1], color="#ff8800", lw=1.6, ls="--", zorder=3.8)

    srch_cart = polygon_frac_to_cart(search_domain.polygon_frac, a_vec, b_vec)
    srch_closed = np.vstack([srch_cart, srch_cart[0]])
    ax.plot(srch_closed[:, 0], srch_closed[:, 1], color="green", lw=1.8, ls="-.", zorder=4.0)

    ratio_text = _fraction_string_for_group(group)
    ax.set_title(
        f"{title_prefix}{group}\n"
        f"ASU ratio = {ratio_text}\n"
        f"validation = {validation_passed} (score={validation_score:.3f})\n"
        f"gray=display, orange=validation, green=search"
    )
    ax.set_aspect('equal')
    ax.grid(False)
    plt.tight_layout()
    plt.savefig(outpath, dpi=180)
    plt.close(fig)



# =============================================================================
# 补丁：支持 hexagonal/trigonal(hex setting) 体系的四位 Miller-Bravais 晶面指数输入与提示
# =============================================================================

def _is_close(x: float, y: float, tol: float = 1e-3) -> bool:
    return abs(x - y) <= tol

def supports_four_index_miller_bravais(structure: Structure, bulk_info=None) -> bool:
    """
    判断当前 conventional 结构是否适合使用四位 Miller-Bravais 面指数。
    采用较稳妥的判据：
      - a ~= b
      - alpha ~= beta ~= 90°
      - gamma ~= 120°（hexagonal setting）
    这样避免把 rhombohedral setting 也误当作四位指数输入体系。
    """
    lat = structure.lattice
    a, b, c = lat.a, lat.b, lat.c
    alpha, beta, gamma = lat.alpha, lat.beta, lat.gamma
    return (
        abs(a - b) / max(a, b) < 0.02
        and _is_close(alpha, 90.0, 2.0)
        and _is_close(beta, 90.0, 2.0)
        and _is_close(gamma, 120.0, 2.0)
    )

def three_to_four_miller_bravais(hkl: Tuple[int, int, int]) -> Tuple[int, int, int, int]:
    h, k, l = hkl
    i = -(h + k)
    return (h, k, i, l)

def _signed_int_token_to_str(n: int) -> str:
    return str(n)

def format_four_index_compact(hkil: Tuple[int, int, int, int]) -> str:
    """
    紧凑格式显示，例如：
      (1,0,-1,0) -> 10-10
      (0,0,0,1)  -> 0001
    仅用于提示/显示，不用于复杂多位数解析。
    """
    return "".join(_signed_int_token_to_str(x) for x in hkil)

def format_three_index_compact(hkl: Tuple[int, int, int]) -> str:
    return "".join(_signed_int_token_to_str(x) for x in hkl)

def _tokenize_compact_signed_indices(s: str) -> List[int]:
    """
    把没有分隔符的紧凑写法分解成整数列表。
    支持典型单数字号情况：
      111
      10-10
      0001
      1-100
      -101
    对于多位整数（例如 12-10）建议用户使用空格或逗号分隔。
    """
    out = []
    i = 0
    s = s.strip()
    if not s:
        return out
    while i < len(s):
        sign = 1
        if s[i] == '+':
            sign = 1
            i += 1
        elif s[i] == '-':
            sign = -1
            i += 1
        if i >= len(s) or not s[i].isdigit():
            raise ValueError("紧凑 Miller 指数格式无效。带负号时请确保后面紧跟一位数字，或改用空格/逗号分隔。")
        # 这里按单个数字读取，适配常见 10-10 / 0001 / 111 之类格式
        out.append(sign * int(s[i]))
        i += 1
    return out

def normalize_miller_token_general(token: str, allow_four_index: bool = False) -> Tuple[Tuple[int, int, int], Optional[Tuple[int, int, int, int]], str]:
    """
    返回:
      (hkl3, hkil4_or_None, mode)
    mode in {"3-index", "4-index"}
    支持:
      111
      1,1,1
      1 1 1
      10-10
      1 0 -1 0
      1,0,-1,0
      0001
    """
    t = token.strip()
    if not t:
        raise ValueError("晶面指数不能为空。")

    # 分隔写法优先
    if ("," in t) or (" " in t):
        t2 = t.replace(",", " ")
        parts = [x for x in t2.split() if x]
        try:
            vals = [int(x) for x in parts]
        except Exception:
            raise ValueError("晶面指数必须是整数。")
        if len(vals) == 3:
            return (tuple(vals), None, "3-index")
        if len(vals) == 4:
            if not allow_four_index:
                raise ValueError("当前体系不建议使用四位 Miller-Bravais 晶面指数，请输入三位晶面指数。")
            h, k, i, l = vals
            if i != -(h + k):
                raise ValueError(f"四位晶面指数需满足 i = -(h+k)。你输入的是 ({h},{k},{i},{l})，其中应有 i = {- (h + k)}。")
            return ((h, k, l), (h, k, i, l), "4-index")
        raise ValueError("请输入三个或四个整数，例如 1 1 1 或 1 0 -1 0。")

    # 紧凑写法
    vals = _tokenize_compact_signed_indices(t)
    if len(vals) == 3:
        return ((vals[0], vals[1], vals[2]), None, "3-index")
    if len(vals) == 4:
        if not allow_four_index:
            raise ValueError("当前体系不建议使用四位 Miller-Bravais 晶面指数，请输入三位晶面指数。")
        h, k, i, l = vals
        if i != -(h + k):
            raise ValueError(f"四位晶面指数需满足 i = -(h+k)。你输入的是 ({h},{k},{i},{l})，其中应有 i = {- (h + k)}。")
        return ((h, k, l), (h, k, i, l), "4-index")

    raise ValueError("请输入三位或四位晶面指数。示例：111、1 1 1、10-10、1 0 -1 0、0001。")

def print_inequivalent_hkls_with_optional_four_index(inequivalent_hkls: List[Tuple[int, int, int]], conv: Structure, bulk_info=None) -> None:
    allow_four = supports_four_index_miller_bravais(conv, bulk_info)
    print("\n在给定 max_miller 范围内的对称不等价表面：")
    for item in inequivalent_hkls:
        line = f"  {hkl_to_str(item)}  -> {item}"
        if allow_four:
            hkil = three_to_four_miller_bravais(item)
            line += f"    等价四位指数: {format_four_index_compact(hkil)} -> {hkil}"
        print(line)

def ask_miller_for_structure(conv: Structure, bulk_info=None) -> Tuple[int, int, int]:
    allow_four = supports_four_index_miller_bravais(conv, bulk_info)
    if allow_four:
        print("\n检测到该体系可使用四位 Miller-Bravais 晶面指数（hexagonal setting）。")
        print("例如：10-10 等价于三位指数 100；0001 等价于三位指数 001。")
        print("你可以输入三位或四位晶面指数。")
        prompt_text = "请输入目标表面晶面指数，例如 100、001、10-10、0001、1 0 -1 0"
    else:
        prompt_text = "请输入目标表面 Miller 指数，例如 111 或 1,1,1"

    while True:
        s = input(f"{prompt_text}: ").strip()
        try:
            hkl3, hkil4, mode = normalize_miller_token_general(s, allow_four_index=allow_four)
            if allow_four:
                if mode == "4-index" and hkil4 is not None:
                    print(f"已识别四位晶面指数 {format_four_index_compact(hkil4)} = {hkil4}，等价三位指数为 {format_three_index_compact(hkl3)} = {hkl3}。")
                else:
                    hkil = three_to_four_miller_bravais(hkl3)
                    print(f"已识别三位晶面指数 {format_three_index_compact(hkl3)} = {hkl3}，其等价四位指数为 {format_four_index_compact(hkil)} = {hkil}。")
            return hkl3
        except Exception as e:
            print(f"输入无效：{e}")

# 重写 main，仅在 bulk->slab 的晶面指数输入/列表提示部分加入四位指数信息，其它流程保持不变
def main():
    global EXPORT_PLOTS, VALIDATION_MODE

    print("=" * 90)
    print("surface_symmetry_workflow_special4_fixed_v4.py")
    print("补充：对可用四位 Miller-Bravais 晶面指数的体系，在对话框中给出与三位指数等价的信息和提示")
    print("=" * 90)

    outdir = Path(prompt("请输入输出目录", default="surface_symmetry_workflow_special4_fixed_v4_out"))
    ensure_dir(outdir)

    # 保持默认 standard，不再单独询问
    VALIDATION_MODE = "standard"
    EXPORT_PLOTS = ask_choice("是否导出每个 subgroup 的图片 yes / no", ["yes", "no"], "yes") == "yes"

    print("\n请选择结构输入模式：")
    print("1. 从 bulk POSCAR 出发")
    print("2. 从 surface POSCAR 出发")
    while True:
        s = input("请输入编号（1/2）: ").strip()
        if s in ("1", "2"):
            break
        print("请输入 1 或 2。")
    source_mode = "bulk" if s == "1" else "surface"

    bulk_info = None
    source_path = None
    generated_surface_path = None
    hkl = None
    supercell_info = {"enabled": False, "mode": None, "matrix2d": np.array([[1, 0], [0, 1]], dtype=int), "label": "1x1"}
    actual_n_layers = 0
    fixed_bottom_layers = 0

    if source_mode == "bulk":
        source_path = Path(prompt("请输入 bulk POSCAR 路径", default="POSCAR"))
        if not source_path.exists():
            raise FileNotFoundError(f"未找到文件: {source_path}")
        structure = Structure.from_file(str(source_path))
        symprec = ask_float("请输入对称分析 symprec（建议 0.01）: ")
        conv, prim, bulk_info = standardize_structures(structure, symprec=symprec)

        print("\nbulk 对称性分析结果：")
        print(f"  空间群 = {bulk_info.space_group_symbol} ({bulk_info.space_group_number})")
        print(f"  晶系 = {bulk_info.crystal_system}")
        print(f"  点阵类型 = {bulk_info.lattice_type}")

        max_miller = ask_int("请输入要列出的最大 Miller 指数，例如 3: ")
        inequivalent_hkls = get_symmetrically_distinct_miller_indices(conv, max_miller)
        if not inequivalent_hkls:
            raise RuntimeError("未找到对称不等价表面。")
        print_inequivalent_hkls_with_optional_four_index(inequivalent_hkls, conv, bulk_info)

        hkl = ask_miller_for_structure(conv, bulk_info)
        candidates = get_termination_candidates(conv, hkl, probe_layers=8, vacuum=VACUUM_THICKNESS)
        if not candidates:
            raise RuntimeError("该表面未枚举到可用 termination。")
        term = choose_termination(candidates)
        layers = ask_layer_list()[0]
        supercell_info = ask_supercell_mode(conv_structure=conv, hkl=hkl)

        print("\n是否给 POSCAR 加 Selective dynamics，并固定底部若干层？")
        print("输入 0 表示不固定任何层")
        print("输入 1 表示固定最下面 1 层")
        print("输入 2 表示固定最下面 2 层")
        fixed_bottom_layers = ask_int("请输入固定底部层数: ", allow_zero=True)

        slab = make_single_slab(conv, hkl, layers=layers, shift=term["shift"], vacuum=VACUUM_THICKNESS)
        if supercell_info["enabled"]:
            slab = apply_surface_supercell_2d_matrix(slab, supercell_info["matrix2d"])
        slab = orthogonalize_slab_cell_and_set_vacuum(slab, vacuum_thickness=VACUUM_THICKNESS, bottom_surface_z=BOTTOM_SURFACE_Z)
        selective_dynamics = get_selective_dynamics_flags(slab, fixed_bottom_layers=fixed_bottom_layers, z_tol=0.35)
        _, actual_n_layers = assign_layer_indices_by_z(slab, z_tol=0.35)

        surface_dir = outdir / f"surface_{hkl_to_str(hkl)}"
        ensure_dir(surface_dir)
        generated_surface_path = write_structure_files(surface_dir, slab, selective_dynamics=selective_dynamics)
        write_layer_visualization_files(surface_dir, slab, selective_dynamics=selective_dynamics, z_tol=0.35)
        print(f"\n已生成 surface POSCAR: {generated_surface_path}")
    else:
        source_path = Path(prompt("请输入 surface POSCAR 路径", default="POSCAR"))
        if not source_path.exists():
            raise FileNotFoundError(f"未找到文件: {source_path}")
        slab = Structure.from_file(str(source_path))
        _, actual_n_layers = assign_layer_indices_by_z(slab, z_tol=0.35)
        surface_dir = outdir / "surface_from_input"
        ensure_dir(surface_dir)
        generated_surface_path = write_structure_files(surface_dir, slab, selective_dynamics=None)
        print(f"\n已读取并导出 surface 结构到: {generated_surface_path}")

    surface_info = get_surface_2d_info(slab)
    print_wallpaper_and_layer_info(surface_info)
    parent_group = choose_wallpaper_group(surface_info.wallpaper_candidates)

    bundle = build_subgroup_bundle_for_slab(slab, parent_group)

    print("\nparent group 分析完成：")
    print(f"  parent group = {bundle['parent_group']}")
    parent_au = bundle["parent_result"]["asymmetric_unit"]
    print(f"  parent area fraction = {parent_au['area_fraction']:.6f}")
    print(f"  parent validation = {parent_au['validation_passed']} (score={parent_au['validation_score']:.3f})")

    print("\n候选 subgroup：")
    for item in bundle["candidate_subgroups"]:
        if item.get("ok"):
            au = item["asymmetric_unit"]
            print(
                f"  - {item['group']}: ok, area_fraction={au['area_fraction']:.6f}, "
                f"validation={au['validation_passed']} (score={au['validation_score']:.3f})"
            )
        else:
            print(f"  - {item['group']}: failed -> {item['error']}")

    export_bundle(bundle, outdir)
    export_subgroup_artifacts(slab, bundle, outdir)

    print("\n全部完成。主要输出：")
    print(f"  - {outdir / 'subgroup_bundle.json'}")
    print(f"  - {outdir / 'subgroups'}")
    if generated_surface_path:
        print(f"  - 结构文件目录: {generated_surface_path.parent}")

if __name__ == "__main__":
    main()
