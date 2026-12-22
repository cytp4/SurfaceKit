#!/usr/bin/env python3
# -*- coding: utf-8 -*-
from __future__ import annotations

import csv
import json
import math
import glob
import itertools
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple
import importlib.util
import sys

import numpy as np
from pymatgen.core import Structure, Element
from pymatgen.io.vasp import Poscar

# ----------------------------------------------------------------------------
# Load the user's current symmetry workflow as the base module.
# ----------------------------------------------------------------------------
_THIS_DIR = Path(__file__).resolve().parent
_BASE_PATH = _THIS_DIR / "surface_symmetry_workflow_special4_fixed_v4.py"
if not _BASE_PATH.exists():
    raise FileNotFoundError(f"未找到基础脚本: {_BASE_PATH}")

_spec = importlib.util.spec_from_file_location("surface_symmetry_base_v4", str(_BASE_PATH))
if _spec is None or _spec.loader is None:
    raise ImportError(f"无法加载基础脚本: {_BASE_PATH}")
B = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = B
_spec.loader.exec_module(B)


# ----------------------------------------------------------------------------
# Data classes.
# ----------------------------------------------------------------------------

@dataclass
class AdsorptionGenConfigV2:
    enabled: bool
    mode: str                              # fixed_spacing / wyckoff
    mode_variant: str                      # fixed_spacing / fixed_spacing_poscar_reference / wyckoff_special_only / wyckoff_special_plus_lines
    wallpaper_group: str
    domain_kind: str                       # search_domain / validation_domain
    adsorbate_elements: List[str]          # 1~5 elements
    site_spacing: float                    # Å; for wyckoff_special_plus_lines this stores line spacing, for special_only may be 0.0
    adsorption_height: float               # Å above topmost surface atom
    allow_special_positions: bool
    wyckoff_submode: Optional[str]         # None / wyckoff_special_only / wyckoff_special_plus_lines
    wyckoff_line_spacing: Optional[float]  # Å along special lines if wyckoff_special_plus_lines
    enumeration_mode: str                  # single_test / full / fixed_total_occupied / occupied_range
    exact_total_occupied: Optional[int]
    occupied_range: Optional[Tuple[int, int]]
    max_output_structures: int
    dedup_mode: str                        # none / fast
    pbc_check_shell: int                   # usually 1
    threshold_rule: str                    # manual / manual_guided_by_reference / covalent_auto / poscar_reference / hybrid_reference
    manual_min_ads_ads_dist: float         # Å, baseline if manual
    manual_min_ads_slab_dist: float        # Å, baseline if manual
    distance_scale_ads_ads: float          # covalent fallback / covalent_auto
    distance_scale_ads_slab: float         # covalent fallback / covalent_auto
    reference_inputs: List[str]            # raw user inputs
    reference_recursive: bool
    reference_pair_stats: Dict[str, Dict[str, float]]
    reference_scale_ads_ads: float         # q05 * scale
    reference_scale_ads_slab: float        # q05 * scale
    export_seed_plot: bool = True

@dataclass
class CandidateSite2D:
    seed_id: int
    frac_xy: Tuple[float, float]
    cart_xy: Tuple[float, float]
    domain_kind: str


@dataclass
class SiteOrbit2D:
    orbit_id: int
    representative_frac_xy: Tuple[float, float]
    representative_cart_xy: Tuple[float, float]
    multiplicity: int
    is_special_position: bool
    frac_points: List[Tuple[float, float]]
    cart_points: List[Tuple[float, float]]
    source_seed_ids: List[int]


@dataclass
class OrbitFeasibility:
    orbit_id: int
    species_allowed: Dict[str, bool]
    self_min_dist: float
    min_slab_dist_by_species: Dict[str, float]


@dataclass
class PatternAssignment:
    pattern_id: int
    orbit_species: Dict[int, str]          # orbit_id -> species, omission means vacancy
    n_occupied_orbits: int
    n_adsorbates_total: int
    adsorbate_frac_coords: List[Tuple[str, float, float, float]]
    adsorbate_cart_coords: List[Tuple[str, float, float, float]]
    dedup_key: str


# ----------------------------------------------------------------------------
# Simple prompt helpers with explicit option display.
# ----------------------------------------------------------------------------
def ask_menu(title: str, options: List[Tuple[str, str]], default_key: str) -> str:
    mapping = {k: desc for k, desc in options}
    if default_key not in mapping:
        raise ValueError(f"默认选项 {default_key} 不在菜单中。")
    print(f"\n{title}")
    for k, desc in options:
        print(f"  {k}. {desc}")
    while True:
        s = input(f"请输入编号 [{default_key}]: ").strip()
        if not s:
            return default_key
        if s in mapping:
            return s
        print("输入无效，请重新输入上面的编号。")


def ask_float_default(prompt_text: str, default: float, positive: bool = True) -> float:
    while True:
        s = input(f"{prompt_text} [{default}]: ").strip()
        if not s:
            return default
        try:
            v = float(s)
            if positive and v <= 0:
                print("请输入正数。")
                continue
            return v
        except Exception:
            print("输入无效，请重新输入。")


def ask_int_default(prompt_text: str, default: int, positive: bool = True, allow_zero: bool = False) -> int:
    while True:
        s = input(f"{prompt_text} [{default}]: ").strip()
        if not s:
            return default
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


def parse_adsorbate_elements(text: str) -> List[str]:
    toks = [x.strip() for x in text.replace(",", " ").split() if x.strip()]
    if not toks:
        raise ValueError("至少需要输入 1 个元素。")
    if len(toks) > 5:
        raise ValueError("最多只支持 5 种吸附元素。")
    out = []
    for t in toks:
        try:
            el = Element(t)
        except Exception:
            raise ValueError(f"无法识别元素符号: {t}")
        out.append(el.symbol)
    return out


def covalent_radius_of_symbol(sym: str) -> float:
    try:
        r = Element(sym).covalent_radius
        if r is None:
            return 1.0
        return float(r)
    except Exception:
        return 1.0


def pair_key_str(s1: str, s2: str) -> str:
    a, b = sorted((str(s1), str(s2)))
    return f"{a}-{b}"


def pair_key_tuple_from_str(key: str) -> Tuple[str, str]:
    a, b = key.split("-", 1)
    return a, b


def infer_relevant_pair_keys(adsorbates: List[str], slab: Structure) -> List[str]:
    keys = set()
    slab_species = sorted({site.specie.symbol for site in slab.sites})
    for i, s1 in enumerate(adsorbates):
        for s2 in adsorbates[i:]:
            keys.add(pair_key_str(s1, s2))
    for sa in adsorbates:
        for ss in slab_species:
            keys.add(pair_key_str(sa, ss))
    return sorted(keys)


def _looks_like_structure_file(path: Path) -> bool:
    name = path.name.upper()
    suffix = path.suffix.lower()
    if name.startswith("POSCAR") or name.startswith("CONTCAR"):
        return True
    if suffix in {".vasp", ".poscar", ".cif", ".xsf"}:
        return True
    return False


def expand_reference_structure_paths(raw_text: str, recursive: bool = False) -> List[Path]:
    tokens = [x.strip() for x in raw_text.split() if x.strip()]
    out: List[Path] = []
    seen = set()
    for tok in tokens:
        matched_any = False
        if any(ch in tok for ch in "*?[]"):
            for item in glob.glob(tok):
                p = Path(item).resolve()
                if p.is_file() and _looks_like_structure_file(p) and str(p) not in seen:
                    out.append(p)
                    seen.add(str(p))
                    matched_any = True
                elif p.is_dir():
                    it = p.rglob('*') if recursive else p.glob('*')
                    for q in it:
                        q = q.resolve()
                        if q.is_file() and _looks_like_structure_file(q) and str(q) not in seen:
                            out.append(q)
                            seen.add(str(q))
                            matched_any = True
            continue
        p = Path(tok).expanduser().resolve()
        if p.is_file() and _looks_like_structure_file(p) and str(p) not in seen:
            out.append(p)
            seen.add(str(p))
            matched_any = True
        elif p.is_dir():
            it = p.rglob('*') if recursive else p.glob('*')
            for q in it:
                q = q.resolve()
                if q.is_file() and _looks_like_structure_file(q) and str(q) not in seen:
                    out.append(q)
                    seen.add(str(q))
                    matched_any = True
        if not matched_any:
            # leave silently; caller will validate aggregated result
            pass
    return sorted(out, key=lambda x: str(x))


def load_reference_structures(paths: List[Path]) -> List[Tuple[Path, Structure]]:
    out: List[Tuple[Path, Structure]] = []
    for p in paths:
        try:
            st = Structure.from_file(str(p))
            out.append((p, st))
        except Exception:
            continue
    return out


def analyze_reference_pair_stats(structures: List[Tuple[Path, Structure]], relevant_pair_keys: List[str]) -> Dict[str, Dict[str, float]]:
    pair_samples: Dict[str, List[float]] = {k: [] for k in relevant_pair_keys}
    cutoff_map: Dict[str, float] = {}
    for key in relevant_pair_keys:
        a, b = pair_key_tuple_from_str(key)
        cutoff_map[key] = 1.35 * (covalent_radius_of_symbol(a) + covalent_radius_of_symbol(b)) + 0.80

    for _path, st in structures:
        species = [site.specie.symbol for site in st.sites]
        n = len(species)
        if n <= 1:
            continue
        dmat = np.array(st.distance_matrix, dtype=float)
        np.fill_diagonal(dmat, np.inf)
        index_by_species: Dict[str, List[int]] = {}
        for i, sp in enumerate(species):
            index_by_species.setdefault(sp, []).append(i)
        targets_by_source: Dict[str, List[str]] = {}
        for key in relevant_pair_keys:
            a, b = pair_key_tuple_from_str(key)
            targets_by_source.setdefault(a, []).append(b)
            if a != b:
                targets_by_source.setdefault(b, []).append(a)
        for i, sp_i in enumerate(species):
            targets = targets_by_source.get(sp_i, [])
            if not targets:
                continue
            row = dmat[i]
            for sp_j in targets:
                idxs = index_by_species.get(sp_j, [])
                if not idxs:
                    continue
                md = float(np.min(row[idxs]))
                key = pair_key_str(sp_i, sp_j)
                if math.isfinite(md) and md <= cutoff_map[key]:
                    pair_samples[key].append(md)

    stats: Dict[str, Dict[str, float]] = {}
    for key, vals in pair_samples.items():
        if not vals:
            stats[key] = {"n": 0}
            continue
        arr = np.sort(np.array(vals, dtype=float))
        stats[key] = {
            "n": int(arr.size),
            "min": float(np.min(arr)),
            "q05": float(np.quantile(arr, 0.05)),
            "mean": float(np.mean(arr)),
            "median": float(np.median(arr)),
            "q95": float(np.quantile(arr, 0.95)),
            "max": float(np.max(arr)),
            "search_cutoff": float(cutoff_map[key]),
        }
    return stats


def print_reference_pair_stats(stats: Dict[str, Dict[str, float]], relevant_pair_keys: List[str]):
    print("\n参考 POSCAR 最近邻距离统计（按元素对汇总）：")
    for key in relevant_pair_keys:
        st = stats.get(key, {"n": 0})
        if st.get("n", 0) <= 0:
            print(f"  - {key}: 未获得可靠统计")
            continue
        print(
            f"  - {key}: min={st['min']:.3f} Å, q05={st['q05']:.3f} Å, mean={st.get('mean', float('nan')):.3f} Å, "
            f"median={st['median']:.3f} Å, q95={st['q95']:.3f} Å, max={st['max']:.3f} Å, n={st['n']}"
        )


def get_reference_threshold_from_stats(
    pair_key: str,
    reference_pair_stats: Dict[str, Dict[str, float]],
    scale: float,
) -> Optional[float]:
    st = reference_pair_stats.get(pair_key, {})
    if st.get("n", 0) <= 0:
        return None
    q05 = st.get("q05", None)
    if q05 is None:
        return None
    return float(scale) * float(q05)


def _ads_ads_pair_keys(adsorbates: List[str]) -> List[str]:
    keys = []
    for i, s1 in enumerate(adsorbates):
        for s2 in adsorbates[i:]:
            keys.append(pair_key_str(s1, s2))
    return keys


def _ads_slab_pair_keys(adsorbates: List[str], slab: Structure) -> List[str]:
    slab_species = sorted({site.specie.symbol for site in slab.sites})
    keys = []
    for sa in adsorbates:
        for ss in slab_species:
            keys.append(pair_key_str(sa, ss))
    return keys


def summarize_reference_guided_thresholds(
    adsorbates: List[str],
    slab: Structure,
    reference_pair_stats: Dict[str, Dict[str, float]],
    ads_ads_scale: float,
    ads_slab_scale: float,
) -> Dict[str, object]:
    ads_ads_vals: Dict[str, float] = {}
    ads_slab_vals: Dict[str, float] = {}
    for key in _ads_ads_pair_keys(adsorbates):
        val = get_reference_threshold_from_stats(key, reference_pair_stats, ads_ads_scale)
        if val is not None:
            ads_ads_vals[key] = float(val)
    for key in _ads_slab_pair_keys(adsorbates, slab):
        val = get_reference_threshold_from_stats(key, reference_pair_stats, ads_slab_scale)
        if val is not None:
            ads_slab_vals[key] = float(val)
    suggested_ads_ads = max(ads_ads_vals.values()) if ads_ads_vals else None
    suggested_ads_slab = max(ads_slab_vals.values()) if ads_slab_vals else None
    return {
        "ads_ads_pair_suggestions": ads_ads_vals,
        "ads_slab_pair_suggestions": ads_slab_vals,
        "suggested_ads_ads": suggested_ads_ads,
        "suggested_ads_slab": suggested_ads_slab,
    }


def print_reference_guided_threshold_summary(summary: Dict[str, object], margin_ratio: float = 0.10):
    print("\n基于参考 POSCAR 的统一手动阈值建议：")
    ads_ads_vals = summary.get("ads_ads_pair_suggestions", {}) or {}
    ads_slab_vals = summary.get("ads_slab_pair_suggestions", {}) or {}
    if ads_ads_vals:
        print("  ads-ads 各元素对建议最小距离（Å，按 q05 × scale 生成）：")
        for key in sorted(ads_ads_vals):
            print(f"    - {key}: {ads_ads_vals[key]:.3f}")
    else:
        print("  ads-ads：未能从参考 POSCAR 获得可靠建议")
    if ads_slab_vals:
        print("  ads-slab 各元素对建议最小距离（Å，按 q05 × scale 生成）：")
        for key in sorted(ads_slab_vals):
            print(f"    - {key}: {ads_slab_vals[key]:.3f}")
    else:
        print("  ads-slab：未能从参考 POSCAR 获得可靠建议")

    s1 = summary.get("suggested_ads_ads", None)
    s2 = summary.get("suggested_ads_slab", None)
    if s1 is not None:
        lo, hi = (1.0 - margin_ratio) * float(s1), (1.0 + margin_ratio) * float(s1)
        print(f"  建议统一 ads-ads 最小距离 = {float(s1):.3f} Å（建议手动调节范围约 {lo:.3f} ~ {hi:.3f} Å）")
    if s2 is not None:
        lo, hi = (1.0 - margin_ratio) * float(s2), (1.0 + margin_ratio) * float(s2)
        print(f"  建议统一 ads-slab 最小距离 = {float(s2):.3f} Å（建议手动调节范围约 {lo:.3f} ~ {hi:.3f} Å）")


def suggest_site_spacing_from_reference_stats(
    adsorbates: List[str],
    reference_pair_stats: Dict[str, Dict[str, float]],
    fallback: float = 2.0,
) -> float:
    """Suggest a denser candidate grid from the smallest ads-ads q05 value."""
    q05_vals: List[float] = []
    for key in _ads_ads_pair_keys(adsorbates):
        st = reference_pair_stats.get(key, {})
        if st.get("n", 0) > 0 and st.get("q05") is not None:
            q05_vals.append(float(st["q05"]))
    if not q05_vals:
        return float(fallback)
    suggested = 0.72 * min(q05_vals)
    suggested = max(0.8, min(2.5, suggested))
    return float(suggested)


def suggest_adsorption_height_from_reference_stats(
    adsorbates: List[str],
    slab: Structure,
    reference_pair_stats: Dict[str, Dict[str, float]],
    fallback: float = 2.0,
) -> float:
    """A soft initial-height suggestion; kept conservative because height is not a direct bond length."""
    q05_vals: List[float] = []
    for key in _ads_slab_pair_keys(adsorbates, slab):
        st = reference_pair_stats.get(key, {})
        if st.get("n", 0) > 0 and st.get("q05") is not None:
            q05_vals.append(float(st["q05"]))
    if not q05_vals:
        return float(fallback)
    suggested = 0.85 * min(q05_vals)
    suggested = max(1.2, min(3.0, suggested))
    return float(suggested)


def print_reference_geometry_suggestions(site_spacing: float, adsorption_height: float):
    print("\n基于参考 POSCAR 的几何参数建议：")
    print(f"  建议候选位点固定间距 site_spacing = {site_spacing:.3f} Å")
    print("    说明：更小的 spacing 会生成更多候选位点与结构，但计算量也会明显增加。")
    print(f"  建议吸附原子距表面最高原子的初始高度 adsorption_height = {adsorption_height:.3f} Å")
    print("    说明：这个高度只作为初始放置参数，最终是否合理仍由后续 PBC 距离筛选决定。")


# ----------------------------------------------------------------------------
# Small geometry helpers.
# ----------------------------------------------------------------------------
def _mod1_xy(frac_xy: Sequence[float]) -> np.ndarray:
    arr = np.array(frac_xy, dtype=float)
    arr -= np.floor(arr)
    return arr


def _get_ab_xy_matrix(slab: Structure) -> np.ndarray:
    a = np.array(slab.lattice.matrix[0][:2], dtype=float)
    b = np.array(slab.lattice.matrix[1][:2], dtype=float)
    return np.column_stack([a, b])


def _frac_xy_to_cart_xy(frac_xy: Sequence[float], slab: Structure) -> np.ndarray:
    A = _get_ab_xy_matrix(slab)
    return A @ np.array(frac_xy, dtype=float)


def _cart_xy_to_frac_xy(cart_xy: Sequence[float], slab: Structure) -> np.ndarray:
    A = _get_ab_xy_matrix(slab)
    return np.linalg.solve(A, np.array(cart_xy, dtype=float))


def _frac_to_cart3(frac: Sequence[float], slab: Structure) -> np.ndarray:
    return slab.lattice.get_cartesian_coords(np.array(frac, dtype=float))


def _top_surface_z(slab: Structure) -> float:
    return max(float(site.coords[2]) for site in slab.sites)


def _fractional_adsorption_z(slab: Structure, adsorption_height: float) -> Tuple[float, float]:
    z_cart = _top_surface_z(slab) + adsorption_height
    frac = slab.lattice.get_fractional_coords([0.0, 0.0, z_cart])
    return float(z_cart), float(frac[2])


def _neighbor_shifts(shell: int = 1) -> List[Tuple[int, int]]:
    out = []
    for i in range(-shell, shell + 1):
        for j in range(-shell, shell + 1):
            out.append((i, j))
    return out


def _pbc_2d_min_distance_between_orbits(
    orb_a: SiteOrbit2D,
    orb_b: SiteOrbit2D,
    slab: Structure,
    shell: int = 1,
    same_orbit: bool = False,
) -> float:
    A = _get_ab_xy_matrix(slab)
    shifts = _neighbor_shifts(shell)
    pts_a = [np.array(p, dtype=float) for p in orb_a.frac_points]
    pts_b = [np.array(p, dtype=float) for p in orb_b.frac_points]
    dmin = float("inf")
    for pa in pts_a:
        for pb in pts_b:
            for sx, sy in shifts:
                if same_orbit and orb_a.orbit_id == orb_b.orbit_id:
                    if np.allclose(pa, pb, atol=1e-10) and sx == 0 and sy == 0:
                        continue
                d = pa - (pb + np.array([sx, sy], dtype=float))
                dc = A @ d
                val = float(np.linalg.norm(dc))
                if val < dmin:
                    dmin = val
    return dmin


def _unique_frac_xy_mod1(frac_points: List[np.ndarray], slab: Structure, tol: float = 1e-5) -> List[np.ndarray]:
    unique = []
    A = _get_ab_xy_matrix(slab)
    for p in frac_points:
        q = _mod1_xy(p)
        is_new = True
        for r in unique:
            d = q - r
            d -= np.round(d)
            if float(np.linalg.norm(A @ d)) < tol:
                is_new = False
                break
        if is_new:
            unique.append(q)
    return unique


def _canonical_orbit_key(frac_points: List[np.ndarray], ndigits: int = 6) -> Tuple[Tuple[float, float], ...]:
    tuples = []
    for p in frac_points:
        q = _mod1_xy(p)
        tuples.append((round(float(q[0]), ndigits), round(float(q[1]), ndigits)))
    return tuple(sorted(set(tuples)))


# ----------------------------------------------------------------------------
# Step 0: adsorption generation config.
# ----------------------------------------------------------------------------

def ask_adsorption_generation_config_v2(slab: Structure, bundle: Dict) -> AdsorptionGenConfigV2:
    yn = ask_menu(
        "是否生成表面吸附结构？",
        [("1", "yes，进入吸附结构生成"), ("2", "no，不生成吸附结构")],
        "1",
    )
    enabled = yn == "1"
    if not enabled:
        return AdsorptionGenConfigV2(
            enabled=False,
            mode="fixed_spacing",
            mode_variant="fixed_spacing",
            wallpaper_group=bundle["parent_group"],
            domain_kind="search_domain",
            adsorbate_elements=["H"],
            site_spacing=2.0,
            adsorption_height=2.0,
            allow_special_positions=False,
            wyckoff_submode=None,
            wyckoff_line_spacing=None,
            enumeration_mode="single_test",
            exact_total_occupied=1,
            occupied_range=None,
            max_output_structures=100,
            dedup_mode="fast",
            pbc_check_shell=1,
            threshold_rule="manual",
            manual_min_ads_ads_dist=1.2,
            manual_min_ads_slab_dist=1.0,
            distance_scale_ads_ads=0.80,
            distance_scale_ads_slab=0.65,
            reference_inputs=[],
            reference_recursive=False,
            reference_pair_stats={},
            reference_scale_ads_ads=0.95,
            reference_scale_ads_slab=0.95,
            export_seed_plot=True,
        )

    valid_groups = [bundle["parent_group"]]
    for item in bundle["candidate_subgroups"]:
        if item.get("ok"):
            valid_groups.append(item["group"])
    valid_groups = list(dict.fromkeys(valid_groups))
    print("\n可用于吸附生成的 wallpaper group：")
    for i, g in enumerate(valid_groups, start=1):
        print(f"  {i}. {g}")
    while True:
        s = input("请输入编号 [1]: ").strip() or "1"
        try:
            idx = int(s)
            if 1 <= idx <= len(valid_groups):
                wallpaper_group = valid_groups[idx - 1]
                break
        except Exception:
            pass
        print("输入无效，请重新输入。")

    mode_key = ask_menu(
        "请选择吸附位点生成模式：",
        [
            ("1", "fixed_spacing：在不等价单元内按固定间距生成候选位点；后续再单独选择距离阈值规则"),
            ("2", "POSCAR 键长参考：先读取 1 个或多个 POSCAR 的最近邻键长统计，再给出 site_spacing / adsorption_height / 距离阈值的建议；其它生成流程保持不变"),
            ("3", "wyckoff：根据当前所选 wallpaper group 的 Wyckoff 高对称位点或高对称线生成吸附 seed；本模式替代原来的“默认共价半径”模式"),
        ],
        "1",
    )

    if mode_key == "1":
        mode = "fixed_spacing"
        mode_variant = "fixed_spacing"
        prefer_reference_assistant = False
        prefer_covalent_assistant = False
        use_wyckoff_mode = False
    elif mode_key == "2":
        mode = "fixed_spacing"
        mode_variant = "fixed_spacing_poscar_reference"
        prefer_reference_assistant = True
        prefer_covalent_assistant = False
        use_wyckoff_mode = False
    else:
        mode = "wyckoff"
        prefer_reference_assistant = False
        prefer_covalent_assistant = True
        use_wyckoff_mode = True

    domain_key = ask_menu(
        "请选择用于放置原子的 domain：",
        [
            ("1", "search_domain：推荐，专门用于放置原子，通常更稳"),
            ("2", "validation_domain：验证用区域，边界与特殊位置问题更多"),
        ],
        "1",
    )
    domain_kind = "search_domain" if domain_key == "1" else "validation_domain"
    if use_wyckoff_mode and domain_kind == "search_domain":
        print("\n说明：Wyckoff 特殊点 / 特殊线通常位于对称元素或不等价单元边界上，而基础脚本中的 search_domain 会相对 validation_domain 向内收缩。")
        print("为避免高对称 Wyckoff 位点在 search_domain 中被整体过滤掉，Wyckoff 模式会自动改用 validation_domain 来收集 seed 点。")
        domain_kind = "validation_domain"

    while True:
        raw = input("请输入吸附原子元素符号，可输入 1~5 种，例如 Cu P 或 H O N [H]: ").strip() or "H"
        try:
            adsorbate_elements = parse_adsorbate_elements(raw)
            break
        except Exception as e:
            print(f"输入无效：{e}")

    site_spacing: Optional[float] = None
    adsorption_height: Optional[float] = None
    wyckoff_submode: Optional[str] = None
    wyckoff_line_spacing: Optional[float] = None

    if use_wyckoff_mode:
        wk = ask_menu(
            "请选择 Wyckoff 子模式：",
            [
                ("1", "wyckoff_special_only：只使用当前 wallpaper group 下的特殊高对称点（有限个）"),
                ("2", "wyckoff_special_plus_lines：使用特殊高对称点，并沿 mirror/glide 特殊线按给定步长离散采样"),
            ],
            "1",
        )
        if wk == "1":
            wyckoff_submode = "wyckoff_special_only"
            mode_variant = "wyckoff_special_only"
            site_spacing = 0.0
            wyckoff_line_spacing = None
        else:
            wyckoff_submode = "wyckoff_special_plus_lines"
            mode_variant = "wyckoff_special_plus_lines"
            wyckoff_line_spacing = ask_float_default("请输入 Wyckoff 特殊线的离散采样步长 wyckoff_line_spacing（Å），例如 1.0", 1.0)
            site_spacing = float(wyckoff_line_spacing)
        adsorption_height = ask_float_default("请输入吸附原子距表面最高原子的高度（Å），例如 2.0", 2.0)
        print("\n说明：Wyckoff 模式依赖特殊位点 / 特殊线位，因此程序会自动保留 special positions。")
        allow_special_positions = True
    else:
        if not prefer_reference_assistant:
            site_spacing = ask_float_default("请输入候选位点固定间距（Å），例如 2.0", 2.0)
            adsorption_height = ask_float_default("请输入吸附原子距表面最高原子的高度（Å），例如 2.0", 2.0)
        sp_key = ask_menu(
            "是否允许 special positions（如镜面线、旋转中心、边界上的位点）？",
            [("1", "no，默认不允许"), ("2", "yes，允许")],
            "1",
        )
        allow_special_positions = (sp_key == "2")

    enum_key = ask_menu(
        "请选择占位枚举模式：",
        [
            ("1", "single_test：每次只占据 1 个独立位点轨道，用于测试流程"),
            ("2", "full_occupancy_enumeration：所有独立位点全遍历；每个位点可为空或被任一元素占据"),
            ("3", "fixed_total_occupied：只生成总占位轨道数恰好为 n 的结构"),
            ("4", "occupied_range：只生成总占位轨道数在 [n_min, n_max] 范围内的结构"),
        ],
        "2",
    )
    enum_mode_map = {"1": "single_test", "2": "full_occupancy_enumeration", "3": "fixed_total_occupied", "4": "occupied_range"}
    enumeration_mode = enum_mode_map[enum_key]
    exact_total_occupied = None
    occupied_range = None
    if enumeration_mode == "fixed_total_occupied":
        exact_total_occupied = ask_int_default("请输入总占位轨道数 n", 1)
    elif enumeration_mode == "occupied_range":
        nmin = ask_int_default("请输入最小总占位轨道数 n_min", 0, positive=False, allow_zero=True)
        nmax = ask_int_default("请输入最大总占位轨道数 n_max", 2)
        if nmin > nmax:
            nmin, nmax = nmax, nmin
        occupied_range = (nmin, nmax)

    max_output_structures = ask_int_default("请输入最大输出结构数", 200)

    dd_key = ask_menu(
        "是否对生成结构进行查重？",
        [("1", "none：不查重"), ("2", "fast：快速查重（推荐）")],
        "2",
    )
    dedup_mode = "none" if dd_key == "1" else "fast"

    reference_inputs: List[str] = []
    reference_recursive = False
    reference_pair_stats: Dict[str, Dict[str, float]] = {}
    reference_scale_ads_ads = 0.95
    reference_scale_ads_slab = 0.95
    relevant_pair_keys = infer_relevant_pair_keys(adsorbate_elements, slab)

    ref_source_key = "1"
    if prefer_reference_assistant:
        print("\n当前已选择“POSCAR 键长参考”模式。")
        print("程序会先读取参考 POSCAR 的最近邻键长统计，再建议 site_spacing、adsorption_height 与距离阈值。")
        ref_pick = ask_menu(
            "请选择参考 POSCAR 的读取方式：",
            [
                ("1", "current_folder_poscars：扫描当前目录中的 POSCAR/CONTCAR/vasp 等结构文件"),
                ("2", "custom_paths：手动输入 1 个或多个 POSCAR、目录或通配符"),
            ],
            "1",
        )
        ref_source_key = {"1": "2", "2": "3"}[ref_pick]
    elif prefer_covalent_assistant:
        if use_wyckoff_mode:
            print("\n当前已选择“wyckoff”模式。")
            print("本模式默认优先推荐 covalent_auto 或 manual 两种阈值规则；如果需要参考结构统计，请改用模式 2。")
        else:
            print("\n当前已选择“默认共价半径”模式。")
            print("程序将默认优先使用共价半径规则；如果需要基于参考 POSCAR 的键长统计，请改用第 2 种模式。")

    has_reference_stats = False
    if ref_source_key != "1":
        recursive_key = ask_menu(
            "读取目录时是否递归扫描子目录？",
            [("1", "no，只扫描当前目录层"), ("2", "yes，递归扫描")],
            "1",
        )
        reference_recursive = (recursive_key == "2")
        while True:
            if ref_source_key == "2":
                raw_inputs = "."
                print("\n将扫描当前目录中的参考结构文件。")
            else:
                raw_inputs = input("请输入参考 POSCAR 路径、目录或通配符，可输入多个，例如 POSCAR refs/ refs/*.vasp [POSCAR]: ").strip() or "POSCAR"
            paths = expand_reference_structure_paths(raw_inputs, recursive=reference_recursive)
            loaded = load_reference_structures(paths)
            if not loaded:
                print("没有成功读取到参考结构。")
                if prefer_reference_assistant:
                    retry_key = ask_menu(
                        "POSCAR 键长参考模式需要读到至少一个参考结构。请选择下一步：",
                        [("1", "重新尝试当前读取方式"), ("2", "改为扫描当前目录"), ("3", "改为手动输入路径或通配符"), ("4", "放弃本次运行")],
                        "1",
                    )
                    if retry_key == "2":
                        ref_source_key = "2"
                        continue
                    if retry_key == "3":
                        ref_source_key = "3"
                        continue
                    if retry_key == "4":
                        raise RuntimeError("在 POSCAR 键长参考模式下未能读取到任何参考结构，程序终止。")
                    continue
                if ref_source_key == "2":
                    break
                continue
            reference_inputs = [str(p) for p in paths]
            print(f"\n成功读取参考结构数量 = {len(loaded)}")
            for p0, _ in loaded[:10]:
                print(f"  - {p0}")
            if len(loaded) > 10:
                print(f"  ... 其余 {len(loaded)-10} 个文件已省略")
            reference_pair_stats = analyze_reference_pair_stats(loaded, relevant_pair_keys)
            print_reference_pair_stats(reference_pair_stats, relevant_pair_keys)
            missing = [k for k in relevant_pair_keys if reference_pair_stats.get(k, {}).get("n", 0) <= 0]
            if missing:
                print("\n以下元素对在参考 POSCAR 中未获得可靠统计：")
                for k in missing:
                    print(f"  - {k}")
            has_reference_stats = any(reference_pair_stats.get(k, {}).get("n", 0) > 0 for k in relevant_pair_keys)
            if has_reference_stats:
                print("\n说明：这里统计的是每个原子到目标元素的最近邻距离分布，而不是把所有成对距离都直接当作键长。")
                print("程序会显示 min / q05 / mean / median / q95 / max / n 等统计量。")
                print("建议先参考统计范围，再用 q05 × scale 得到推荐的最小允许距离。")
                print("对于模式 2，本版还会先用这些统计给出 site_spacing 与 adsorption_height 的建议值。")
                break
            if prefer_reference_assistant:
                print("\n虽然读到了参考结构，但没有得到与当前吸附元素/表面元素相关的可靠最近邻统计。")
                retry_key = ask_menu(
                    "请选择下一步：",
                    [("1", "重新输入参考 POSCAR 路径或读取方式"), ("2", "继续，后续可选择 hybrid_reference_auto 或 covalent_auto 回退"), ("3", "放弃本次运行")],
                    "2",
                )
                if retry_key == "1":
                    repick = ask_menu(
                        "请选择参考 POSCAR 的读取方式：",
                        [("1", "current_folder_poscars：扫描当前目录中的 POSCAR/CONTCAR/vasp 等结构文件"), ("2", "custom_paths：手动输入 1 个或多个 POSCAR、目录或通配符")],
                        "1",
                    )
                    ref_source_key = {"1": "2", "2": "3"}[repick]
                    continue
                if retry_key == "3":
                    raise RuntimeError("在 POSCAR 键长参考模式下未获得相关元素对统计，程序终止。")
            break

    if prefer_reference_assistant:
        if has_reference_stats:
            suggested_spacing = suggest_site_spacing_from_reference_stats(adsorbate_elements, reference_pair_stats, fallback=2.0)
            suggested_height = suggest_adsorption_height_from_reference_stats(adsorbate_elements, slab, reference_pair_stats, fallback=2.0)
            print_reference_geometry_suggestions(suggested_spacing, suggested_height)
        else:
            suggested_spacing = 2.0
            suggested_height = 2.0
            print("\n未获得可靠参考统计，模式 2 的几何参数建议回退到默认值：site_spacing = 2.0 Å，adsorption_height = 2.0 Å。")
        site_spacing = ask_float_default("请输入候选位点固定间距 site_spacing（Å）", round(float(suggested_spacing), 3))
        adsorption_height = ask_float_default("请输入吸附原子距表面最高原子的初始高度 adsorption_height（Å）", round(float(suggested_height), 3))

    manual_min_ads_ads_dist = 1.2
    manual_min_ads_slab_dist = 1.0
    distance_scale_ads_ads = 0.80
    distance_scale_ads_slab = 0.65

    if prefer_covalent_assistant:
        if has_reference_stats:
            threshold_key = ask_menu(
                "请选择距离阈值规则：",
                [("1", "covalent_auto：默认优先使用共价半径自动估计阈值，并使用缩放因子"), ("2", "manual_plain：直接手动输入统一最小 ads-ads 与 ads-slab 距离阈值"), ("3", "manual_guided_by_reference：先显示参考 POSCAR 键长建议，再手动输入统一阈值"), ("4", "hybrid_reference_auto：优先使用参考 POSCAR；缺失元素对自动回退到共价半径规则")],
                "1",
            )
            threshold_rule = {"1": "covalent_auto", "2": "manual", "3": "manual_guided_by_reference", "4": "hybrid_reference"}[threshold_key]
        else:
            threshold_key = ask_menu(
                "请选择距离阈值规则：",
                [("1", "covalent_auto：默认优先使用共价半径自动估计阈值，并使用缩放因子"), ("2", "manual_plain：直接手动输入统一最小 ads-ads 与 ads-slab 距离阈值")],
                "1",
            )
            threshold_rule = "covalent_auto" if threshold_key == "1" else "manual"
    elif has_reference_stats:
        if prefer_reference_assistant:
            print("\n提示：模式 2 更推荐使用按元素对生效的 poscar_reference_auto 或 hybrid_reference_auto。")
            print("如果改用 manual_guided_by_reference 的统一阈值，往往会更保守，从而显著减少生成结构数量。")
        threshold_key = ask_menu(
            "请选择距离阈值规则：",
            [("1", "manual_plain：直接手动输入统一最小 ads-ads 与 ads-slab 距离阈值"), ("2", "manual_guided_by_reference：先显示参考 POSCAR 键长建议，再手动输入统一阈值"), ("3", "covalent_auto：根据共价半径自动估计阈值，并使用缩放因子"), ("4", "poscar_reference_auto：根据参考 POSCAR 的最近邻统计自动生成按元素对的阈值"), ("5", "hybrid_reference_auto：优先使用参考 POSCAR；缺失元素对自动回退到共价半径规则")],
            "5" if prefer_reference_assistant else "1",
        )
        threshold_rule = {"1": "manual", "2": "manual_guided_by_reference", "3": "covalent_auto", "4": "poscar_reference", "5": "hybrid_reference"}[threshold_key]
    else:
        if ref_source_key != "1":
            print("\n未能从参考 POSCAR 获得可靠统计，将只提供 manual 与 covalent_auto 两种阈值规则。")
        threshold_key = ask_menu(
            "请选择距离阈值规则：",
            [("1", "manual_plain：直接手动输入统一最小 ads-ads 与 ads-slab 距离阈值"), ("2", "covalent_auto：根据共价半径自动估计阈值，并使用缩放因子")],
            "2" if (prefer_covalent_assistant or prefer_reference_assistant) else "1",
        )
        threshold_rule = "manual" if threshold_key == "1" else "covalent_auto"

    if threshold_rule == "manual":
        manual_min_ads_ads_dist = ask_float_default("请输入 adsorbate-adsorbate 的最小允许距离（Å），例如 1.8", 1.2)
        manual_min_ads_slab_dist = ask_float_default("请输入 adsorbate-slab 的最小允许距离（Å），例如 1.6", 1.0)
    elif threshold_rule == "manual_guided_by_reference":
        reference_scale_ads_ads = ask_float_default("请输入参考建议中 ads-ads 的缩放因子（乘到 q05 上，常用 0.90~1.10）", 0.95)
        reference_scale_ads_slab = ask_float_default("请输入参考建议中 ads-slab 的缩放因子（乘到 q05 上，常用 0.90~1.10）", 0.95)
        summary = summarize_reference_guided_thresholds(adsorbate_elements, slab, reference_pair_stats, reference_scale_ads_ads, reference_scale_ads_slab)
        print_reference_guided_threshold_summary(summary, margin_ratio=0.10)
        default_ads_ads = float(summary.get("suggested_ads_ads") or 1.2)
        default_ads_slab = float(summary.get("suggested_ads_slab") or 1.0)
        if summary.get("suggested_ads_ads") is None:
            print("  ads-ads 未获得可靠参考建议，默认回退到 1.2 Å，请手动修改。")
        if summary.get("suggested_ads_slab") is None:
            print("  ads-slab 未获得可靠参考建议，默认回退到 1.0 Å，请手动修改。")
        manual_min_ads_ads_dist = ask_float_default("请输入最终统一 adsorbate-adsorbate 最小允许距离（Å）", round(default_ads_ads, 3))
        manual_min_ads_slab_dist = ask_float_default("请输入最终统一 adsorbate-slab 最小允许距离（Å）", round(default_ads_slab, 3))
    elif threshold_rule == "covalent_auto":
        distance_scale_ads_ads = ask_float_default("请输入 ads-ads 共价半径缩放因子，例如 0.80", 0.80)
        distance_scale_ads_slab = ask_float_default("请输入 ads-slab 共价半径缩放因子，例如 0.65", 0.65)
    else:
        reference_scale_ads_ads = ask_float_default("请输入 reference 规则下 ads-ads 最小距离缩放因子（乘到 q05 上，常用 0.90~1.10）", 0.95)
        reference_scale_ads_slab = ask_float_default("请输入 reference 规则下 ads-slab 最小距离缩放因子（乘到 q05 上，常用 0.90~1.10）", 0.95)
        distance_scale_ads_ads = ask_float_default("请输入共价半径回退规则的 ads-ads 缩放因子（参考缺失时使用）", 0.80)
        distance_scale_ads_slab = ask_float_default("请输入共价半径回退规则的 ads-slab 缩放因子（参考缺失时使用）", 0.65)

    pbc_check_shell = ask_int_default("请输入 PBC 最近邻检查的平移壳层（通常 1 即可）", 1)

    ep_key = ask_menu("是否导出候选位点示意图？", [("1", "yes"), ("2", "no")], "1")
    export_seed_plot = ep_key == "1"

    return AdsorptionGenConfigV2(
        enabled=True,
        mode=mode,
        mode_variant=mode_variant,
        wallpaper_group=wallpaper_group,
        domain_kind=domain_kind,
        adsorbate_elements=adsorbate_elements,
        site_spacing=float(site_spacing),
        adsorption_height=float(adsorption_height),
        allow_special_positions=allow_special_positions,
        wyckoff_submode=wyckoff_submode,
        wyckoff_line_spacing=wyckoff_line_spacing,
        enumeration_mode=enumeration_mode,
        exact_total_occupied=exact_total_occupied,
        occupied_range=occupied_range,
        max_output_structures=max_output_structures,
        dedup_mode=dedup_mode,
        pbc_check_shell=pbc_check_shell,
        threshold_rule=threshold_rule,
        manual_min_ads_ads_dist=manual_min_ads_ads_dist,
        manual_min_ads_slab_dist=manual_min_ads_slab_dist,
        distance_scale_ads_ads=distance_scale_ads_ads,
        distance_scale_ads_slab=distance_scale_ads_slab,
        reference_inputs=reference_inputs,
        reference_recursive=reference_recursive,
        reference_pair_stats=reference_pair_stats,
        reference_scale_ads_ads=reference_scale_ads_ads,
        reference_scale_ads_slab=reference_scale_ads_slab,
        export_seed_plot=export_seed_plot,
    )


# ----------------------------------------------------------------------------
# Group/domain selection.
# ----------------------------------------------------------------------------
def get_generation_group_record(bundle: Dict, wallpaper_group: str) -> Dict:
    if wallpaper_group == bundle["parent_group"]:
        return bundle["parent_result"]
    for item in bundle["candidate_subgroups"]:
        if item.get("ok") and item["group"] == wallpaper_group:
            return item
    raise ValueError(f"在 bundle 中找不到 group={wallpaper_group} 的有效记录。")



# ----------------------------------------------------------------------------
# Step 1: seed-point generators.
# ----------------------------------------------------------------------------
def generate_fixed_spacing_seed_points(
    slab: Structure,
    domain_poly_frac: List[Tuple[float, float]],
    spacing: float,
    domain_kind: str,
    include_boundary: bool = True,
) -> List[CandidateSite2D]:
    poly_cart = B.polygon_frac_to_cart(
        domain_poly_frac,
        np.array(slab.lattice.matrix[0][:2], dtype=float),
        np.array(slab.lattice.matrix[1][:2], dtype=float),
    )
    xmin, ymin = np.min(poly_cart[:, 0]), np.min(poly_cart[:, 1])
    xmax, ymax = np.max(poly_cart[:, 0]), np.max(poly_cart[:, 1])

    x0 = math.floor(xmin / spacing) * spacing
    y0 = math.floor(ymin / spacing) * spacing
    nx = max(1, int(math.ceil((xmax - x0) / spacing)) + 1)
    ny = max(1, int(math.ceil((ymax - y0) / spacing)) + 1)

    seeds: List[CandidateSite2D] = []
    sid = 1
    for ix in range(nx + 1):
        for iy in range(ny + 1):
            cart_xy = np.array([x0 + ix * spacing, y0 + iy * spacing], dtype=float)
            frac_xy = _cart_xy_to_frac_xy(cart_xy, slab)
            if not B.point_in_polygon_frac((float(frac_xy[0]), float(frac_xy[1])), domain_poly_frac, include_boundary=include_boundary):
                continue
            seeds.append(
                CandidateSite2D(
                    seed_id=sid,
                    frac_xy=(float(frac_xy[0]), float(frac_xy[1])),
                    cart_xy=(float(cart_xy[0]), float(cart_xy[1])),
                    domain_kind=domain_kind,
                )
            )
            sid += 1
    return seeds


def _dedup_frac_xy_points(frac_points: List[Tuple[float, float]], slab: Structure, tol: float = 1e-5) -> List[Tuple[float, float]]:
    unique: List[np.ndarray] = []
    out: List[Tuple[float, float]] = []
    A = _get_ab_xy_matrix(slab)
    for p in frac_points:
        q = _mod1_xy(p)
        is_new = True
        for r in unique:
            d = q - r
            d -= np.round(d)
            if float(np.linalg.norm(A @ d)) < tol:
                is_new = False
                break
        if is_new:
            unique.append(q)
            out.append((float(q[0]), float(q[1])))
    return out


def _build_candidate_sites_from_frac_points(
    slab: Structure,
    frac_points: List[Tuple[float, float]],
    domain_poly_frac: List[Tuple[float, float]],
    domain_kind: str,
    include_boundary: bool = True,
) -> List[CandidateSite2D]:
    kept: List[Tuple[float, float]] = []
    for u, v in frac_points:
        q = _mod1_xy((u, v))
        if B.point_in_polygon_frac((float(q[0]), float(q[1])), domain_poly_frac, include_boundary=include_boundary):
            kept.append((float(q[0]), float(q[1])))
    kept = _dedup_frac_xy_points(kept, slab)
    seeds: List[CandidateSite2D] = []
    for sid, (u, v) in enumerate(kept, start=1):
        cart = _frac_xy_to_cart_xy((u, v), slab)
        seeds.append(
            CandidateSite2D(
                seed_id=sid,
                frac_xy=(float(u), float(v)),
                cart_xy=(float(cart[0]), float(cart[1])),
                domain_kind=domain_kind,
            )
        )
    return seeds


def _segment_intersection_frac(
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    q1: Tuple[float, float],
    q2: Tuple[float, float],
    tol: float = 1e-10,
) -> Optional[Tuple[float, float]]:
    p1 = np.array(p1, dtype=float)
    p2 = np.array(p2, dtype=float)
    q1 = np.array(q1, dtype=float)
    q2 = np.array(q2, dtype=float)
    r = p2 - p1
    s = q2 - q1
    denom = r[0] * s[1] - r[1] * s[0]
    if abs(denom) < tol:
        return None
    qp = q1 - p1
    t = (qp[0] * s[1] - qp[1] * s[0]) / denom
    u = (qp[0] * r[1] - qp[1] * r[0]) / denom
    if -tol <= t <= 1.0 + tol and -tol <= u <= 1.0 + tol:
        x = p1 + t * r
        return float(x[0]), float(x[1])
    return None


def _collect_wyckoff_special_frac_points(group: str) -> List[Tuple[float, float]]:
    elems = B.get_symmetry_elements_for_group(group)
    pts: List[Tuple[float, float]] = []

    for item in elems.get("rotation_centers", []):
        if len(item) >= 2:
            pts.append((float(item[0]), float(item[1])))

    line_sets = []
    for key in ("mirror_lines", "glide_lines"):
        for seg in elems.get(key, []):
            if len(seg) == 2:
                p0, p1 = seg
                pts.append((float(p0[0]), float(p0[1])))
                pts.append((float(p1[0]), float(p1[1])))
                line_sets.append(((float(p0[0]), float(p0[1])), (float(p1[0]), float(p1[1]))))

    for (a0, a1), (b0, b1) in itertools.combinations(line_sets, 2):
        inter = _segment_intersection_frac(a0, a1, b0, b1)
        if inter is not None:
            pts.append(inter)

    return pts


def _sample_frac_line_segment_by_cart_spacing(
    slab: Structure,
    p0: Tuple[float, float],
    p1: Tuple[float, float],
    spacing: float,
) -> List[Tuple[float, float]]:
    c0 = _frac_xy_to_cart_xy(p0, slab)
    c1 = _frac_xy_to_cart_xy(p1, slab)
    L = float(np.linalg.norm(c1 - c0))
    if L < 1e-10:
        return [p0]
    nseg = max(1, int(math.ceil(L / max(spacing, 1e-8))))
    ts = np.linspace(0.0, 1.0, nseg + 1)
    pts = []
    for t in ts:
        uv = (1.0 - t) * np.array(p0, dtype=float) + t * np.array(p1, dtype=float)
        pts.append((float(uv[0]), float(uv[1])))
    return pts


def generate_wyckoff_seed_points(
    slab: Structure,
    wallpaper_group: str,
    domain_poly_frac: List[Tuple[float, float]],
    domain_kind: str,
    wyckoff_submode: str,
    wyckoff_line_spacing: Optional[float],
) -> List[CandidateSite2D]:
    elems = B.get_symmetry_elements_for_group(wallpaper_group)
    frac_points = _collect_wyckoff_special_frac_points(wallpaper_group)

    # 对于 Wyckoff 模式，除显式对称元素外，也把当前 domain 的顶点加入候选。
    # 这样像 p6mm / p4mm 这类群在不等价单元顶点上的高对称位点不会漏掉。
    frac_points.extend([(float(u), float(v)) for (u, v) in domain_poly_frac])

    if wyckoff_submode == "wyckoff_special_plus_lines":
        line_spacing = float(wyckoff_line_spacing or 1.0)
        for key in ("mirror_lines", "glide_lines"):
            for seg in elems.get(key, []):
                if len(seg) != 2:
                    continue
                p0, p1 = seg
                frac_points.extend(
                    _sample_frac_line_segment_by_cart_spacing(
                        slab,
                        (float(p0[0]), float(p0[1])),
                        (float(p1[0]), float(p1[1])),
                        line_spacing,
                    )
                )

    seeds = _build_candidate_sites_from_frac_points(
        slab=slab,
        frac_points=frac_points,
        domain_poly_frac=domain_poly_frac,
        domain_kind=domain_kind,
        include_boundary=True,
    )
    return seeds


# ----------------------------------------------------------------------------
# Step 2: symmetry orbits and dedup.
# ----------------------------------------------------------------------------
def build_site_orbits_from_seed_points(
    slab: Structure,
    seed_points: List[CandidateSite2D],
    wallpaper_group: str,
    angle_tag: Optional[str],
    allow_special_positions: bool,
    tol: float = 1e-5,
) -> List[SiteOrbit2D]:
    ops = B.get_wallpaper_operations(wallpaper_group, angle_tag=angle_tag)
    general_mult = B.GENERAL_POSITION_MULTIPLICITY[wallpaper_group]

    orbits_by_key: Dict[Tuple[Tuple[float, float], ...], SiteOrbit2D] = {}
    next_orbit_id = 1
    for seed in seed_points:
        seed_xy = np.array(seed.frac_xy, dtype=float)
        orbit_frac_raw = [B.apply_affine(op, seed_xy) for op in ops]
        orbit_frac_unique = _unique_frac_xy_mod1(orbit_frac_raw, slab=slab, tol=tol)
        multiplicity = len(orbit_frac_unique)
        is_special = multiplicity < general_mult
        if is_special and (not allow_special_positions):
            continue
        key = _canonical_orbit_key(orbit_frac_unique)
        if key in orbits_by_key:
            orbits_by_key[key].source_seed_ids.append(seed.seed_id)
            continue
        rep = np.array(sorted([tuple(_mod1_xy(p)) for p in orbit_frac_unique])[0], dtype=float)
        rep_cart = _frac_xy_to_cart_xy(rep, slab)
        orbit_cart = [_frac_xy_to_cart_xy(p, slab) for p in orbit_frac_unique]
        orbits_by_key[key] = SiteOrbit2D(
            orbit_id=next_orbit_id,
            representative_frac_xy=(float(rep[0]), float(rep[1])),
            representative_cart_xy=(float(rep_cart[0]), float(rep_cart[1])),
            multiplicity=multiplicity,
            is_special_position=is_special,
            frac_points=[(float(_mod1_xy(p)[0]), float(_mod1_xy(p)[1])) for p in orbit_frac_unique],
            cart_points=[(float(c[0]), float(c[1])) for c in orbit_cart],
            source_seed_ids=[seed.seed_id],
        )
        next_orbit_id += 1
    return sorted(orbits_by_key.values(), key=lambda x: x.orbit_id)


# ----------------------------------------------------------------------------
# Step 3: distance rules and feasibility.
# ----------------------------------------------------------------------------
def build_ads_ads_threshold_table(config: AdsorptionGenConfigV2) -> Dict[Tuple[str, str], float]:
    species = config.adsorbate_elements
    table: Dict[Tuple[str, str], float] = {}
    for i, s1 in enumerate(species):
        for s2 in species[i:]:
            key_t = tuple(sorted((s1, s2)))
            key_s = pair_key_str(s1, s2)
            if config.threshold_rule in {"manual", "manual_guided_by_reference"}:
                d = config.manual_min_ads_ads_dist
            elif config.threshold_rule == "covalent_auto":
                d = config.distance_scale_ads_ads * (covalent_radius_of_symbol(s1) + covalent_radius_of_symbol(s2))
            else:
                d_ref = get_reference_threshold_from_stats(key_s, config.reference_pair_stats, config.reference_scale_ads_ads)
                if d_ref is not None:
                    d = d_ref
                else:
                    d = config.distance_scale_ads_ads * (covalent_radius_of_symbol(s1) + covalent_radius_of_symbol(s2))
            table[key_t] = float(d)
    return table


def build_ads_slab_threshold_table(config: AdsorptionGenConfigV2, slab: Structure) -> Dict[Tuple[str, str], float]:
    slab_species = sorted({site.specie.symbol for site in slab.sites})
    table: Dict[Tuple[str, str], float] = {}
    for sa in config.adsorbate_elements:
        for ss in slab_species:
            key_s = pair_key_str(sa, ss)
            if config.threshold_rule in {"manual", "manual_guided_by_reference"}:
                d = config.manual_min_ads_slab_dist
            elif config.threshold_rule == "covalent_auto":
                d = config.distance_scale_ads_slab * (covalent_radius_of_symbol(sa) + covalent_radius_of_symbol(ss))
            else:
                d_ref = get_reference_threshold_from_stats(key_s, config.reference_pair_stats, config.reference_scale_ads_slab)
                if d_ref is not None:
                    d = d_ref
                else:
                    d = config.distance_scale_ads_slab * (covalent_radius_of_symbol(sa) + covalent_radius_of_symbol(ss))
            table[(sa, ss)] = float(d)
    return table


def precompute_orbit_and_pairwise_distances(
    slab: Structure,
    site_orbits: List[SiteOrbit2D],
    config: AdsorptionGenConfigV2,
) -> Tuple[Dict[int, OrbitFeasibility], Dict[Tuple[int, int], float], Dict[Tuple[int, int], float]]:
    z_cart, frac_z = _fractional_adsorption_z(slab, config.adsorption_height)
    slab_frac = np.array([site.frac_coords for site in slab.sites], dtype=float)
    slab_syms = [site.specie.symbol for site in slab.sites]
    ads_ads_thr = build_ads_ads_threshold_table(config)
    ads_slab_thr = build_ads_slab_threshold_table(config, slab)

    feasibility: Dict[int, OrbitFeasibility] = {}
    pair_dmin: Dict[Tuple[int, int], float] = {}
    self_dmin: Dict[Tuple[int, int], float] = {}

    for orb in site_orbits:
        self_min = _pbc_2d_min_distance_between_orbits(orb, orb, slab, shell=config.pbc_check_shell, same_orbit=True)
        species_allowed = {}
        min_slab_dist_by_species = {}
        ads_frac_full = np.array([[u, v, frac_z] for (u, v) in orb.frac_points], dtype=float)
        d_all = slab.lattice.get_all_distances(ads_frac_full, slab_frac)
        for sp in config.adsorbate_elements:
            min_d = float(np.min(d_all)) if d_all.size > 0 else float("inf")
            min_slab_dist_by_species[sp] = min_d
            allow_self = True
            thr_self = ads_ads_thr[(sp, sp)]
            if len(orb.frac_points) >= 2 or math.isfinite(self_min):
                if self_min < thr_self:
                    allow_self = False
            allow_slab = True
            for i_ads in range(d_all.shape[0]):
                for j_slab in range(d_all.shape[1]):
                    ss = slab_syms[j_slab]
                    if d_all[i_ads, j_slab] < ads_slab_thr[(sp, ss)]:
                        allow_slab = False
                        break
                if not allow_slab:
                    break
            species_allowed[sp] = bool(allow_self and allow_slab)
        feasibility[orb.orbit_id] = OrbitFeasibility(
            orbit_id=orb.orbit_id,
            species_allowed=species_allowed,
            self_min_dist=self_min,
            min_slab_dist_by_species=min_slab_dist_by_species,
        )

    for i, oa in enumerate(site_orbits):
        for ob in site_orbits[i:]:
            d = _pbc_2d_min_distance_between_orbits(oa, ob, slab, shell=config.pbc_check_shell, same_orbit=(oa.orbit_id == ob.orbit_id))
            pair_dmin[(oa.orbit_id, ob.orbit_id)] = d
            pair_dmin[(ob.orbit_id, oa.orbit_id)] = d
            if oa.orbit_id == ob.orbit_id:
                self_dmin[(oa.orbit_id, oa.orbit_id)] = d
    return feasibility, pair_dmin, self_dmin


# ----------------------------------------------------------------------------
# Step 4: DFS enumeration with pruning.
# ----------------------------------------------------------------------------
def make_pattern_dedup_key(orbit_species: Dict[int, str], site_orbits_by_id: Dict[int, SiteOrbit2D], frac_z: float) -> str:
    items = []
    for oid in sorted(orbit_species):
        sp = orbit_species[oid]
        orb = site_orbits_by_id[oid]
        pts = sorted((round(u % 1.0, 6), round(v % 1.0, 6), round(frac_z, 6)) for (u, v) in orb.frac_points)
        items.append({"species": sp, "points": pts})
    return json.dumps(items, sort_keys=True, ensure_ascii=False)


def build_pattern_from_assignment(
    slab: Structure,
    site_orbits_by_id: Dict[int, SiteOrbit2D],
    orbit_species: Dict[int, str],
    pattern_id: int,
    adsorption_height: float,
) -> PatternAssignment:
    z_cart, frac_z = _fractional_adsorption_z(slab, adsorption_height)
    ads_frac = []
    ads_cart = []
    n_total = 0
    for oid in sorted(orbit_species):
        sp = orbit_species[oid]
        orb = site_orbits_by_id[oid]
        for (u, v) in orb.frac_points:
            ads_frac.append((sp, float(u), float(v), float(frac_z)))
            cart = _frac_to_cart3([u, v, frac_z], slab)
            ads_cart.append((sp, float(cart[0]), float(cart[1]), float(cart[2])))
            n_total += 1
    key = make_pattern_dedup_key(orbit_species, site_orbits_by_id, frac_z)
    return PatternAssignment(
        pattern_id=pattern_id,
        orbit_species=dict(sorted(orbit_species.items())),
        n_occupied_orbits=len(orbit_species),
        n_adsorbates_total=n_total,
        adsorbate_frac_coords=ads_frac,
        adsorbate_cart_coords=ads_cart,
        dedup_key=key,
    )


def enumerate_adsorption_patterns_v2(
    slab: Structure,
    site_orbits: List[SiteOrbit2D],
    config: AdsorptionGenConfigV2,
) -> Tuple[List[PatternAssignment], Dict]:
    if not site_orbits:
        return [], {"pruned_self_orbit": 0, "pruned_pair_conflict": 0, "pruned_count_constraint": 0, "dedup_dropped": 0}

    feasibility, pair_dmin, _ = precompute_orbit_and_pairwise_distances(slab, site_orbits, config)
    ads_ads_thr = build_ads_ads_threshold_table(config)
    site_orbits_by_id = {x.orbit_id: x for x in site_orbits}
    orbit_ids = [x.orbit_id for x in site_orbits]

    stats = {"pruned_self_orbit": 0, "pruned_pair_conflict": 0, "pruned_count_constraint": 0, "dedup_dropped": 0}
    seen_keys = set()
    patterns: List[PatternAssignment] = []
    next_pid = 1

    def count_ok(n_occ: int, remaining: int) -> bool:
        if config.enumeration_mode == "single_test":
            return n_occ <= 1
        if config.enumeration_mode == "fixed_total_occupied":
            target = int(config.exact_total_occupied or 0)
            if n_occ > target:
                return False
            if n_occ + remaining < target:
                return False
        elif config.enumeration_mode == "occupied_range":
            nmin, nmax = config.occupied_range or (0, len(site_orbits))
            if n_occ > nmax:
                return False
            if n_occ + remaining < nmin:
                return False
        return True

    def final_ok(n_occ: int) -> bool:
        if config.enumeration_mode == "single_test":
            return n_occ == 1
        if config.enumeration_mode == "full_occupancy_enumeration":
            return True
        if config.enumeration_mode == "fixed_total_occupied":
            return n_occ == int(config.exact_total_occupied or 0)
        if config.enumeration_mode == "occupied_range":
            nmin, nmax = config.occupied_range or (0, len(site_orbits))
            return nmin <= n_occ <= nmax
        return False

    def is_compatible_with_existing(current_assign: Dict[int, str], oid_new: int, sp_new: str) -> bool:
        feas = feasibility[oid_new]
        if not feas.species_allowed.get(sp_new, False):
            stats["pruned_self_orbit"] += 1
            return False
        for oid_old, sp_old in current_assign.items():
            dmin = pair_dmin[(oid_new, oid_old)]
            thr = ads_ads_thr[tuple(sorted((sp_new, sp_old)))]
            if dmin < thr:
                stats["pruned_pair_conflict"] += 1
                return False
        return True

    def dfs(i: int, current_assign: Dict[int, str]):
        nonlocal next_pid
        if len(patterns) >= config.max_output_structures:
            return
        remaining = len(orbit_ids) - i
        n_occ = len(current_assign)
        if not count_ok(n_occ, remaining):
            stats["pruned_count_constraint"] += 1
            return
        if i == len(orbit_ids):
            if not final_ok(n_occ):
                return
            pat = build_pattern_from_assignment(slab, site_orbits_by_id, current_assign, next_pid, config.adsorption_height)
            if config.dedup_mode == "fast":
                if pat.dedup_key in seen_keys:
                    stats["dedup_dropped"] += 1
                    return
                seen_keys.add(pat.dedup_key)
            patterns.append(pat)
            next_pid += 1
            return

        oid = orbit_ids[i]
        # vacancy branch
        dfs(i + 1, current_assign)
        if len(patterns) >= config.max_output_structures:
            return
        # occupied branches
        for sp in config.adsorbate_elements:
            if is_compatible_with_existing(current_assign, oid, sp):
                current_assign[oid] = sp
                dfs(i + 1, current_assign)
                current_assign.pop(oid, None)
                if len(patterns) >= config.max_output_structures:
                    return

    dfs(0, {})
    return patterns, stats


# ----------------------------------------------------------------------------
# Step 5: build adsorbed slab and optional final validation.
# ----------------------------------------------------------------------------
def build_adsorbed_slab_from_pattern_v2(slab: Structure, pattern: PatternAssignment) -> Structure:
    new_slab = slab.copy()
    for sp, x, y, z in pattern.adsorbate_cart_coords:
        new_slab.append(sp, [x, y, z], coords_are_cartesian=True, validate_proximity=False)
    return new_slab


def final_validate_pattern_with_pbc(
    slab: Structure,
    ads_slab: Structure,
    pattern: PatternAssignment,
    config: AdsorptionGenConfigV2,
) -> Tuple[bool, Dict]:
    n0 = len(slab)
    if len(ads_slab) <= n0:
        return False, {"reason": "no_adsorbate_added"}
    slab_frac = np.array([site.frac_coords for site in ads_slab.sites[:n0]], dtype=float)
    slab_sym = [site.specie.symbol for site in ads_slab.sites[:n0]]
    ads_frac = np.array([site.frac_coords for site in ads_slab.sites[n0:]], dtype=float)
    ads_sym = [site.specie.symbol for site in ads_slab.sites[n0:]]

    ads_ads_thr = build_ads_ads_threshold_table(config)
    ads_slab_thr = build_ads_slab_threshold_table(config, slab)

    min_ads_ads = float("inf")
    if len(ads_frac) >= 2:
        d_aa = np.array(ads_slab.lattice.get_all_distances(ads_frac, ads_frac), dtype=float)
        for i in range(len(ads_frac)):
            d_aa[i, i] = np.inf
        min_ads_ads = float(np.min(d_aa))
        for i in range(len(ads_frac)):
            for j in range(i + 1, len(ads_frac)):
                thr = ads_ads_thr[tuple(sorted((ads_sym[i], ads_sym[j])))]
                if d_aa[i, j] < thr:
                    return False, {
                        "reason": "ads_ads_too_close_after_build",
                        "i": i,
                        "j": j,
                        "species_i": ads_sym[i],
                        "species_j": ads_sym[j],
                        "distance": float(d_aa[i, j]),
                        "threshold": float(thr),
                    }

    d_as = np.array(ads_slab.lattice.get_all_distances(ads_frac, slab_frac), dtype=float)
    min_ads_slab = float(np.min(d_as))
    for i in range(len(ads_frac)):
        for j in range(len(slab_frac)):
            thr = ads_slab_thr[(ads_sym[i], slab_sym[j])]
            if d_as[i, j] < thr:
                return False, {
                    "reason": "ads_slab_too_close_after_build",
                    "ads_index": i,
                    "slab_index": j,
                    "ads_species": ads_sym[i],
                    "slab_species": slab_sym[j],
                    "distance": float(d_as[i, j]),
                    "threshold": float(thr),
                }

    return True, {
        "reason": "ok",
        "min_ads_ads": None if not math.isfinite(min_ads_ads) else float(min_ads_ads),
        "min_ads_slab": float(min_ads_slab),
        "n_adsorbates_total": pattern.n_adsorbates_total,
        "n_occupied_orbits": pattern.n_occupied_orbits,
    }


# ----------------------------------------------------------------------------
# Export helpers.
# ----------------------------------------------------------------------------

def export_candidate_seed_plot(
    slab: Structure,
    group_record: Dict,
    config: AdsorptionGenConfigV2,
    seed_points: List[CandidateSite2D],
    site_orbits: List[SiteOrbit2D],
    outfile: Path,
):
    if not getattr(B, "MPL_OK", False):
        return
    import matplotlib.pyplot as plt

    dom = group_record[config.domain_kind]
    poly = np.array(dom["polygon_frac"], dtype=float)
    poly_cart = B.polygon_frac_to_cart(
        poly.tolist(),
        np.array(slab.lattice.matrix[0][:2], dtype=float),
        np.array(slab.lattice.matrix[1][:2], dtype=float),
    )
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.plot(*np.vstack([poly_cart, poly_cart[:1]]).T, "-")
    if seed_points:
        seeds_xy = np.array([s.cart_xy for s in seed_points], dtype=float)
        ax.scatter(seeds_xy[:, 0], seeds_xy[:, 1], s=20, marker="o", label="seed points")
    if site_orbits:
        reps_xy = np.array([orb.representative_cart_xy for orb in site_orbits], dtype=float)
        ax.scatter(reps_xy[:, 0], reps_xy[:, 1], s=40, marker="x", label="orbit reps")
        for orb in site_orbits:
            x, y = orb.representative_cart_xy
            ax.text(x, y, str(orb.orbit_id), fontsize=8)
    ax.set_aspect("equal", adjustable="box")
    if config.mode == "wyckoff":
        if config.wyckoff_submode == "wyckoff_special_plus_lines":
            title = f"{config.wallpaper_group} / {config.domain_kind} / wyckoff+lines / line_spacing={float(config.wyckoff_line_spacing or 0.0):.2f} Å"
        else:
            title = f"{config.wallpaper_group} / {config.domain_kind} / wyckoff_special_only"
    else:
        title = f"{config.wallpaper_group} / {config.domain_kind} / spacing={config.site_spacing:.2f} Å"
    ax.set_title(title)
    ax.set_xlabel("x (Å)")
    ax.set_ylabel("y (Å)")
    handles, labels = ax.get_legend_handles_labels()
    if labels:
        ax.legend(loc="best")
    fig.tight_layout()
    fig.savefig(outfile, dpi=200)
    plt.close(fig)


def write_structure_files_with_species_summary(workdir: Path, structure: Structure, selective_dynamics=None):
    B.ensure_dir(workdir)
    poscar = Poscar(structure, selective_dynamics=selective_dynamics)
    poscar.write_file(str(workdir / "POSCAR"))
    with open(workdir / "composition.txt", "w", encoding="utf-8") as f:
        f.write(str(structure.composition) + "\n")


def export_pattern_summary_csv(rows: List[Dict], outfile: Path):
    headers = [
        "pattern_id",
        "kept",
        "n_occupied_orbits",
        "n_adsorbates_total",
        "orbit_species",
        "reason",
        "min_ads_ads",
        "min_ads_slab",
    ]
    with open(outfile, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=headers)
        writer.writeheader()
        for r in rows:
            writer.writerow({k: r.get(k, "") for k in headers})


def export_adsorption_generation_v2(
    slab: Structure,
    group_record: Dict,
    config: AdsorptionGenConfigV2,
    seed_points: List[CandidateSite2D],
    site_orbits: List[SiteOrbit2D],
    enumeration_stats: Dict,
    pattern_records: List[Dict],
    outdir: Path,
):
    B.ensure_dir(outdir)
    meta = {
        "config": asdict(config),
        "group": config.wallpaper_group,
        "domain_kind": config.domain_kind,
        "n_seed_points": len(seed_points),
        "n_site_orbits": len(site_orbits),
        "seed_points": [asdict(x) for x in seed_points],
        "site_orbits": [asdict(x) for x in site_orbits],
        "enumeration_stats": enumeration_stats,
        "patterns": pattern_records,
    }
    with open(outdir / "adsorption_generation_summary.json", "w", encoding="utf-8") as f:
        json.dump(meta, f, ensure_ascii=False, indent=2)
    export_pattern_summary_csv(pattern_records, outdir / "patterns_summary.csv")
    if config.export_seed_plot:
        export_candidate_seed_plot(
            slab=slab,
            group_record=group_record,
            config=config,
            seed_points=seed_points,
            site_orbits=site_orbits,
            outfile=outdir / "candidate_sites.png",
        )


# ----------------------------------------------------------------------------
# Top-level adsorption workflow.
# ----------------------------------------------------------------------------

def run_adsorption_generation_workflow_v2(slab: Structure, bundle: Dict, outdir: Path):
    config = ask_adsorption_generation_config_v2(slab, bundle)
    if not config.enabled:
        print("\n未启用吸附结构生成。")
        return

    group_record = get_generation_group_record(bundle, config.wallpaper_group)
    surface_info = group_record["surface_info"]
    domain_poly_frac = list(group_record[config.domain_kind]["polygon_frac"])

    if config.mode == "fixed_spacing":
        print("\n开始生成固定间距候选位点...")
        seed_points = generate_fixed_spacing_seed_points(
            slab=slab,
            domain_poly_frac=domain_poly_frac,
            spacing=config.site_spacing,
            domain_kind=config.domain_kind,
            include_boundary=True,
        )
    elif config.mode == "wyckoff":
        print("\n开始生成 Wyckoff 候选位点...")
        seed_points = generate_wyckoff_seed_points(
            slab=slab,
            wallpaper_group=config.wallpaper_group,
            domain_poly_frac=domain_poly_frac,
            domain_kind=config.domain_kind,
            wyckoff_submode=str(config.wyckoff_submode or "wyckoff_special_only"),
            wyckoff_line_spacing=config.wyckoff_line_spacing,
        )
    else:
        raise NotImplementedError(f"未实现的吸附位点生成模式: {config.mode}")

    print(f"  候选 seed 点数量 = {len(seed_points)}")

    site_orbits = build_site_orbits_from_seed_points(
        slab=slab,
        seed_points=seed_points,
        wallpaper_group=config.wallpaper_group,
        angle_tag=surface_info.get("angle_tag", None),
        allow_special_positions=config.allow_special_positions,
        tol=1e-5,
    )
    print(f"  去重后的独立轨道数量 = {len(site_orbits)}")

    if not site_orbits:
        if config.mode == "wyckoff":
            print("  当前 wallpaper group 下未得到可用的 Wyckoff 种子点或轨道。")
            print("  对于低对称群，这种情况可能发生；此时建议改用 fixed_spacing 模式。")
        ads_dir = outdir / "adsorption_generation" / f"group_{config.wallpaper_group}"
        B.ensure_dir(ads_dir)
        export_adsorption_generation_v2(
            slab=slab,
            group_record=group_record,
            config=config,
            seed_points=seed_points,
            site_orbits=site_orbits,
            enumeration_stats={},
            pattern_records=[],
            outdir=ads_dir,
        )
        print("  没有可用的独立吸附位点轨道。")
        return

    patterns, enum_stats = enumerate_adsorption_patterns_v2(
        slab=slab,
        site_orbits=site_orbits,
        config=config,
    )
    print(f"  枚举后得到的 pattern 数量 = {len(patterns)}")
    print(f"  剪枝/查重统计 = {enum_stats}")

    ads_dir = outdir / "adsorption_generation" / f"group_{config.wallpaper_group}"
    B.ensure_dir(ads_dir)

    pattern_records: List[Dict] = []
    kept = 0
    for pat in patterns:
        ads_slab = build_adsorbed_slab_from_pattern_v2(slab, pat)
        ok, info = final_validate_pattern_with_pbc(slab, ads_slab, pat, config)
        orbit_species_text = "; ".join(f"orbit{oid}={sp}" for oid, sp in sorted(pat.orbit_species.items()))
        rec = {
            "pattern_id": pat.pattern_id,
            "kept": ok,
            "n_occupied_orbits": pat.n_occupied_orbits,
            "n_adsorbates_total": pat.n_adsorbates_total,
            "orbit_species": orbit_species_text,
            "reason": info.get("reason", ""),
            "min_ads_ads": info.get("min_ads_ads", ""),
            "min_ads_slab": info.get("min_ads_slab", ""),
            "pattern": asdict(pat),
            "filter": info,
        }
        if ok:
            kept += 1
            pdir = ads_dir / f"pattern_{pat.pattern_id:06d}"
            B.ensure_dir(pdir)
            write_structure_files_with_species_summary(pdir, ads_slab, selective_dynamics=None)
            with open(pdir / "adsorption_info.json", "w", encoding="utf-8") as f:
                json.dump(rec, f, ensure_ascii=False, indent=2)
        pattern_records.append(rec)
        if kept >= config.max_output_structures:
            break

    export_adsorption_generation_v2(
        slab=slab,
        group_record=group_record,
        config=config,
        seed_points=seed_points,
        site_orbits=site_orbits,
        enumeration_stats=enum_stats,
        pattern_records=pattern_records,
        outdir=ads_dir,
    )

    print("\n吸附结构生成完成。主要输出：")
    print(f"  - {ads_dir / 'adsorption_generation_summary.json'}")
    print(f"  - {ads_dir / 'patterns_summary.csv'}")
    if config.export_seed_plot:
        print(f"  - {ads_dir / 'candidate_sites.png'}")
    print(f"  - {ads_dir}")


# ----------------------------------------------------------------------------
# Hexagonal-like 1x1 slab basis normalization.
# ----------------------------------------------------------------------------
def normalize_hexagonal_surface_basis_to_120(slab: Structure, source_label: str = "") -> Tuple[Structure, Dict]:
    """Force hexagonal-like 1x1 surface cells to use a 120° in-plane primitive basis.

    The same physical hexagonal surface may be represented by equivalent 60° or 120° primitive bases.
    If current_basis_direct is interpreted on whichever basis happens to appear, the same input matrix can
    mean different supercells for different slab layer counts. This helper removes that ambiguity.
    """
    info0 = B.get_surface_2d_info(slab)
    meta = {
        "was_hexagonal_like": bool(info0.lattice_class == "hexagonal-like"),
        "changed": False,
        "normalization_matrix2d": None,
        "before": {
            "a": float(info0.a),
            "b": float(info0.b),
            "gamma": float(info0.gamma_deg),
            "lattice_class": info0.lattice_class,
            "angle_tag": info0.angle_tag,
            "wallpaper_candidates": list(info0.wallpaper_candidates),
        },
        "after": None,
    }

    if info0.lattice_class != "hexagonal-like":
        meta["after"] = dict(meta["before"])
        return slab, meta

    print("\n检测到当前 1x1 表面为 hexagonal-like。")
    if source_label:
        print(f"来源: {source_label}")
    print("为避免不同 slab 层数下等价的 60° / 120° primitive 基矢切换导致 supercell 输入歧义，")
    print("程序会先把 hexagonal-like 的 1x1 表面面内基矢统一规范到 120° 约定。")
    print("请仔细核实后续显示的 a1、a2 基矢以及相应 supercell 矩阵。")

    if info0.angle_tag == "120":
        print("当前 1x1 表面基矢已经是 120° 约定，无需换算。")
        meta["after"] = dict(meta["before"])
        return slab, meta

    if info0.angle_tag != "60":
        raise RuntimeError(
            f"hexagonal-like 表面的 primitive cell angle tag 异常: {info0.angle_tag}。"
            "当前版本要求六角表面在 supercell 输入前被统一到 120° 约定。"
        )

    trial_mats = [
        np.array([[1, 0], [-1, 1]], dtype=int),
        np.array([[1, -1], [0, 1]], dtype=int),
    ]
    slab_norm = None
    info1 = None
    used_m = None
    for m in trial_mats:
        slab_try = B.apply_surface_supercell_2d_matrix(slab.copy(), m)
        info_try = B.get_surface_2d_info(slab_try)
        if info_try.lattice_class == "hexagonal-like" and info_try.angle_tag == "120":
            slab_norm = slab_try
            info1 = info_try
            used_m = m
            break

    if slab_norm is None or info1 is None or used_m is None:
        raise RuntimeError("无法把当前 hexagonal-like 1x1 表面基矢稳定规范到 120° 约定。")

    meta["changed"] = True
    meta["normalization_matrix2d"] = used_m
    meta["after"] = {
        "a": float(info1.a),
        "b": float(info1.b),
        "gamma": float(info1.gamma_deg),
        "lattice_class": info1.lattice_class,
        "angle_tag": info1.angle_tag,
        "wallpaper_candidates": list(info1.wallpaper_candidates),
    }

    print("已将 1x1 表面基矢从 60° 约定规范到 120° 约定。")
    print(f"  规范化矩阵 = {matrix2d_to_text(used_m)}")
    print(f"  规范化前: a = {info0.a:.6f} Å, b = {info0.b:.6f} Å, gamma = {info0.gamma_deg:.3f}°, angle_tag = {info0.angle_tag}")
    print(f"  规范化后: a = {info1.a:.6f} Å, b = {info1.b:.6f} Å, gamma = {info1.gamma_deg:.3f}°, angle_tag = {info1.angle_tag}")

    return slab_norm, meta


# ----------------------------------------------------------------------------
# Supercell input helpers with explicit matrix convention preview.
# ----------------------------------------------------------------------------
def matrix2d_to_text(m: np.ndarray) -> str:
    m = np.array(m, dtype=int)
    return f"[[{m[0,0]}, {m[0,1]}], [{m[1,0]}, {m[1,1]}]]"


def preview_surface_info_for_matrix(ref_slab: Structure, applied_matrix2d: np.ndarray) -> Dict:
    slab_tmp = ref_slab.copy()
    slab_tmp = B.apply_surface_supercell_2d_matrix(slab_tmp, applied_matrix2d)
    info = B.get_surface_2d_info(slab_tmp)
    return {
        "slab": slab_tmp,
        "surface_info": info,
        "a": float(info.a),
        "b": float(info.b),
        "gamma": float(info.gamma_deg),
        "lattice_class": info.lattice_class,
        "angle_tag": info.angle_tag,
        "wallpaper_candidates": list(info.wallpaper_candidates),
    }


def print_supercell_preview(input_matrix2d: np.ndarray, applied_matrix2d: np.ndarray, preview: Dict, convention_desc: str):
    print("\n超胞矩阵预览：")
    print(f"  输入约定 = {convention_desc}")
    print(f"  输入矩阵 = {matrix2d_to_text(input_matrix2d)}")
    print(f"  实际应用矩阵 = {matrix2d_to_text(applied_matrix2d)}")
    print(f"  预测 det = {int(round(np.linalg.det(applied_matrix2d)))}")
    print("  预测 supercell 面内晶格信息：")
    print(f"    a = {preview['a']:.6f} Å")
    print(f"    b = {preview['b']:.6f} Å")
    print(f"    gamma = {preview['gamma']:.3f}°")
    print(f"    二维 Bravais 类型 = {preview['lattice_class']}")
    print(f"    primitive cell angle tag = {preview['angle_tag']}")
    print("  预测 wallpaper group 候选：")
    for g in preview['wallpaper_candidates']:
        print(f"    - {g}")


def ask_matrix2d_supercell_v4(structure: Optional[Structure] = None) -> Tuple[np.ndarray, str, Dict]:
    lattice_class = None
    angle_tag = None
    convention_key = "direct"
    convention_desc = "direct"
    if structure is not None:
        lattice_class, a_len, b_len, angle, angle_tag = B.classify_surface_2d_lattice(structure)
        print("\n当前 1x1 表面面内晶格信息：")
        print(f"  类型: {lattice_class}")
        print(f"  |a1| = {a_len:.6f} Å, |a2| = {b_len:.6f} Å, angle = {angle:.3f}°")
        if lattice_class == "hexagonal-like":
            current_basis_desc = f"当前显示的 a1, a2 基矢（夹角 {angle:.3f}°）"
            if angle_tag == "120":
                canonical_desc = "canonical_hex_60：按文献中常见的六角 60° 约定输入；程序会自动转换到当前统一后的 120° primitive 基矢"
            else:
                canonical_desc = "canonical_hex_60：按文献中常见的六角 60° 约定输入；当前基矢本身即为 60° 表示，因此不会额外转换"
            ck = ask_menu(
                "当前表面为 hexagonal-like。请选择 matrix2d 的输入约定：",
                [
                    ("1", canonical_desc),
                    ("2", f"current_basis_direct：直接按{current_basis_desc}输入；程序不做转换"),
                ],
                default_key="1",
            )
            if ck == "1":
                convention_key = "canonical_hex_60"
                if angle_tag == "120":
                    convention_desc = "canonical_hex_60 -> current 120° basis"
                else:
                    convention_desc = "canonical_hex_60 (current basis already 60°)"
            else:
                convention_key = "current_basis_direct"
                convention_desc = f"current_basis_direct (current displayed basis angle = {angle:.3f}°)"
    while True:
        raw = input("请输入 m11 m12 m21 m22，例如 2 1 -1 3: ").strip().split()
        if len(raw) != 4:
            print("请输入 4 个整数，例如：2 1 -1 3")
            continue
        try:
            m11, m12, m21, m22 = map(int, raw)
            input_m = np.array([[m11, m12], [m21, m22]], dtype=int)
            applied_m = input_m.copy()
            if structure is not None and lattice_class == "hexagonal-like" and convention_key == "canonical_hex_60":
                applied_m = B.convert_hex_matrix_from_canonical_60_to_current_basis(applied_m, angle_tag)
            applied_m, det = B.validate_matrix2d(applied_m)
            if structure is not None:
                preview = preview_surface_info_for_matrix(structure, applied_m)
                print_supercell_preview(input_m, applied_m, preview, convention_desc)
                if lattice_class == "hexagonal-like" and convention_key == "current_basis_direct":
                    print(f"  说明：你当前选择的是按显示出来的 {angle:.3f}° 基矢直接解释矩阵；因此结果应以这里的预览为准。")
                if B.ask_yes_no("是否确认采用这个 supercell？请输入 yes/no: "):
                    label = f"matrix_[{applied_m[0,0]},{applied_m[0,1]};{applied_m[1,0]},{applied_m[1,1]}]_det{det}"
                    meta = {
                        "input_matrix2d": input_m,
                        "matrix2d": applied_m,
                        "convention_key": convention_key,
                        "convention_desc": convention_desc,
                        "preview": preview,
                    }
                    return applied_m, label, meta
                print("请重新输入 supercell 矩阵。")
                continue
            label = f"matrix_[{applied_m[0,0]},{applied_m[0,1]};{applied_m[1,0]},{applied_m[1,1]}]_det{det}"
            meta = {
                "input_matrix2d": input_m,
                "matrix2d": applied_m,
                "convention_key": convention_key,
                "convention_desc": convention_desc,
                "preview": None,
            }
            return applied_m, label, meta
        except Exception as e:
            print(f"输入无效：{e}")


def ask_named_supercell_v4(structure: Structure) -> Tuple[np.ndarray, str, Dict]:
    lattice_class, _, _, _, angle_tag = B.classify_surface_2d_lattice(structure)
    if lattice_class in ("oblique", "rectangular"):
        return ask_matrix2d_supercell_v4(structure)
    options = B.get_named_supercell_options(lattice_class)
    print("\n可选命名超胞：")
    for k, (name, canonical_mtx) in options.items():
        applied_mtx = canonical_mtx.copy()
        if lattice_class == "hexagonal-like":
            applied_mtx = B.convert_hex_matrix_from_canonical_60_to_current_basis(canonical_mtx, angle_tag)
            print(f"  {k}. {name}   canonical = {matrix2d_to_text(canonical_mtx)}   applied = {matrix2d_to_text(applied_mtx)}")
        else:
            print(f"  {k}. {name}   matrix = {matrix2d_to_text(applied_mtx)}")
    print(f"  {len(options)+1}. custom_matrix")
    while True:
        s = input("请输入编号: ").strip()
        if s in options:
            name, canonical_mtx = options[s]
            applied_mtx = canonical_mtx.copy()
            convention_key = "direct"
            convention_desc = "direct"
            if lattice_class == "hexagonal-like":
                applied_mtx = B.convert_hex_matrix_from_canonical_60_to_current_basis(canonical_mtx, angle_tag)
                convention_key = "canonical_hex_60"
                convention_desc = "named hex cell (canonical_hex_60 -> current 120° basis)"
            applied_mtx, det = B.validate_matrix2d(applied_mtx)
            preview = preview_surface_info_for_matrix(structure, applied_mtx)
            print_supercell_preview(canonical_mtx, applied_mtx, preview, convention_desc)
            if B.ask_yes_no("是否确认采用这个 supercell？请输入 yes/no: "):
                meta = {
                    "input_matrix2d": canonical_mtx,
                    "matrix2d": applied_mtx,
                    "convention_key": convention_key,
                    "convention_desc": convention_desc,
                    "preview": preview,
                }
                return applied_mtx, name, meta
            print("请重新选择超胞。")
            continue
        if s == str(len(options) + 1):
            return ask_matrix2d_supercell_v4(structure)
        print("输入无效，请重新输入。")


def ask_diagonal_supercell_v4(structure: Optional[Structure] = None) -> Tuple[np.ndarray, str, Dict]:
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
                if not B.ask_yes_no("是否确认采用这个 supercell？请输入 yes/no: "):
                    print("请重新输入 diagonal supercell。")
                    continue
            meta = {
                "input_matrix2d": m,
                "matrix2d": m,
                "convention_key": "current_basis_direct",
                "convention_desc": "current_basis_direct (diagonal)",
                "preview": preview,
            }
            return m, label, meta
        except Exception:
            print("输入格式错误，请重新输入。")


def ask_supercell_mode_v9(reference_slab: Optional[Structure] = None) -> Dict:
    """Ask for supercell information on the exact slab/basis that will later be used.
    This avoids any mismatch between preview-time basis and actual applied basis.
    """
    if not B.ask_yes_no("\n是否需要生成表面 supercell？请输入 yes/no: "):
        return {"enabled": False, "mode": None, "matrix2d": np.array([[1, 0], [0, 1]], dtype=int), "label": "1x1", "preview": None}
    print("\n请选择超胞输入模式：")
    print("1. diagonal")
    print("2. named_surface_cell")
    print("3. matrix2d")
    while True:
        s = input("请输入模式编号（1/2/3）: ").strip()
        if s == "1":
            m, label, meta = ask_diagonal_supercell_v4(reference_slab)
            return {"enabled": True, "mode": "diagonal", "matrix2d": m, "label": label, **meta}
        if s == "2":
            if reference_slab is None:
                m, label, meta = ask_matrix2d_supercell_v4(None)
                return {"enabled": True, "mode": "matrix2d", "matrix2d": m, "label": label, **meta}
            m, label, meta = ask_named_supercell_v4(reference_slab)
            return {"enabled": True, "mode": "named_surface_cell", "matrix2d": m, "label": label, **meta}
        if s == "3":
            m, label, meta = ask_matrix2d_supercell_v4(reference_slab)
            return {"enabled": True, "mode": "matrix2d", "matrix2d": m, "label": label, **meta}
        print("请输入 1、2 或 3。")


def assert_supercell_matches_preview(slab_after_apply: Structure, preview: Optional[Dict], tol_len: float = 1e-6, tol_ang: float = 1e-5):
    if preview is None:
        return
    actual = B.get_surface_2d_info(slab_after_apply)
    mismatch = (
        abs(float(actual.a) - float(preview["a"])) > tol_len
        or abs(float(actual.b) - float(preview["b"])) > tol_len
        or abs(float(actual.gamma_deg) - float(preview["gamma"])) > tol_ang
        or actual.lattice_class != preview["lattice_class"]
        or actual.angle_tag != preview["angle_tag"]
        or list(actual.wallpaper_candidates) != list(preview["wallpaper_candidates"])
    )
    if mismatch:
        lines = [
            "supercell 预览与实际应用结果不一致。",
            f"preview: a={preview['a']:.6f}, b={preview['b']:.6f}, gamma={preview['gamma']:.6f}, class={preview['lattice_class']}, angle_tag={preview['angle_tag']}",
            f"actual : a={actual.a:.6f}, b={actual.b:.6f}, gamma={actual.gamma_deg:.6f}, class={actual.lattice_class}, angle_tag={actual.angle_tag}",
            f"preview wallpaper = {preview['wallpaper_candidates']}",
            f"actual  wallpaper = {list(actual.wallpaper_candidates)}",
        ]
        raise RuntimeError("\n".join(lines))

# ----------------------------------------------------------------------------
# Main workflow: reuse the existing base script, then append adsorption generation.
# ----------------------------------------------------------------------------
def main():
    print("=== Surface symmetry workflow + adsorption generation (v15) ===")
    outdir = Path(B.prompt("请输入输出目录", default="surface_symmetry_adsorption_output_v15"))
    B.ensure_dir(outdir)

    build_mode = B.ask_choice("请选择起点：bulk / surface", ["bulk", "surface"], "surface")
    generated_surface_path = None

    if build_mode == "bulk":
        source_path = Path(B.prompt("请输入 bulk POSCAR 路径", default="POSCAR"))
        if not source_path.exists():
            raise FileNotFoundError(f"未找到文件: {source_path}")
        bulk = Structure.from_file(str(source_path))

        symprec = ask_float_default("请输入对称性分析 symprec，例如 0.10", 0.01)
        conv, prim, bulk_info = B.standardize_structures(bulk, symprec=symprec)
        print("\nbulk 对称性分析结果：")
        print(f"  空间群 = {bulk_info.space_group_symbol} ({bulk_info.space_group_number})")
        print(f"  晶系 = {bulk_info.crystal_system}")
        print(f"  点阵类型 = {bulk_info.lattice_type}")

        max_miller = B.ask_int("请输入要列出的最大 Miller 指数，例如 3: ")
        inequivalent_hkls = B.get_symmetrically_distinct_miller_indices(conv, max_miller)
        if not inequivalent_hkls:
            raise RuntimeError("未找到对称不等价表面。")
        B.print_inequivalent_hkls_with_optional_four_index(inequivalent_hkls, conv, bulk_info)

        hkl = B.ask_miller_for_structure(conv, bulk_info)
        candidates = B.get_termination_candidates(conv, hkl, probe_layers=8, vacuum=B.VACUUM_THICKNESS)
        if not candidates:
            raise RuntimeError("该表面未枚举到可用 termination。")
        term = B.choose_termination(candidates)
        layers = B.ask_layer_list()[0]

        # Build and standardize the exact slab first.
        # The same slab/basis is then used both for preview and for actual make_supercell.
        slab = B.make_single_slab(conv, hkl, layers=layers, shift=term["shift"], vacuum=B.VACUUM_THICKNESS)
        slab = B.orthogonalize_slab_cell_and_set_vacuum(slab, vacuum_thickness=B.VACUUM_THICKNESS, bottom_surface_z=B.BOTTOM_SURFACE_Z)
        slab, hex_norm_meta = normalize_hexagonal_surface_basis_to_120(
            slab,
            source_label=f"bulk -> slab ({B.hkl_to_str(hkl)}, termination={term['index']}, layers={layers})",
        )
        supercell_info = ask_supercell_mode_v9(reference_slab=slab)

        print("\n是否给 POSCAR 加 Selective dynamics，并固定底部若干层？")
        print("输入 0 表示不固定任何层")
        print("输入 1 表示固定最下面 1 层")
        print("输入 2 表示固定最下面 2 层")
        fixed_bottom_layers = B.ask_int("请输入固定底部层数: ", allow_zero=True)

        if supercell_info["enabled"]:
            print("\n已确认 supercell 信息：")
            if "input_matrix2d" in supercell_info:
                print(f"  输入矩阵 = {matrix2d_to_text(supercell_info['input_matrix2d'])}")
            print(f"  实际应用矩阵 = {matrix2d_to_text(supercell_info['matrix2d'])}")
            if supercell_info.get("convention_desc"):
                print(f"  输入约定 = {supercell_info['convention_desc']}")
            slab = B.apply_surface_supercell_2d_matrix(slab, supercell_info["matrix2d"])
            assert_supercell_matches_preview(slab, supercell_info.get("preview"))
            actual_after_apply = B.get_surface_2d_info(slab)
            print("\nsupercell 实际应用后的面内晶格信息：")
            print(f"  a = {actual_after_apply.a:.6f} Å")
            print(f"  b = {actual_after_apply.b:.6f} Å")
            print(f"  gamma = {actual_after_apply.gamma_deg:.3f}°")
            print(f"  二维 Bravais 类型 = {actual_after_apply.lattice_class}")
            print(f"  primitive cell angle tag = {actual_after_apply.angle_tag}")
            print("  实际 wallpaper group 候选：")
            for _g in actual_after_apply.wallpaper_candidates:
                print(f"    - {_g}")
        selective_dynamics = B.get_selective_dynamics_flags(slab, fixed_bottom_layers=fixed_bottom_layers, z_tol=0.35)

        surface_dir = outdir / f"surface_{B.hkl_to_str(hkl)}"
        B.ensure_dir(surface_dir)
        generated_surface_path = B.write_structure_files(surface_dir, slab, selective_dynamics=selective_dynamics)
        B.write_layer_visualization_files(surface_dir, slab, selective_dynamics=selective_dynamics, z_tol=0.35)
        print(f"\n已生成 surface POSCAR: {generated_surface_path}")
    else:
        source_path = Path(B.prompt("请输入 surface POSCAR 路径", default="POSCAR"))
        if not source_path.exists():
            raise FileNotFoundError(f"未找到文件: {source_path}")
        slab = Structure.from_file(str(source_path))
        slab, hex_norm_meta = normalize_hexagonal_surface_basis_to_120(
            slab,
            source_label=f"surface input: {source_path}",
        )
        surface_dir = outdir / "surface_from_input"
        B.ensure_dir(surface_dir)
        generated_surface_path = B.write_structure_files(surface_dir, slab, selective_dynamics=None)
        print(f"\n已读取并导出 surface 结构到: {generated_surface_path}")

    surface_info = B.get_surface_2d_info(slab)
    B.print_wallpaper_and_layer_info(surface_info)
    parent_group = B.choose_wallpaper_group(surface_info.wallpaper_candidates)
    bundle = B.build_subgroup_bundle_for_slab(slab, parent_group)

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

    B.export_bundle(bundle, outdir)
    B.export_subgroup_artifacts(slab, bundle, outdir)

    run_adsorption_generation_workflow_v2(slab=slab, bundle=bundle, outdir=outdir)

    print("\n全部完成。主要输出：")
    print(f"  - {outdir / 'subgroup_bundle.json'}")
    print(f"  - {outdir / 'subgroups'}")
    print(f"  - {outdir / 'adsorption_generation'}")
    if generated_surface_path:
        print(f"  - 结构文件目录: {generated_surface_path.parent}")


if __name__ == "__main__":
    main()
