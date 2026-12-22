#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
通用 cluster 生成、bulk 参考筛选与拓扑去重脚本（v18_local_bulk_vasp，支持当前目录 bulk POSCAR、自适应晶格与 VASP 输入文件生成）

本版核心策略（v16 bulk guided）：
1. 保留平面、层状、立体三类初始 seed
2. 先做不优化的粗去重与 cheap score 预筛
3. 只保留少量候选进入短 MDMin 预优化
4. 仅对更少量、排名靠前的候选再做很短的 LBFGS 精修
5. seed 阶段采用“弱筛选 + 宽松筛选 + 最终筛选”三级策略，避免中等尺寸体系大量被误杀
6. 将“最近邻成键数接近 bulk、但 cluster 允许略低”细化到每个原子的局域配位分布层面
7. 生成阶段显式扩充平面、层状、立体、链/环等模板，并允许自适应补种子
8. 最终输出优先兼顾平面、层状、立体等多样性
9. 在速度、效率和精度之间采用“单点 -> 短 MDMin -> 极短 LBFGS”的分层优化
10. 对超过用户设定阈值的体系引入 bulk-guided seeds：从当前目录下的真实 POSCAR 分析近邻、键长、键角与结构各向异性，并据此生成 bulk-like 片段 seed
11. 对较大 cluster 的质量评分中加入 bulk 相似性项，使内部局域环境逐渐向 bulk 靠拢，同时仍保留平面/层状/立体多样性
12. 保留并输出：
   - 总键数
   - 每种元素平均配位数
   - 每种元素局域配位分布
   - 最短键长
   - 平均键长
   - 是否连通
   - 几何类别
   - 质量评分
"""


import csv
import math
import random
import itertools
import os
import re
import shutil
import subprocess
import argparse
import json
from pathlib import Path
from collections import defaultdict
from functools import lru_cache

import numpy as np

from ase import Atoms
from ase.io import write, read
from ase.optimize import MDMin, LBFGS
from ase.build import bulk as ase_build_bulk
from ase.calculators.calculator import Calculator, all_changes
from ase.calculators.emt import EMT
from ase.calculators.eam import EAM
from ase.data import atomic_numbers, covalent_radii
from ase.neighborlist import neighbor_list

try:
    from pymatgen.core import Molecule
    from pymatgen.core.molecule_matcher import MoleculeMatcher
    HAS_PYMATGEN = True
except Exception:
    Molecule = None
    MoleculeMatcher = None
    HAS_PYMATGEN = False


# =========================================================
# 参数
# =========================================================
RANDOM_SEED = 20260403
random.seed(RANDOM_SEED)
np.random.seed(RANDOM_SEED)

OUTPUT_DIR = "generated_clusters"
BULK_REF_DIR = "."
CELL_SIZE = 30.0
MIN_OUTPUT_IMAGE_GAP = 12.0
MAX_BULK_COMPONENTS = 5
USE_LOCAL_BULK_POSCAR = False

EAM_POTENTIAL_MAP = {
    # "Cu": "/path/to/Cu_u3.eam",
    # "Ni": "/path/to/Ni_u3.eam",
}

MAX_COMPOSITIONS_PER_SIZE = 14
MAX_INITIAL_PER_FORMULA = 48
MAX_KEEP_PER_FORMULA = 4
MAX_KEEP_SMALL_FORMULA = 2
MAX_KEEP_MEDIUM_FORMULA = 3

# 方案 2：不做 GA 扩增；只做“粗筛 -> 短 MDMin”
PREOPT_FMAX = 0.90
PREOPT_STEPS = 8
SINGLE_POINT_KEEP_SMALL = 5
SINGLE_POINT_KEEP_LARGE = 7
MDMIN_KEEP_SMALL = 3
MDMIN_KEEP_MEDIUM = 4
MDMIN_KEEP_LARGE = 5
REFINE_MIN_N = 5
REFINE_KEEP_SMALL = 2
REFINE_KEEP_MEDIUM = 2
REFINE_KEEP_LARGE = 3
REFINE_FMAX_SMALL = 0.45
REFINE_FMAX_MEDIUM = 0.55
REFINE_FMAX_LARGE = 0.65
REFINE_STEPS_SMALL = 18
REFINE_STEPS_MEDIUM = 14
REFINE_STEPS_LARGE = 10

MIN_DIST_SCALE = 0.68
BOND_SCALE = 1.18
CM_SIG_RMSD_TOL = 3.5
SMALL_CLUSTER_RMSD_TOL = 0.18
GENERAL_PAIRWISE_DIST_TOL = 0.12
MEDIUM_PAIRWISE_DIST_TOL = 0.16
LARGE_PAIRWISE_DIST_TOL = 0.22
PYMATGEN_MOLECULE_TOL = 0.20
SEED_PAIRWISE_DIST_TOL = 0.12

MUTATION_RATTLE_SIGMA = 0.10
MUTATION_SCALE_RANGE = (0.97, 1.03)
WL_ITERS = 3

QUEUE_CORE_MAP = {"mem64": 24, "mem128": 24, "mem256": 56, "mem384": 48}
DEFAULT_QUEUE = "mem64"

POTCAR_ROOT = Path("/share/home/USER/soft/potpaw_PBE.64")
ENCUT = 400
USER_POTCAR_MAP = {
    # "Ti": "Ti_pv",
    # "Ga": "Ga_d",
}

ULTRAFAST_DIRECT_RETURN_N = 4
ULTRAFAST_SMALL_N = 8
ULTRAFAST_TINY_INITIAL = 12
ULTRAFAST_SMALL_INITIAL = 20
ULTRAFAST_MEDIUM_INITIAL = 30
SEED_GENERATION_MAX_ATTEMPTS_FACTOR = 240
SEED_GENERATION_MIN_MAX_ATTEMPTS = 600
DIVERSITY_KEEP_SMALL = 4
DIVERSITY_KEEP_MEDIUM = 5
DIVERSITY_KEEP_LARGE = 6
RAW_POOL_FACTOR = 4
RAW_POOL_MIN = 20
SEED_SUPPLEMENT_MIN = 4

BULK_GUIDED_MIN_N = 8
BULK_GUIDED_DOMINANT_N = 10
RUNTIME_BULK_GUIDED_MIN_N = BULK_GUIDED_MIN_N
BULK_GUIDED_EXTRA_INITIAL = 10
BULK_GUIDED_TARGET_FACTOR = 1.2
BULK_FRAGMENT_POOL_FACTOR = 4
BULK_FRAGMENT_POOL_MIN = 48
BULK_COMPACT_KEEP = 2
BULK_SLAB_KEEP = 2
BULK_LINE_KEEP = 1


# =========================================================
# 输入与基础工具
# =========================================================

def parse_elements_input(text: str):
    elems = text.strip().split()
    if not elems:
        raise ValueError("元素输入不能为空。")
    out = []
    seen = set()
    for e in elems:
        if e not in atomic_numbers:
            raise ValueError(f"无法识别元素：{e}")
        if e not in seen:
            out.append(e)
            seen.add(e)
    if len(out) > MAX_BULK_COMPONENTS:
        raise ValueError(f"当前版本最多支持 {MAX_BULK_COMPONENTS} 个元素，请减少输入元素数目。")
    return out

def generate_combinations(elements):
    combos = []
    for r in range(1, len(elements) + 1):
        for c in itertools.combinations(elements, r):
            combos.append("-".join(c))
    return combos


def parse_size_spec(spec: str):
    spec = spec.strip()
    if "-" in spec:
        a, b = spec.split("-", 1)
        lo = int(a)
        hi = int(b)
        if lo <= 0 or hi <= 0 or lo > hi:
            raise ValueError(f"非法范围：{spec}")
        return list(range(lo, hi + 1))
    else:
        n = int(spec)
        if n <= 0:
            raise ValueError(f"非法大小：{spec}")
        return [n]


def parse_sizes_mapping(combos, sizes_text: str):
    raw = sizes_text.strip().split()
    if len(raw) != len(combos):
        raise ValueError(f"sizes 参数需要提供 {len(combos)} 个设置，当前为 {len(raw)} 个。组合顺序为：{' '.join(combos)}")
    mapping = {}
    for combo, s in zip(combos, raw):
        mapping[combo] = parse_size_spec(s)
    return mapping


def ask_sizes_for_combos(combos):
    print("\n请按组合顺序输入每种组合的原子数范围或单个原子数。")
    print("例如：1-10 2-8 3-15")
    print("若组合为 Cu P Cu-P，则分别对应 Cu、P、Cu-P")
    print("若输入 10 8 15，则分别仅生成 10、8、15 原子体系\n")

    print("组合顺序如下：")
    for i, c in enumerate(combos, start=1):
        print(f"  {i}. {c}")

    while True:
        raw_text = input("\n请输入每个组合对应的原子数设置：").strip()
        try:
            return parse_sizes_mapping(combos, raw_text)
        except Exception as e:
            print(f"输入有误：{e}")


def validate_queue_name(queue_name: str):
    q = (queue_name or DEFAULT_QUEUE).strip()
    if q not in QUEUE_CORE_MAP:
        raise ValueError(f"暂不支持队列 {q}，可选为：{', '.join(sorted(QUEUE_CORE_MAP))}")
    return q


def get_queue_cores(queue_name: str):
    return int(QUEUE_CORE_MAP.get(queue_name, QUEUE_CORE_MAP[DEFAULT_QUEUE]))


def configure_worker_env():
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")
    os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
    os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")


def composition_partitions(total_n, k):
    if k == 1:
        yield (total_n,)
        return
    for first in range(1, total_n - k + 2):
        for rest in composition_partitions(total_n - first, k - 1):
            yield (first,) + rest


def enumerate_compositions_for_combo(combo_elems, total_n, max_compositions=14):
    k = len(combo_elems)
    if k == 1:
        return [(total_n,)]

    all_parts = list(composition_partitions(total_n, k))
    if len(all_parts) <= max_compositions:
        return all_parts

    if k == 2:
        idx = np.linspace(0, len(all_parts) - 1, num=max_compositions, dtype=int)
        return [all_parts[i] for i in idx]

    random.shuffle(all_parts)
    return all_parts[:max_compositions]


def build_formula_label(elements, counts):
    return "".join([f"{e}{n}" for e, n in zip(elements, counts)])


def center_atoms(atoms: Atoms, cell_size=CELL_SIZE):
    atoms = atoms.copy()
    atoms.set_cell([cell_size, cell_size, cell_size])
    atoms.set_pbc([False, False, False])
    atoms.center()
    return atoms


def random_rotation_matrix():
    u1, u2, u3 = np.random.rand(3)
    q1 = math.sqrt(1 - u1) * math.sin(2 * math.pi * u2)
    q2 = math.sqrt(1 - u1) * math.cos(2 * math.pi * u2)
    q3 = math.sqrt(u1) * math.sin(2 * math.pi * u3)
    q4 = math.sqrt(u1) * math.cos(2 * math.pi * u3)
    q = np.array([q1, q2, q3, q4], dtype=float)
    q /= np.linalg.norm(q)

    q1, q2, q3, q4 = q
    R = np.array([
        [1 - 2*(q3*q3 + q4*q4),     2*(q2*q3 - q1*q4),     2*(q2*q4 + q1*q3)],
        [    2*(q2*q3 + q1*q4), 1 - 2*(q2*q2 + q4*q4),     2*(q3*q4 - q1*q2)],
        [    2*(q2*q4 - q1*q3),     2*(q3*q4 + q1*q2), 1 - 2*(q2*q2 + q3*q3)],
    ])
    return R


def apply_random_rotation(atoms: Atoms):
    atoms = atoms.copy()
    pos = atoms.get_positions()
    center = pos.mean(axis=0)
    pos = pos - center
    pos = pos @ random_rotation_matrix().T
    pos = pos + center
    atoms.set_positions(pos)
    return atoms


def add_small_random_displacements(atoms: Atoms, sigma=0.10):
    atoms = atoms.copy()
    pos = atoms.get_positions()
    pos += np.random.normal(scale=sigma, size=pos.shape)
    atoms.set_positions(pos)
    return atoms


# =========================================================
# 成键与参考信息
# =========================================================
def cov_radius(sym):
    return covalent_radii[atomic_numbers[sym]]


def is_metal_like(sym):
    metals = {
        "Li", "Na", "K", "Rb", "Cs",
        "Be", "Mg", "Ca", "Sr", "Ba",
        "Al", "Ga", "In", "Tl",
        "Cu", "Ag", "Au", "Ni", "Pd", "Pt",
        "Fe", "Co", "Ti", "V", "Cr", "Mn",
        "Zn", "Cd", "Sn", "Pb", "Rh", "Ir"
    }
    return sym in metals


def preferred_coordination_fallback(sym):
    if sym in {"H", "F", "Cl", "Br", "I"}:
        return 1
    if sym in {"O", "S", "Se", "Te"}:
        return 2
    if sym in {"N", "P", "As", "Sb", "Bi"}:
        return 3
    if sym in {"B", "Al", "Ga"}:
        return 3
    if sym in {"C", "Si", "Ge"}:
        return 4
    if is_metal_like(sym):
        return 4
    return 3


def fallback_bond_length(sym1, sym2):
    r1 = cov_radius(sym1)
    r2 = cov_radius(sym2)
    rsum = max(0.8, r1 + r2)

    m1 = is_metal_like(sym1)
    m2 = is_metal_like(sym2)

    if m1 and m2:
        return 1.08 * rsum
    elif (not m1) and (not m2):
        return 0.93 * rsum
    else:
        return 0.98 * rsum




def candidate_bulk_ref_dirs():
    # 新版只在当前工作目录下查找 bulk POSCAR 文件
    return [Path.cwd().resolve()]


def try_read_bulk_ref_file(name_base: str, return_path: bool = False):
    if not USE_LOCAL_BULK_POSCAR:
        if return_path:
            return None, None
        return None

    suffixes = [".vasp", ".cif", ".xyz", ".poscar", ".POSCAR"]
    for bulk_dir in candidate_bulk_ref_dirs():
        if not bulk_dir.exists():
            continue
        for suf in suffixes:
            p = bulk_dir / f"{name_base}{suf}"
            if p.exists():
                try:
                    atoms = read(str(p))
                    if return_path:
                        return atoms, p
                    return atoms
                except Exception as e:
                    print(f"[WARN] 无法读取 bulk 参考文件: {p} ({e})")
    if return_path:
        return None, None
    return None


def bulk_ref_exists(name_base: str):
    if not USE_LOCAL_BULK_POSCAR:
        return False, None
    suffixes = [".vasp", ".cif", ".xyz", ".poscar", ".POSCAR"]
    for bulk_dir in candidate_bulk_ref_dirs():
        if not bulk_dir.exists():
            continue
        for suf in suffixes:
            p = bulk_dir / f"{name_base}{suf}"
            if p.exists():
                return True, p
    return False, None


def try_build_elemental_bulk(symbol: str):
    try:
        return ase_build_bulk(symbol)
    except Exception:
        return None



def _nonperiodic_bulk_stats(atoms: Atoms):
    syms = atoms.get_chemical_symbols()
    pos = atoms.get_positions()
    n = len(atoms)
    if n < 2:
        return None

    pair_buckets = defaultdict(list)
    local_min = []
    for i in range(n):
        dists = []
        for j in range(n):
            if i == j:
                continue
            d = np.linalg.norm(pos[i] - pos[j])
            pair = tuple(sorted((syms[i], syms[j])))
            pair_buckets[pair].append(d)
            dists.append(d)
        if dists:
            local_min.append(min(dists))
    if not local_min:
        return None

    pair_avg_len = {}
    for pair, arr in pair_buckets.items():
        arr = np.array(sorted(arr), dtype=float)
        idx = min(len(arr) - 1, max(0, int(0.20 * len(arr))))
        pair_avg_len[pair] = float(arr[idx])

    def pair_cut(s1, s2):
        pair = tuple(sorted((s1, s2)))
        base = pair_avg_len.get(pair, fallback_bond_length(s1, s2))
        max_cut = 2.0 * (cov_radius(s1) + cov_radius(s2))
        return min(ref_bond_cutoff_from_length(base), max_cut)

    graph, lengths = build_graph_with_pair_cutoffs(atoms, pair_cut)
    return graph, lengths



def _build_periodic_first_shell_data(atoms: Atoms):
    """
    直接在周期性晶胞上统计第一近邻壳层。
    对 primitive cell（哪怕只有 1 个原子）也允许通过周期镜像形成邻居，
    因此不能简单丢掉 i == j 的条目，只需排除 d≈0 的自邻居。
    """
    syms = atoms.get_chemical_symbols()
    n = len(atoms)
    if n < 1:
        return None

    max_cov = max(cov_radius(s) for s in syms)
    search_cut = max(6.0, 2.8 * max_cov + 2.8)
    i_idx, j_idx, dists, vecs = neighbor_list('ijdD', atoms, search_cut)

    if len(dists) == 0:
        return None

    candidates = defaultdict(list)
    min_by_atom = {i: 1e30 for i in range(n)}

    for i, j, d, vec in zip(i_idx, j_idx, dists, vecs):
        i = int(i)
        j = int(j)
        d = float(d)
        if d < 1e-8:
            continue
        vec = np.array(vec, dtype=float)
        candidates[i].append((j, d, vec))
        if d < min_by_atom[i]:
            min_by_atom[i] = d

    if not candidates:
        return None

    shell_cut_by_atom = {}
    for i in range(n):
        dmin = min_by_atom.get(i, 1e30)
        if dmin > 1e20:
            shell_cut_by_atom[i] = None
        else:
            shell_cut_by_atom[i] = 1.28 * dmin

    kept_neighbors = defaultdict(list)
    elem_deg = defaultdict(list)
    elem_pair_len = defaultdict(list)
    bond_vectors = []

    for i in range(n):
        sc_i = shell_cut_by_atom.get(i)
        if sc_i is None:
            continue
        sym_i = syms[i]
        local_kept = []
        for j, d, vec in candidates.get(i, []):
            sym_j = syms[j]
            pair_max = 2.0 * (cov_radius(sym_i) + cov_radius(sym_j))
            pair_cut = min(sc_i, pair_max)
            if d <= pair_cut:
                local_kept.append((j, vec, d))
                pair = tuple(sorted((sym_i, sym_j)))
                elem_pair_len[pair].append(float(d))
                bond_vectors.append(np.array(vec, dtype=float))
        kept_neighbors[i] = local_kept
        elem_deg[sym_i].append(len(local_kept))

    if not elem_deg:
        return None

    return {
        "neighbor_vectors": kept_neighbors,
        "elem_deg": elem_deg,
        "elem_pair_len": elem_pair_len,
        "bond_vectors": bond_vectors,
    }


def _build_periodic_first_shell_graph(atoms: Atoms):
    syms = atoms.get_chemical_symbols()
    n = len(atoms)
    if n < 2:
        return None, None, None

    max_cov = max(cov_radius(s) for s in syms)
    search_cut = max(6.0, 2.6 * max_cov + 2.5)
    i_idx, j_idx, dists, vecs = neighbor_list('ijdD', atoms, search_cut)

    if len(dists) == 0:
        return None, None, None

    directed_best = {}
    min_by_atom = {i: 1e30 for i in range(n)}

    for i, j, d, vec in zip(i_idx, j_idx, dists, vecs):
        if i == j or d < 1e-8:
            continue
        key = (int(i), int(j))
        old = directed_best.get(key)
        if (old is None) or (d < old[0]):
            directed_best[key] = (float(d), np.array(vec, dtype=float))
        if d < min_by_atom[int(i)]:
            min_by_atom[int(i)] = float(d)

    if not directed_best:
        return None, None, None

    shell_cut_by_atom = {}
    for i in range(n):
        dmin = min_by_atom.get(i, 1e30)
        if dmin > 1e20:
            shell_cut_by_atom[i] = None
        else:
            shell_cut_by_atom[i] = 1.28 * dmin

    graph = [[] for _ in range(n)]
    lengths = []
    neighbor_vectors = defaultdict(list)
    pair_best = {}

    for (i, j), (d, vec) in directed_best.items():
        sc_i = shell_cut_by_atom.get(i)
        sc_j = shell_cut_by_atom.get(j)
        if sc_i is None or sc_j is None:
            continue
        pair_max = 2.0 * (cov_radius(syms[i]) + cov_radius(syms[j]))
        pair_cut = min(max(sc_i, sc_j), pair_max)
        if d > pair_cut:
            continue

        pair_key = tuple(sorted((i, j)))
        old = pair_best.get(pair_key)
        if (old is None) or (d < old[0]):
            pair_best[pair_key] = (float(d), np.array(vec, dtype=float), i, j)

        neighbor_vectors[i].append((j, np.array(vec, dtype=float), float(d)))

    for (a, b), (d, vec, i, j) in pair_best.items():
        graph[a].append(b)
        graph[b].append(a)
        lengths.append((a, b, d))

    return graph, lengths, neighbor_vectors


def _estimate_bulk_structure_kind(bond_vectors):
    if not bond_vectors:
        return "3d", np.eye(3).tolist(), [1.0, 1.0, 1.0]
    arr = np.array(bond_vectors, dtype=float)
    if len(arr) < 3:
        return "3d", np.eye(3).tolist(), [1.0, 1.0, 1.0]
    _, s, vt = np.linalg.svd(arr, full_matrices=False)
    s = np.array(sorted(s, reverse=True), dtype=float)
    if len(s) < 3:
        return "3d", np.eye(3).tolist(), [1.0, 1.0, 1.0]
    r21 = float(s[1] / max(s[0], 1e-8))
    r32 = float(s[2] / max(s[1], 1e-8))
    if r21 < 0.28:
        kind = "chain"
    elif r32 < 0.18:
        kind = "layered"
    else:
        kind = "3d"
    axes = vt.tolist() if vt.shape == (3, 3) else np.eye(3).tolist()
    return kind, axes, s.tolist()


def _extract_angle_stats(syms, neighbor_vectors):
    center_angle_stats = {}
    for i, neighs in neighbor_vectors.items():
        if len(neighs) < 2:
            continue
        center_sym = syms[i]
        center_angle_stats.setdefault(center_sym, [])
        for a in range(len(neighs)):
            va = neighs[a][1]
            na = np.linalg.norm(va)
            if na < 1e-8:
                continue
            for b in range(a + 1, len(neighs)):
                vb = neighs[b][1]
                nb = np.linalg.norm(vb)
                if nb < 1e-8:
                    continue
                c = np.clip(np.dot(va, vb) / (na * nb), -1.0, 1.0)
                ang = math.degrees(math.acos(c))
                center_angle_stats[center_sym].append(float(ang))

    out = {}
    for sym, arr in center_angle_stats.items():
        arr = np.array(arr, dtype=float)
        if len(arr) == 0:
            continue
        out[sym] = {
            "mean": float(np.mean(arr)),
            "std": float(np.std(arr)) if len(arr) > 1 else 8.0,
            "median": float(np.median(arr)),
            "count": int(len(arr)),
        }
    return out



def detect_bulk_reference_stats(atoms: Atoms):
    syms = atoms.get_chemical_symbols()
    n = len(atoms)
    if n < 1:
        return None

    is_periodic = bool(np.any(atoms.get_pbc()))
    if is_periodic:
        pdata = _build_periodic_first_shell_data(atoms)
        if pdata is None:
            return None
        neighbor_vectors = pdata["neighbor_vectors"]
        elem_deg = pdata["elem_deg"]
        elem_pair_len = pdata["elem_pair_len"]
        bond_vectors = pdata["bond_vectors"]
    else:
        if n < 2:
            return None
        graph, lengths = _nonperiodic_bulk_stats(atoms)
        if graph is None:
            return None
        neighbor_vectors = defaultdict(list)
        pos = atoms.get_positions()
        elem_deg = defaultdict(list)
        elem_pair_len = defaultdict(list)
        bond_vectors = []
        for i, neigh in enumerate(graph):
            elem_deg[syms[i]].append(len(neigh))
            for j in neigh:
                vec = np.array(pos[j] - pos[i], dtype=float)
                d = float(np.linalg.norm(vec))
                if d < 1e-8:
                    continue
                neighbor_vectors[i].append((j, vec, d))
                bond_vectors.append(np.array(vec, dtype=float))
        for i, j, dij in lengths:
            pair = tuple(sorted((syms[i], syms[j])))
            elem_pair_len[pair].append(float(dij))

    elem_avg_cn = {k: float(np.mean(v)) for k, v in elem_deg.items() if v}
    cn_hist = {k: sorted(int(x) for x in arr) for k, arr in elem_deg.items()}

    pair_avg_len = {}
    pair_len_stats = {}
    for pair, arr in elem_pair_len.items():
        arr_np = np.array(arr, dtype=float)
        pair_avg_len[pair] = float(np.mean(arr_np))
        pair_len_stats[pair] = {
            "mean": float(np.mean(arr_np)),
            "std": float(np.std(arr_np)) if len(arr_np) > 1 else max(0.05, 0.05 * float(np.mean(arr_np))),
            "median": float(np.median(arr_np)),
            "count": int(len(arr_np)),
        }

    center_angle_stats = _extract_angle_stats(syms, neighbor_vectors)
    bulk_kind, bulk_axes, bulk_svals = _estimate_bulk_structure_kind(bond_vectors)

    return {
        "elem_avg_cn": elem_avg_cn,
        "elem_cn_hist": cn_hist,
        "pair_avg_len": pair_avg_len,
        "pair_len_stats": pair_len_stats,
        "center_angle_stats": center_angle_stats,
        "bulk_structure_kind": bulk_kind,
        "bulk_principal_axes": bulk_axes,
        "bulk_principal_svals": bulk_svals,
    }

def _merge_ref_stats(dest, stats, prefer_existing=False):
    if not stats:
        return dest
    for key in ("elem_avg_cn", "elem_cn_hist", "pair_avg_len", "pair_len_stats", "center_angle_stats"):
        if key not in stats:
            continue
        dest.setdefault(key, {})
        for k, v in stats[key].items():
            if prefer_existing and k in dest[key]:
                continue
            dest[key][k] = v
    for key in ("bulk_structure_kind", "bulk_principal_axes", "bulk_principal_svals"):
        if key in stats and (dest.get(key) is None or not prefer_existing):
            dest[key] = stats[key]
    return dest



def get_reference_stats_for_combo(combo_elems):
    combo_name = "-".join(combo_elems)
    ref = {
        "elem_avg_cn": {},
        "elem_cn_hist": {},
        "pair_avg_len": {},
        "pair_len_stats": {},
        "center_angle_stats": {},
        "bulk_structure_kind": None,
        "bulk_principal_axes": None,
        "bulk_principal_svals": None,
        "bulk_seed_atoms": None,
        "bulk_seed_source": None,
        "bulk_guided_active": False,
        "source": "fallback",
    }

    combo_atoms, combo_path = try_read_bulk_ref_file(combo_name, return_path=True)
    if combo_atoms is not None:
        stats = detect_bulk_reference_stats(combo_atoms)
        if stats is not None:
            _merge_ref_stats(ref, stats, prefer_existing=False)
            ref["source"] = f"current_dir:{combo_path.name}"
            ref["bulk_seed_atoms"] = combo_atoms.copy()
            ref["bulk_seed_source"] = f"current_dir:{combo_path}"
            ref["bulk_guided_active"] = True
        else:
            print(f"[WARN] 已读取 bulk 文件但未能提取参考统计: {combo_path}")

    for e in combo_elems:
        atoms_e, path_e = try_read_bulk_ref_file(e, return_path=True)
        source_tag = None
        if atoms_e is not None:
            source_tag = f"current_dir:{path_e.name}"
        else:
            atoms_e = try_build_elemental_bulk(e)
            if atoms_e is not None:
                source_tag = f"elemental_bulk:{e}"
        if atoms_e is None:
            continue
        stats_e = detect_bulk_reference_stats(atoms_e)
        if stats_e is not None:
            _merge_ref_stats(ref, stats_e, prefer_existing=True)
            if ref["source"] == "fallback":
                ref["source"] = source_tag
            if (len(combo_elems) == 1) and (ref["bulk_seed_atoms"] is None):
                ref["bulk_seed_atoms"] = atoms_e.copy()
                ref["bulk_seed_source"] = source_tag
                ref["bulk_guided_active"] = True
        else:
            if path_e is not None:
                print(f"[WARN] 已读取 bulk 文件但未能提取参考统计: {path_e}")

    return ref

def ref_coordination(sym, ref_stats):
    if sym in ref_stats["elem_avg_cn"]:
        return ref_stats["elem_avg_cn"][sym]
    return float(preferred_coordination_fallback(sym))


def ref_bond_length(sym1, sym2, ref_stats):
    pair = tuple(sorted((sym1, sym2)))
    if pair in ref_stats["pair_avg_len"]:
        return ref_stats["pair_avg_len"][pair]
    return fallback_bond_length(sym1, sym2)


def min_allowed_distance(sym1, sym2):
    return MIN_DIST_SCALE * (cov_radius(sym1) + cov_radius(sym2))


def bond_cutoff(sym1, sym2, ref_stats):
    base = ref_bond_length(sym1, sym2, ref_stats)
    max_cut = 2.0 * (cov_radius(sym1) + cov_radius(sym2))
    return min(BOND_SCALE * base, max_cut)


def geometry_is_reasonable(atoms: Atoms):
    syms = atoms.get_chemical_symbols()
    pos = atoms.get_positions()
    n = len(atoms)
    for i in range(n):
        for j in range(i + 1, n):
            dij = np.linalg.norm(pos[i] - pos[j])
            if dij < min_allowed_distance(syms[i], syms[j]):
                return False
    return True


def build_bond_graph(atoms: Atoms, ref_stats):
    syms = atoms.get_chemical_symbols()
    pos = atoms.get_positions()
    n = len(atoms)
    graph = [[] for _ in range(n)]
    bond_lengths = []
    for i in range(n):
        for j in range(i + 1, n):
            dij = np.linalg.norm(pos[i] - pos[j])
            if dij <= bond_cutoff(syms[i], syms[j], ref_stats):
                graph[i].append(j)
                graph[j].append(i)
                bond_lengths.append((i, j, dij))
    return graph, bond_lengths


def coordination_numbers(atoms: Atoms, ref_stats):
    graph, _ = build_bond_graph(atoms, ref_stats)
    return [len(x) for x in graph]


def is_connected_cluster(atoms: Atoms, ref_stats):
    n = len(atoms)
    if n <= 1:
        return True
    graph, _ = build_bond_graph(atoms, ref_stats)
    visited = {0}
    stack = [0]
    while stack:
        i = stack.pop()
        for j in graph[i]:
            if j not in visited:
                visited.add(j)
                stack.append(j)
    return len(visited) == n


def coordination_reference_window(sym, n_atoms, ref_stats):
    """
    对 cluster 的参考配位窗口要考虑有限尺寸效应：
    单个原子的最大可能配位数不能超过 (n_atoms - 1)。
    因此应以 effective_ref = min(bulk_ref_cn, n_atoms - 1) 作为小团簇的目标配位参考，
    避免像 Cu3 这类体系因 bulk 参考配位过高而被错误拒绝。
    """
    bulk_ref_cn = float(ref_coordination(sym, ref_stats))
    effective_ref = min(bulk_ref_cn, float(max(1, n_atoms - 1)))

    if n_atoms <= 3:
        lower = max(0.8, 0.55 * effective_ref)
        soft_lower = max(lower, 0.82 * effective_ref)
    elif n_atoms <= 5:
        lower = max(1.0, 0.60 * effective_ref)
        soft_lower = max(lower, 0.85 * effective_ref)
    else:
        lower = max(1.2, 0.65 * effective_ref)
        soft_lower = max(lower, 0.88 * effective_ref)

    upper = max(effective_ref + 0.8, 1.20 * effective_ref)
    return effective_ref, lower, soft_lower, upper


def coordination_penalty_from_metrics(atoms: Atoms, metrics, ref_stats):
    n_atoms = len(atoms)
    syms_present = sorted(set(atoms.get_chemical_symbols()))
    penalty = 0.0
    details = {}
    for s in syms_present:
        avg_cn = float(metrics["avg_cn_by_elem"].get(s, 0.0))
        ref_cn, lower, soft_lower, upper = coordination_reference_window(s, n_atoms, ref_stats)

        if avg_cn < lower:
            p = 2.0 + 2.5 * (lower - avg_cn) / max(ref_cn, 1e-8)
        elif avg_cn < soft_lower:
            p = 0.45 * (soft_lower - avg_cn) / max(ref_cn, 1e-8)
        elif avg_cn <= ref_cn:
            p = 0.12 * (ref_cn - avg_cn) / max(ref_cn, 1e-8)
        elif avg_cn <= upper:
            p = 0.30 * (avg_cn - ref_cn) / max(ref_cn, 1e-8)
        else:
            p = 0.30 * (upper - ref_cn) / max(ref_cn, 1e-8) + 1.20 * (avg_cn - upper) / max(ref_cn, 1e-8)

        penalty += p
        details[s] = {
            "avg_cn": avg_cn,
            "ref_cn": ref_cn,
            "lower": lower,
            "soft_lower": soft_lower,
            "upper": upper,
            "penalty": p,
        }
    return penalty, details


def local_coordination_distribution_penalty(atoms: Atoms, metrics, ref_stats):
    syms = atoms.get_chemical_symbols()
    deg = list(metrics.get("degrees", []))
    n_atoms = len(atoms)
    penalty = 0.0
    details = {}

    by_elem = defaultdict(list)
    for i, s in enumerate(syms):
        by_elem[s].append(int(deg[i]))

    for s, arr in by_elem.items():
        ref_cn, lower, soft_lower, upper = coordination_reference_window(s, n_atoms, ref_stats)
        arr_sorted = sorted(arr)
        atom_penalties = []
        for d in arr_sorted:
            if d < lower:
                p = 1.8 + 2.2 * (lower - d) / max(ref_cn, 1e-8)
            elif d < soft_lower:
                p = 0.35 * (soft_lower - d) / max(ref_cn, 1e-8)
            elif d <= ref_cn:
                p = 0.10 * (ref_cn - d) / max(ref_cn, 1e-8)
            elif d <= upper:
                p = 0.22 * (d - ref_cn) / max(ref_cn, 1e-8)
            else:
                p = 0.22 * (upper - ref_cn) / max(ref_cn, 1e-8) + 1.05 * (d - upper) / max(ref_cn, 1e-8)
            atom_penalties.append(float(p))
        mean_atom_pen = float(np.mean(atom_penalties)) if atom_penalties else 0.0
        spread_pen = 0.08 * float(np.std(arr_sorted)) if len(arr_sorted) > 1 else 0.0
        penalty += mean_atom_pen + spread_pen
        details[s] = {
            "degrees": arr_sorted,
            "ref_cn": ref_cn,
            "lower": lower,
            "soft_lower": soft_lower,
            "upper": upper,
            "atom_penalty_mean": mean_atom_pen,
            "spread_penalty": spread_pen,
            "total_penalty": mean_atom_pen + spread_pen,
        }
    return penalty, details



def cluster_center_angle_stats(atoms: Atoms, ref_stats):
    syms = atoms.get_chemical_symbols()
    pos = atoms.get_positions()
    graph, _ = build_bond_graph(atoms, ref_stats)
    out = defaultdict(list)
    for i, neigh in enumerate(graph):
        if len(neigh) < 2:
            continue
        for a in range(len(neigh)):
            va = pos[neigh[a]] - pos[i]
            na = np.linalg.norm(va)
            if na < 1e-8:
                continue
            for b in range(a + 1, len(neigh)):
                vb = pos[neigh[b]] - pos[i]
                nb = np.linalg.norm(vb)
                if nb < 1e-8:
                    continue
                c = np.clip(np.dot(va, vb) / (na * nb), -1.0, 1.0)
                out[syms[i]].append(float(math.degrees(math.acos(c))))
    stats = {}
    for s, arr in out.items():
        arr = np.array(arr, dtype=float)
        if len(arr) == 0:
            continue
        stats[s] = {
            "mean": float(np.mean(arr)),
            "std": float(np.std(arr)) if len(arr) > 1 else 8.0,
            "median": float(np.median(arr)),
            "count": int(len(arr)),
        }
    return stats


def bulk_similarity_penalty(atoms: Atoms, metrics, ref_stats):
    if not ref_stats.get("bulk_guided_active", False):
        return 0.0, {}
    n = len(atoms)
    if n < RUNTIME_BULK_GUIDED_MIN_N:
        return 0.0, {}

    syms = atoms.get_chemical_symbols()
    graph, lengths = build_bond_graph(atoms, ref_stats)
    pair_pen = 0.0
    pair_count = 0
    for i, j, dij in lengths:
        pair = tuple(sorted((syms[i], syms[j])))
        pair_stat = ref_stats.get("pair_len_stats", {}).get(pair)
        if pair_stat is None:
            ref_len = ref_stats.get("pair_avg_len", {}).get(pair, fallback_bond_length(*pair))
            std = max(0.06 * ref_len, 0.08)
        else:
            ref_len = pair_stat["mean"]
            std = max(pair_stat["std"], 0.06 * ref_len, 0.08)
        pair_pen += abs(float(dij) - ref_len) / std
        pair_count += 1
    pair_pen = pair_pen / max(pair_count, 1)

    cluster_angles = cluster_center_angle_stats(atoms, ref_stats)
    angle_pen = 0.0
    angle_count = 0
    for s, stat in cluster_angles.items():
        bulk_stat = ref_stats.get("center_angle_stats", {}).get(s)
        if bulk_stat is None:
            continue
        std = max(float(bulk_stat.get("std", 8.0)), 8.0)
        angle_pen += abs(float(stat["mean"]) - float(bulk_stat["mean"])) / std
        angle_count += 1
    angle_pen = angle_pen / max(angle_count, 1)

    geom_pen = 0.0
    bulk_kind = ref_stats.get("bulk_structure_kind")
    geom = classify_cluster_geometry(atoms)
    if bulk_kind == "layered" and n >= BULK_GUIDED_DOMINANT_N:
        if geom == "3d":
            geom_pen += 0.65
        elif geom == "planar":
            geom_pen += 0.12
    elif bulk_kind == "chain" and n >= BULK_GUIDED_DOMINANT_N:
        if geom not in {"linear", "layered"}:
            geom_pen += 0.45
    elif bulk_kind == "3d" and n >= BULK_GUIDED_DOMINANT_N:
        if geom in {"planar", "linear"}:
            geom_pen += 0.45
        elif geom == "layered":
            geom_pen += 0.18

    size_weight = min(1.0, max(0.15, (n - RUNTIME_BULK_GUIDED_MIN_N + 1) / 8.0))
    total = size_weight * (0.85 * pair_pen + 0.55 * angle_pen + geom_pen)

    return float(total), {
        "pair_penalty": float(pair_pen),
        "angle_penalty": float(angle_pen),
        "geometry_penalty": float(geom_pen),
        "size_weight": float(size_weight),
        "bulk_structure_kind": bulk_kind,
    }


def cluster_quality_score(atoms: Atoms, metrics, ref_stats):
    penalty_avg, details_avg = coordination_penalty_from_metrics(atoms, metrics, ref_stats)
    penalty_local, details_local = local_coordination_distribution_penalty(atoms, metrics, ref_stats)
    score = penalty_avg + 1.35 * penalty_local
    bulk_penalty, bulk_details = bulk_similarity_penalty(atoms, metrics, ref_stats)
    score += bulk_penalty
    if not metrics["connected"]:
        score += 100.0
    n = len(atoms)
    min_required_bonds = max(0, n - 1)
    if metrics["total_bonds"] < min_required_bonds:
        score += 10.0 + (min_required_bonds - metrics["total_bonds"])
    return score, details_avg, details_local, bulk_penalty, bulk_details


def cluster_metrics(atoms: Atoms, ref_stats):
    syms = atoms.get_chemical_symbols()
    graph, bond_lengths = build_bond_graph(atoms, ref_stats)
    deg = [len(x) for x in graph]
    connected = is_connected_cluster(atoms, ref_stats)
    nbonds = len(bond_lengths)

    per_elem_deg = defaultdict(list)
    for i, s in enumerate(syms):
        per_elem_deg[s].append(deg[i])

    avg_cn_by_elem = {}
    for s, arr in per_elem_deg.items():
        avg_cn_by_elem[s] = float(np.mean(arr)) if arr else 0.0

    if bond_lengths:
        bl = np.array([x[2] for x in bond_lengths], dtype=float)
        min_bl = float(np.min(bl))
        avg_bl = float(np.mean(bl))
    else:
        min_bl = None
        avg_bl = None

    metrics = {
        "total_bonds": nbonds,
        "avg_cn_by_elem": avg_cn_by_elem,
        "min_bond_length": min_bl,
        "avg_bond_length": avg_bl,
        "connected": connected,
        "degrees": deg,
    }
    qscore, qdetails, qdetails_local, bulk_penalty, bulk_details = cluster_quality_score(atoms, metrics, ref_stats)
    metrics["quality_score"] = float(qscore)
    metrics["coordination_details"] = qdetails
    metrics["local_coordination_details"] = qdetails_local
    metrics["local_coordination_hist_by_elem"] = {k: ",".join(map(str, v["degrees"])) for k, v in qdetails_local.items()}
    metrics["bulk_similarity_penalty"] = float(bulk_penalty)
    metrics["bulk_similarity_details"] = bulk_details
    return metrics




def weak_seed_score(atoms: Atoms, ref_stats):
    metrics = cluster_metrics(atoms, ref_stats)
    score = float(metrics.get("quality_score", 0.0))
    n = len(atoms)
    # 对 seed 阶段的 score 采用更弱惩罚，只需要基本合理即可。
    if not metrics["connected"]:
        score += 20.0
    min_bonds = max(1, n - 3) if n >= 4 else n - 1
    if metrics["total_bonds"] < min_bonds:
        score += 6.0 + (min_bonds - metrics["total_bonds"])
    geom = classify_cluster_geometry(atoms)
    # 轻微偏向非重复的常见几何族，而不是一味偏向 3d。
    if geom in {"planar", "layered", "3d"}:
        score -= 0.15
    return score


def passes_cluster_weak_seed_screening(atoms: Atoms, ref_stats):
    """
    弱筛选：用于 seed 生成阶段兜底。
    只过滤明显不合理的结构，尽量不在这一阶段误杀候选。
    """
    n = len(atoms)
    if not geometry_is_reasonable(atoms):
        return False
    if n <= 2:
        return True

    metrics = cluster_metrics(atoms, ref_stats)
    if not metrics["connected"]:
        return False

    # 只要求存在基本成团，不要求高配位。
    min_bonds = max(1, n - 3) if n >= 4 else n - 1
    if metrics["total_bonds"] < min_bonds:
        return False

    mean_deg = float(np.mean(metrics["degrees"])) if metrics["degrees"] else 0.0
    if n <= 5 and mean_deg < 1.0:
        return False
    if 6 <= n <= 10 and mean_deg < 0.85:
        return False
    if n >= 11 and mean_deg < 0.70:
        return False

    # 仅剔除极端局域配位异常：绝大多数原子都零配位/超高配位的情况。
    for s, info in metrics.get("local_coordination_details", {}).items():
        degs = info["degrees"]
        if not degs:
            return False
        nz = sum(1 for d in degs if d > 0)
        if nz < max(2, int(0.55 * len(degs))):
            return False
        hard_upper = min(len(atoms) - 1, max(info["upper"] + 2.0, 1.8 * info["ref_cn"]))
        if sum(1 for d in degs if d > hard_upper) > max(2, int(0.35 * len(degs))):
            return False

    return True


def passes_cluster_seed_screening(atoms: Atoms, ref_stats):
    """
    seed 阶段使用更宽松的判据：
    1) 仍禁止明显过短键；
    2) 仍要求总体连通；
    3) 对配位窗口与局域配位分布显著放宽，避免中等尺寸 cluster 被过早误杀；
    4) 平面 / 层状 / 立体都尽量保留，后续再依靠质量评分与多样性选择排序。
    """
    n = len(atoms)
    if not geometry_is_reasonable(atoms):
        return False

    if n <= 2:
        return True

    metrics = cluster_metrics(atoms, ref_stats)
    if not metrics["connected"]:
        return False

    # seed 阶段只要求“基本成团”，不要求接近树图的严格下界。
    min_bonds = max(1, n - 2) if n >= 4 else n - 1
    if metrics["total_bonds"] < min_bonds:
        return False

    mean_deg = float(np.mean(metrics["degrees"])) if metrics["degrees"] else 0.0
    if 3 <= n <= 5:
        if mean_deg < 1.15:
            return False
    elif 6 <= n <= 8:
        if mean_deg < 0.80:
            return False
    else:
        if mean_deg < 0.80:
            return False

    # 对平均配位窗口放宽：允许低于正式筛选窗口，但不能离谱。
    for s, info in metrics["coordination_details"].items():
        avg_cn = info["avg_cn"]
        lower = max(0.4, 0.60 * info["lower"])
        upper = max(info["upper"] + 1.2, 1.55 * info["ref_cn"])
        if avg_cn < lower or avg_cn > upper:
            return False

    # 对局域配位分布放宽：允许相当一部分原子略低于窗口，但不能多数都明显异常。
    for s, info in metrics.get("local_coordination_details", {}).items():
        lower = max(0.0, 0.65 * info["lower"])
        upper = max(info["upper"] + 1.5, 1.65 * info["ref_cn"])
        degs = info["degrees"]
        if not degs:
            return False
        too_low = sum(1 for d in degs if d < lower)
        too_high = sum(1 for d in degs if d > upper)
        if too_low > max(3, int(0.70 * len(degs))):
            return False
        if too_high > max(3, int(0.50 * len(degs))):
            return False

    return True


def passes_cluster_screening(atoms: Atoms, ref_stats):
    n = len(atoms)
    if not geometry_is_reasonable(atoms):
        return False

    if n <= 2:
        return True

    metrics = cluster_metrics(atoms, ref_stats)
    if not metrics["connected"]:
        return False

    if metrics["total_bonds"] < n - 1:
        return False

    if 3 <= n <= 5 and np.mean(metrics["degrees"]) < 1.6:
        return False

    # 正式引入：配位数尽量接近 bulk，但允许 cluster 因断键而略低。
    # 对明显低于允许下限的结构剔除；对只是略低于 bulk 的结构保留，并在 quality_score 中轻度惩罚。
    for s, info in metrics["coordination_details"].items():
        avg_cn = info["avg_cn"]
        lower = info["lower"]
        upper = info["upper"]
        if avg_cn < lower or avg_cn > upper:
            return False

    for s, info in metrics.get("local_coordination_details", {}).items():
        lower = info["lower"]
        upper = info["upper"]
        degs = info["degrees"]
        if not degs:
            return False
        too_low = sum(1 for d in degs if d < lower)
        too_high = sum(1 for d in degs if d > upper)
        if too_low > max(1, int(0.35 * len(degs))):
            return False
        if too_high > max(1, int(0.25 * len(degs))):
            return False

    return True


# =========================================================
# 拓扑去重
# =========================================================
def bond_length_signature_by_pairtype(atoms, ref_stats, decimals=2):
    syms = atoms.get_chemical_symbols()
    _, lengths = build_bond_graph(atoms, ref_stats)

    buckets = defaultdict(list)
    for i, j, dij in lengths:
        pair = tuple(sorted((syms[i], syms[j])))
        buckets[pair].append(round(float(dij), decimals))

    items = []
    for pair in sorted(buckets):
        items.append((pair, tuple(sorted(buckets[pair]))))
    return tuple(items)


def adjacency_signature(atoms, ref_stats):
    syms = atoms.get_chemical_symbols()
    graph, _ = build_bond_graph(atoms, ref_stats)
    edges = []
    for i in range(len(atoms)):
        for j in graph[i]:
            if i < j:
                edges.append((min(syms[i], syms[j]), max(syms[i], syms[j]), i, j))
    degree_seq = tuple(sorted(len(x) for x in graph))
    edge_labels = tuple(sorted((a, b) for a, b, _, _ in edges))
    return degree_seq, edge_labels


def pairwise_distance_signature(atoms, decimals=2):
    pos = atoms.get_positions()
    n = len(atoms)
    dists = []
    for i in range(n):
        for j in range(i + 1, n):
            dists.append(round(float(np.linalg.norm(pos[i] - pos[j])), decimals))
    return tuple(sorted(dists))


def sorted_pairwise_distances(atoms):
    pos = atoms.get_positions()
    n = len(atoms)
    dists = []
    for i in range(n):
        for j in range(i + 1, n):
            dists.append(float(np.linalg.norm(pos[i] - pos[j])))
    return np.array(sorted(dists), dtype=float)


def wl_graph_signature(atoms, ref_stats, n_iter=WL_ITERS):
    syms = atoms.get_chemical_symbols()
    graph, _ = build_bond_graph(atoms, ref_stats)
    deg = [len(x) for x in graph]

    labels = [f"{syms[i]}|{deg[i]}" for i in range(len(atoms))]
    for _ in range(n_iter):
        new_labels = []
        for i in range(len(atoms)):
            neigh = sorted(labels[j] for j in graph[i])
            new_labels.append(f"{labels[i]}::{'/'.join(neigh)}")
        uniq = {lab: idx for idx, lab in enumerate(sorted(set(new_labels)))}
        labels = [str(uniq[x]) for x in new_labels]
    return tuple(sorted(labels))


def local_coordination_environment_signature(atoms, ref_stats):
    syms = atoms.get_chemical_symbols()
    graph, _ = build_bond_graph(atoms, ref_stats)
    deg = [len(x) for x in graph]

    rows = []
    for i in range(len(atoms)):
        neigh_syms = sorted(syms[j] for j in graph[i])
        neigh_deg = sorted(deg[j] for j in graph[i])
        rows.append((syms[i], deg[i], tuple(neigh_syms), tuple(neigh_deg)))
    return tuple(sorted(rows))


def coulomb_like_eigenspectrum(atoms):
    pos = atoms.get_positions()
    syms = atoms.get_chemical_symbols()
    Z = np.array([atomic_numbers[s] for s in syms], dtype=float)
    n = len(atoms)
    M = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            if i == j:
                M[i, i] = 0.5 * Z[i] ** 2.4
            else:
                rij = np.linalg.norm(pos[i] - pos[j])
                rij = max(rij, 1e-6)
                M[i, j] = Z[i] * Z[j] / rij
    eig = np.linalg.eigvalsh(M)
    return np.array(sorted(eig), dtype=float)


def pymatgen_molecule_equal(atoms1, atoms2, tol=PYMATGEN_MOLECULE_TOL):
    if not HAS_PYMATGEN:
        return False
    try:
        mol1 = Molecule(atoms1.get_chemical_symbols(), atoms1.get_positions())
        mol2 = Molecule(atoms2.get_chemical_symbols(), atoms2.get_positions())
        matcher = MoleculeMatcher(tolerance=tol)
        return bool(matcher.fit(mol1, mol2))
    except Exception:
        return False


def signatures_close(sig1, sig2, tol):
    if len(sig1) != len(sig2):
        return False
    if len(sig1) == 0:
        return True
    return float(np.sqrt(np.mean((sig1 - sig2) ** 2))) < tol


def classify_cluster_geometry(atoms: Atoms):
    pos = atoms.get_positions().copy()
    pos -= pos.mean(axis=0)
    if len(pos) <= 2:
        return "linear"
    _, s, _ = np.linalg.svd(pos, full_matrices=False)
    s = np.sort(s)[::-1]
    if s[0] < 1e-8:
        return "point"
    r21 = s[1] / max(s[0], 1e-8)
    r32 = s[2] / max(s[1], 1e-8) if len(s) >= 3 and s[1] > 1e-8 else 0.0
    if r21 < 0.18:
        return "linear"
    if r32 < 0.12:
        return "planar"
    if r32 < 0.35:
        return "layered"
    return "3d"


def seed_signature(atoms: Atoms, ref_stats):
    return (
        tuple(sorted(atoms.get_chemical_symbols())),
        adjacency_signature(atoms, ref_stats),
        classify_cluster_geometry(atoms),
        tuple(np.round(sorted_pairwise_distances(atoms), 2)),
    )


def seed_records_are_duplicate(item1, item2):
    if len(item1["atoms"]) != len(item2["atoms"]):
        return False
    if item1["formula"] != item2["formula"]:
        return False
    n = len(item1["atoms"])
    if item1["adj_sig"] != item2["adj_sig"]:
        return False
    if item1["geometry_class"] != item2["geometry_class"]:
        return False
    if signatures_close(item1["pairwise_dists"], item2["pairwise_dists"], SEED_PAIRWISE_DIST_TOL):
        return True
    return False


def structures_are_duplicate(item1, item2):
    if len(item1["atoms"]) != len(item2["atoms"]):
        return False
    if item1["formula"] != item2["formula"]:
        return False

    n = len(item1["atoms"])

    # 修复要点：
    # 1) 小体系不再调用 pymatgen MoleculeMatcher，避免 n=3 附近出现明显卡慢；
    # 2) 中等体系也尽量只用拓扑/配位/距离谱与 Coulomb-like 特征判断；
    # 3) 这样既避免重匹配慢路径，也避免 n>3 时出现类似问题。

    if n <= 3:
        if item1["adj_sig"] != item2["adj_sig"]:
            return False
        return signatures_close(
            item1["pairwise_dists"],
            item2["pairwise_dists"],
            SMALL_CLUSTER_RMSD_TOL
        )

    if n <= 6:
        if item1["adj_sig"] != item2["adj_sig"]:
            return False
        if item1["coord_env_sig"] != item2["coord_env_sig"]:
            return False
        if item1["geometry_class"] != item2["geometry_class"]:
            return False
        return signatures_close(
            item1["pairwise_dists"],
            item2["pairwise_dists"],
            GENERAL_PAIRWISE_DIST_TOL
        )

    if n <= 12:
        if item1["wl_sig"] != item2["wl_sig"]:
            return False
        if item1["coord_env_sig"] != item2["coord_env_sig"]:
            return False
        if item1["geometry_class"] != item2["geometry_class"]:
            return False
        if signatures_close(item1["pairwise_dists"], item2["pairwise_dists"], MEDIUM_PAIRWISE_DIST_TOL):
            return True
        return signatures_close(item1["cm_sig"], item2["cm_sig"], CM_SIG_RMSD_TOL)

    if item1["wl_sig"] != item2["wl_sig"]:
        return False
    if item1["coord_env_sig"] != item2["coord_env_sig"]:
        return False
    if item1["bond_len_sig"] != item2["bond_len_sig"]:
        return False
    if item1["geometry_class"] != item2["geometry_class"]:
        return False
    if signatures_close(item1["pairwise_dists"], item2["pairwise_dists"], LARGE_PAIRWISE_DIST_TOL):
        return True
    return signatures_close(item1["cm_sig"], item2["cm_sig"], CM_SIG_RMSD_TOL)

    # 2) 4<=n<=6：要求成键图、局域配位环境、几何类别一致；
    #    对轻微键长/键角畸变更宽容，视作重复。
    if n <= 6:
        if item1["adj_sig"] != item2["adj_sig"]:
            return False
        if item1["coord_env_sig"] != item2["coord_env_sig"]:
            return False
        if item1["geometry_class"] != item2["geometry_class"]:
            return False
        if signatures_close(item1["pairwise_dists"], item2["pairwise_dists"], GENERAL_PAIRWISE_DIST_TOL):
            return True
        return pymatgen_molecule_equal(item1["atoms"], item2["atoms"], tol=PYMATGEN_MOLECULE_TOL)

    # 3) 7<=n<=12：同一拓扑 + 同一局域配位模式 + 同类几何（平面/层状/三维），
    #    若整体距离谱接近，则视作同一低能谷内的重复结构。
    if n <= 12:
        if item1["wl_sig"] != item2["wl_sig"]:
            return False
        if item1["coord_env_sig"] != item2["coord_env_sig"]:
            return False
        if item1["geometry_class"] != item2["geometry_class"]:
            return False
        if signatures_close(item1["pairwise_dists"], item2["pairwise_dists"], MEDIUM_PAIRWISE_DIST_TOL):
            return True
        if signatures_close(item1["cm_sig"], item2["cm_sig"], CM_SIG_RMSD_TOL):
            return True
        return pymatgen_molecule_equal(item1["atoms"], item2["atoms"], tol=PYMATGEN_MOLECULE_TOL)

    # 4) n>12：更依赖拓扑、配位与成键统计，允许更小的局部畸变。
    if item1["wl_sig"] != item2["wl_sig"]:
        return False
    if item1["coord_env_sig"] != item2["coord_env_sig"]:
        return False
    if item1["bond_len_sig"] != item2["bond_len_sig"]:
        return False
    if item1["geometry_class"] != item2["geometry_class"]:
        return False
    if signatures_close(item1["pairwise_dists"], item2["pairwise_dists"], LARGE_PAIRWISE_DIST_TOL):
        return True
    if signatures_close(item1["cm_sig"], item2["cm_sig"], CM_SIG_RMSD_TOL):
        return True
    return pymatgen_molecule_equal(item1["atoms"], item2["atoms"], tol=PYMATGEN_MOLECULE_TOL)


# =========================================================
# GenericPairMorse
# =========================================================
class GenericPairMorse(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self, ref_stats, cutoff=8.0, **kwargs):
        super().__init__(**kwargs)
        self.cutoff = cutoff
        self.ref_stats = ref_stats

    def calculate(self, atoms=None, properties=("energy", "forces"), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)

        pos = atoms.get_positions()
        syms = atoms.get_chemical_symbols()
        n = len(atoms)

        E = 0.0
        F = np.zeros((n, 3), dtype=float)

        for i in range(n):
            for j in range(i + 1, n):
                rij_vec = pos[j] - pos[i]
                rij = np.linalg.norm(rij_vec)
                if rij > self.cutoff or rij < 1e-12:
                    continue

                D, alpha, r0 = self.get_pair_params(syms[i], syms[j])

                x = rij - r0
                exp1 = math.exp(-alpha * x)
                exp2 = exp1 * exp1

                eij = D * (exp2 - 2.0 * exp1)
                E += eij

                dEdr = 2.0 * D * alpha * (exp1 - exp2)
                fij = -dEdr * rij_vec / rij

                F[i] += fij
                F[j] -= fij

        self.results["energy"] = E
        self.results["forces"] = F

    def get_pair_params(self, s1, s2):
        r0 = ref_bond_length(s1, s2, self.ref_stats)
        m1 = is_metal_like(s1)
        m2 = is_metal_like(s2)
        same = (s1 == s2)

        if m1 and m2:
            D = 0.9 if same else 0.8
            alpha = 1.6 / max(r0, 1e-3)
        elif (not m1) and (not m2):
            D = 0.8 if same else 0.75
            alpha = 2.2 / max(r0, 1e-3)
        else:
            D = 0.75
            alpha = 1.9 / max(r0, 1e-3)

        return D, alpha, r0


# =========================================================
# cheap potential 自动切换
# =========================================================
@lru_cache(maxsize=256)
def supports_emt(symbols):
    """
    安全测试 EMT 是否支持该元素组合。
    不能把所有原子放在同一位置，否则会出现 r=0 的数值警告。
    """
    try:
        n = len(symbols)
        pos = np.zeros((n, 3), dtype=float)
        for i in range(n):
            pos[i, 0] = 2.5 * i
        atoms = Atoms(symbols=list(symbols), positions=pos)
        atoms.calc = EMT()
        _ = atoms.get_potential_energy()
        return True
    except Exception:
        return False


def all_same(lst):
    return all(x == lst[0] for x in lst)


def attach_cheap_calculator(atoms: Atoms, ref_stats):
    syms = atoms.get_chemical_symbols()

    if all_same(syms):
        elem = syms[0]
        if elem in EAM_POTENTIAL_MAP and Path(EAM_POTENTIAL_MAP[elem]).is_file():
            try:
                atoms.calc = EAM(potential=EAM_POTENTIAL_MAP[elem])
                _ = atoms.get_potential_energy()
                return "EAM"
            except Exception:
                pass

    if supports_emt(tuple(syms)):
        atoms.calc = EMT()
        return "EMT"

    atoms.calc = GenericPairMorse(ref_stats=ref_stats)
    return "GenericPairMorse"


def evaluate_single_point(atoms: Atoms, ref_stats):
    atoms = atoms.copy()
    calc_name = attach_cheap_calculator(atoms, ref_stats)
    try:
        e = float(atoms.get_potential_energy())
        return True, atoms, e, calc_name
    except Exception:
        return False, atoms, None, calc_name


def pre_relax_fast(atoms: Atoms, ref_stats):
    atoms = atoms.copy()
    calc_name = attach_cheap_calculator(atoms, ref_stats)
    try:
        if len(atoms) <= 3:
            e = float(atoms.get_potential_energy())
            return True, atoms, e, calc_name
        dyn = MDMin(atoms, logfile=None)
        dyn.run(fmax=PREOPT_FMAX, steps=PREOPT_STEPS)
        e = float(atoms.get_potential_energy())
        return True, atoms, e, calc_name
    except Exception:
        return False, atoms, None, calc_name



def refine_relax_balanced(atoms: Atoms, ref_stats):
    atoms = atoms.copy()
    calc_name = attach_cheap_calculator(atoms, ref_stats)
    n = len(atoms)
    try:
        if n < REFINE_MIN_N:
            e = float(atoms.get_potential_energy())
            return True, atoms, e, calc_name
        if n <= 8:
            fmax = REFINE_FMAX_SMALL
            steps = REFINE_STEPS_SMALL
        elif n <= 14:
            fmax = REFINE_FMAX_MEDIUM
            steps = REFINE_STEPS_MEDIUM
        else:
            fmax = REFINE_FMAX_LARGE
            steps = REFINE_STEPS_LARGE
        dyn = LBFGS(atoms, logfile=None)
        dyn.run(fmax=fmax, steps=steps)
        e = float(atoms.get_potential_energy())
        return True, atoms, e, calc_name
    except Exception:
        return False, atoms, None, calc_name


# =========================================================
# 三维结构生成
# =========================================================
def make_single_atom(symbol):
    return center_atoms(Atoms(symbols=[symbol], positions=[[0.0, 0.0, 0.0]]))


def make_diatomic(symbols, ref_stats):
    d = ref_bond_length(symbols[0], symbols[1], ref_stats)
    pos = np.array([
        [-0.5 * d, 0.0, 0.0],
        [ 0.5 * d, 0.0, 0.0]
    ], dtype=float)
    return center_atoms(Atoms(symbols=symbols, positions=pos))


def make_trigonal_seed(symbols, ref_stats):
    n = len(symbols)
    if n < 3:
        return make_diatomic(symbols, ref_stats)

    d01 = ref_bond_length(symbols[0], symbols[1], ref_stats)
    d12 = ref_bond_length(symbols[1], symbols[2], ref_stats)
    d20 = ref_bond_length(symbols[2], symbols[0], ref_stats)
    d = np.mean([d01, d12, d20])

    pos = np.array([
        [0.0, 0.0, 0.0],
        [d, 0.0, 0.0],
        [0.5*d, math.sqrt(3)/2*d, 0.0]
    ], dtype=float)

    if n > 3:
        extra = []
        scale = max(1.0, 0.9*d)
        for k in range(n - 3):
            direction = np.random.normal(size=3)
            direction /= np.linalg.norm(direction)
            extra.append(pos.mean(axis=0) + direction * np.random.uniform(0.8*scale, 1.4*scale))
        pos = np.vstack([pos, np.array(extra)])

    return center_atoms(Atoms(symbols=symbols, positions=pos[:n]))


def make_tetrahedral_seed(symbols, ref_stats):
    n = len(symbols)
    d = np.mean([ref_bond_length(symbols[i], symbols[min(i+1, len(symbols)-1)], ref_stats)
                 for i in range(min(len(symbols)-1, 3))]) if n > 1 else 1.5
    a = d / math.sqrt(8/3)

    base = np.array([
        [ a,  a,  a],
        [-a, -a,  a],
        [-a,  a, -a],
        [ a, -a, -a],
    ], dtype=float)

    pos = []
    while len(pos) < n:
        pos.extend(base.tolist())
    pos = np.array(pos[:n], dtype=float)
    return center_atoms(Atoms(symbols=symbols, positions=pos))


def make_trigonal_bipyramidal_seed(symbols, ref_stats):
    n = len(symbols)
    scale = np.mean([cov_radius(s) for s in symbols]) * 1.6
    base = np.array([
        [ 0.0,  0.0,  1.5],
        [ 0.0,  0.0, -1.5],
        [ 1.4,  0.0,  0.0],
        [-0.7,  1.2,  0.0],
        [-0.7, -1.2,  0.0],
    ]) * scale

    pos = []
    while len(pos) < n:
        pos.extend(base.tolist())
    return center_atoms(Atoms(symbols=symbols, positions=np.array(pos[:n])))


def make_octahedral_seed(symbols, ref_stats):
    n = len(symbols)
    scale = np.mean([cov_radius(s) for s in symbols]) * 1.5
    base = np.array([
        [ 1, 0, 0], [-1, 0, 0],
        [ 0, 1, 0], [ 0,-1, 0],
        [ 0, 0, 1], [ 0, 0,-1],
    ]) * scale
    pos = []
    while len(pos) < n:
        pos.extend(base.tolist())
    return center_atoms(Atoms(symbols=symbols, positions=np.array(pos[:n])))


def make_compact_random_3d_seed(symbols, ref_stats):
    n = len(symbols)
    avg = np.mean([cov_radius(s) for s in symbols])
    radius = max(1.5, 1.3 * avg * n ** (1 / 3))
    pts = []
    while len(pts) < n:
        p = np.random.uniform(-radius, radius, size=3)
        if np.linalg.norm(p) <= radius:
            pts.append(p)
    return center_atoms(Atoms(symbols=symbols, positions=np.array(pts)))


def make_planar_ring_seed(symbols, ref_stats):
    n = len(symbols)
    avg = np.mean([cov_radius(s) for s in symbols])
    radius = max(1.2, 0.75 * avg * max(3, n))
    pos = []
    for i in range(n):
        ang = 2.0 * math.pi * i / n
        z = 0.03 * avg * np.random.randn()
        pos.append([radius * math.cos(ang), radius * math.sin(ang), z])
    return center_atoms(Atoms(symbols=symbols, positions=np.array(pos, dtype=float)))


def make_planar_compact_seed(symbols, ref_stats):
    n = len(symbols)
    avg = np.mean([cov_radius(s) for s in symbols])
    side = max(1.4, 1.6 * avg * math.sqrt(max(1, n)))
    pts = []
    while len(pts) < n:
        p = np.array([
            np.random.uniform(-side, side),
            np.random.uniform(-side, side),
            np.random.normal(scale=0.04 * avg)
        ])
        pts.append(p)
    return center_atoms(Atoms(symbols=symbols, positions=np.array(pts, dtype=float)))


def make_layered_seed(symbols, ref_stats):
    n = len(symbols)
    avg = np.mean([cov_radius(s) for s in symbols])
    dz = max(1.2, 1.25 * avg)
    n1 = (n + 1) // 2
    n2 = n - n1
    pos = []
    r1 = max(1.3, 0.70 * avg * max(3, n1))
    r2 = max(1.3, 0.70 * avg * max(3, max(1, n2)))
    for i in range(n1):
        ang = 2.0 * math.pi * i / max(1, n1)
        pos.append([r1 * math.cos(ang), r1 * math.sin(ang), -0.5 * dz])
    for i in range(n2):
        ang = 2.0 * math.pi * (i + 0.5) / max(1, n2)
        pos.append([0.85 * r2 * math.cos(ang), 0.85 * r2 * math.sin(ang), 0.5 * dz])
    return center_atoms(Atoms(symbols=symbols, positions=np.array(pos, dtype=float)))


def make_bond_aware_growth_cluster(symbols, ref_stats):
    """
    三维 bond-aware growth：
    从 2~3 个原子 seed 开始，后续优先向有剩余配位的原子附近三维生长。
    """
    n = len(symbols)
    if n == 1:
        return make_single_atom(symbols[0])
    if n == 2:
        return make_diatomic(symbols, ref_stats)

    # 前三个原子先形成一个紧凑 seed
    seed = make_trigonal_seed(symbols[:3], ref_stats)
    coords = list(seed.get_positions())
    current_syms = list(symbols[:3])

    for idx in range(3, n):
        new_sym = symbols[idx]
        tmp_atoms = Atoms(symbols=current_syms, positions=np.array(coords))
        cur_deg = coordination_numbers(center_atoms(tmp_atoms), ref_stats)

        anchors = list(range(len(coords)))
        random.shuffle(anchors)
        anchors = sorted(
            anchors,
            key=lambda i: ref_coordination(current_syms[i], ref_stats) - cur_deg[i],
            reverse=True
        )

        best_pos = None
        best_score = None

        for anchor in anchors:
            anchor_sym = current_syms[anchor]
            d0 = ref_bond_length(anchor_sym, new_sym, ref_stats)

            for _ in range(120):
                direction = np.random.normal(size=3)
                direction /= np.linalg.norm(direction)
                pos_try = coords[anchor] + direction * np.random.normal(loc=d0, scale=0.06 * d0)

                clash = False
                bond_like = 0
                score = 0.0

                for j, pj in enumerate(coords):
                    dij = np.linalg.norm(pos_try - pj)
                    dmin = min_allowed_distance(new_sym, current_syms[j])
                    dtarget = ref_bond_length(new_sym, current_syms[j], ref_stats)

                    if dij < dmin:
                        clash = True
                        break

                    if dij <= bond_cutoff(new_sym, current_syms[j], ref_stats):
                        bond_like += 1
                        score += abs(dij - dtarget)

                if clash:
                    continue

                # 鼓励形成 1~3 个局域键，而不是完全孤立
                if bond_like == 0:
                    score += 40.0
                target_cn = ref_coordination(new_sym, ref_stats)
                score += 0.7 * abs(bond_like - min(3, target_cn))

                if (best_score is None) or (score < best_score):
                    best_score = score
                    best_pos = pos_try

        if best_pos is None:
            direction = np.random.normal(size=3)
            direction /= np.linalg.norm(direction)
            d0 = ref_bond_length(current_syms[-1], new_sym, ref_stats)
            best_pos = coords[-1] + direction * d0

        coords.append(best_pos)
        current_syms.append(new_sym)

    return center_atoms(Atoms(symbols=symbols, positions=np.array(coords)))





def _bulk_axis(ref_stats, which="normal"):
    axes = ref_stats.get("bulk_principal_axes")
    if not axes:
        return np.array([0.0, 0.0, 1.0], dtype=float)
    arr = np.array(axes, dtype=float)
    if arr.shape != (3, 3):
        return np.array([0.0, 0.0, 1.0], dtype=float)
    if which == "chain":
        v = arr[0]
    elif which == "normal":
        v = arr[2]
    else:
        v = arr[1]
    n = np.linalg.norm(v)
    if n < 1e-8:
        return np.array([0.0, 0.0, 1.0], dtype=float)
    return v / n


def _build_bulk_supercell_for_target(bulk_atoms: Atoms, target_n: int, ref_stats):
    if bulk_atoms is None or len(bulk_atoms) == 0:
        return None
    base_n = len(bulk_atoms)
    required = max(BULK_FRAGMENT_POOL_MIN, BULK_FRAGMENT_POOL_FACTOR * target_n)
    rep = 1
    while base_n * (rep ** 3) < required:
        rep += 1
        if rep > 5:
            break
    kind = ref_stats.get("bulk_structure_kind") or "3d"
    if kind == "layered":
        reps = (max(2, rep), max(2, rep), max(1, rep - 1))
    elif kind == "chain":
        reps = (max(2, rep + 1), max(1, rep - 1), max(1, rep - 1))
    else:
        reps = (max(2, rep), max(2, rep), max(2, rep))
    try:
        sup = bulk_atoms.repeat(reps)
        sup.set_pbc([False, False, False])
        return center_atoms(sup)
    except Exception:
        return None


def _select_indices_by_mode(super_atoms: Atoms, target_symbols, ref_stats, mode="compact"):
    syms = super_atoms.get_chemical_symbols()
    pos = super_atoms.get_positions()
    n = len(super_atoms)
    required = defaultdict(int)
    for s in target_symbols:
        required[s] += 1

    majority_sym = max(required.items(), key=lambda kv: kv[1])[0]
    center_candidates = [i for i, s in enumerate(syms) if s == majority_sym]
    if not center_candidates:
        center_candidates = list(range(n))
    center_idx = random.choice(center_candidates)
    center = pos[center_idx].copy()

    if mode in {"slab", "layered", "surface"}:
        axis = _bulk_axis(ref_stats, "normal")
    elif mode in {"line", "chain"}:
        axis = _bulk_axis(ref_stats, "chain")
    else:
        axis = _bulk_axis(ref_stats, "normal")

    def score_of(idx):
        vec = pos[idx] - center
        par = float(np.dot(vec, axis))
        perp = float(np.linalg.norm(vec - par * axis))
        rad = float(np.linalg.norm(vec))
        if mode == "compact":
            return (rad, abs(par), perp)
        if mode in {"surface", "slab", "layered"}:
            return (abs(par), 0.20 * perp + 0.10 * rad, rad)
        if mode in {"line", "chain"}:
            return (perp, 0.15 * abs(par) + 0.05 * rad, rad)
        if mode == "shell":
            r0 = max(1.0, np.median([np.linalg.norm(p - center) for p in pos]))
            return (abs(rad - 0.55 * r0), 0.15 * abs(par), rad)
        return (rad, abs(par), perp)

    order = sorted(range(n), key=score_of)
    picked = []
    remain = dict(required)

    for idx in order:
        s = syms[idx]
        if remain.get(s, 0) <= 0:
            continue
        picked.append(idx)
        remain[s] -= 1
        if sum(remain.values()) == 0:
            break

    if sum(remain.values()) != 0:
        return None

    return picked


def make_bulk_guided_fragment_seed(symbols, ref_stats, mode="compact"):
    bulk_atoms = ref_stats.get("bulk_seed_atoms")
    if bulk_atoms is None:
        return None
    super_atoms = _build_bulk_supercell_for_target(bulk_atoms, len(symbols), ref_stats)
    if super_atoms is None:
        return None
    picked = _select_indices_by_mode(super_atoms, symbols, ref_stats, mode=mode)
    if not picked:
        return None

    sub = super_atoms[picked]
    # 保持选出的空间局域片段，但按目标化学式重新分配元素标签。
    # 为尽量保留 bulk-like 排布，对选出原子先按距离中心排序，再映射 target symbols。
    pos = sub.get_positions().copy()
    pos -= pos.mean(axis=0)
    order = np.argsort(np.linalg.norm(pos, axis=1))
    target_syms = list(symbols)
    target_syms_sorted = []
    remain = defaultdict(int)
    for s in target_syms:
        remain[s] += 1
    picked_syms = sub.get_chemical_symbols()
    mapped = [None] * len(symbols)

    # 优先保持与原片段相同的元素；不够时再用剩余元素补。
    remain_target = defaultdict(int)
    for s in target_syms:
        remain_target[s] += 1
    for idx in order:
        orig = picked_syms[idx]
        if remain_target.get(orig, 0) > 0:
            mapped[idx] = orig
            remain_target[orig] -= 1
    leftover = []
    for s, c in remain_target.items():
        leftover.extend([s] * c)
    it = iter(leftover)
    for idx in order:
        if mapped[idx] is None:
            mapped[idx] = next(it)

    at = Atoms(symbols=mapped, positions=sub.get_positions().copy())
    at = center_atoms(at)
    if mode in {"surface", "slab", "layered"}:
        at = add_small_random_displacements(at, sigma=0.05)
    elif mode in {"line", "chain"}:
        at = add_small_random_displacements(at, sigma=0.04)
    else:
        at = add_small_random_displacements(at, sigma=0.03)
    return center_atoms(at)


def bulk_guided_seed_modes(ref_stats, total_n):
    if not ref_stats.get("bulk_guided_active", False):
        return []
    kind = ref_stats.get("bulk_structure_kind") or "3d"
    if total_n < RUNTIME_BULK_GUIDED_MIN_N:
        return []
    if kind == "layered":
        return ["compact", "layered", "surface", "slab"]
    if kind == "chain":
        return ["compact", "line", "chain"]
    if total_n >= BULK_GUIDED_DOMINANT_N:
        return ["compact", "surface", "shell"]
    return ["compact", "surface"]


def generate_seed_candidates_for_formula(elements, counts, ref_stats):
    total_n = sum(counts)
    formula = build_formula_label(elements, counts)

    if total_n == 1:
        return [make_single_atom(elements[0])]

    if total_n == 2:
        syms = []
        for e, c in zip(elements, counts):
            syms.extend([e] * c)
        return [make_diatomic(syms, ref_stats)]

    syms = []
    for e, c in zip(elements, counts):
        syms.extend([e] * c)

    candidates = []

    # 通用模板：始终保留平面 / 层状 / 立体 / 链式 / 环式多样性
    candidates.append(make_bond_aware_growth_cluster(syms, ref_stats))
    candidates.append(make_planar_compact_seed(syms, ref_stats))
    candidates.append(make_layered_seed(syms, ref_stats))
    candidates.append(make_zigzag_cluster(syms, ref_stats))
    if total_n >= 3:
        candidates.append(make_trigonal_seed(syms, ref_stats))
        candidates.append(make_planar_ring_seed(syms, ref_stats))
    if total_n >= 4:
        candidates.append(make_tetrahedral_seed(syms, ref_stats))
        candidates.append(make_compact_random_3d_seed(syms, ref_stats))
    if total_n >= 5:
        candidates.append(make_trigonal_bipyramidal_seed(syms, ref_stats))
    if total_n >= 6:
        candidates.append(make_octahedral_seed(syms, ref_stats))

    # bulk-guided 模板：当当前目录下存在真实 POSCAR 且原子数较大时，引入 bulk-like 片段
    if ref_stats.get("bulk_guided_active", False) and total_n >= RUNTIME_BULK_GUIDED_MIN_N:
        for mode in bulk_guided_seed_modes(ref_stats, total_n):
            try:
                b = make_bulk_guided_fragment_seed(syms, ref_stats, mode=mode)
                if b is not None:
                    candidates.append(b)
                    # 对 bulk-like 片段做少量扰动复制，增加表面截断 / 局域畸变多样性
                    for _ in range(2 if total_n >= BULK_GUIDED_DOMINANT_N else 1):
                        bb = apply_random_rotation(b)
                        bb = add_small_random_displacements(bb, sigma=0.04 if mode == "compact" else 0.06)
                        candidates.append(center_atoms(bb))
            except Exception:
                pass

    base_more = list(candidates)

    if total_n <= 3:
        target_initial = ULTRAFAST_TINY_INITIAL
    elif total_n <= 5:
        target_initial = ULTRAFAST_SMALL_INITIAL
    elif total_n <= 8:
        target_initial = ULTRAFAST_MEDIUM_INITIAL
    else:
        target_initial = MAX_INITIAL_PER_FORMULA

    if ref_stats.get("bulk_guided_active", False) and total_n >= RUNTIME_BULK_GUIDED_MIN_N:
        target_initial = int(max(target_initial, BULK_GUIDED_TARGET_FACTOR * target_initial + BULK_GUIDED_EXTRA_INITIAL))

    raw_target = max(RAW_POOL_MIN, RAW_POOL_FACTOR * target_initial)

    strict_filtered = []
    weak_filtered = []

    for a in candidates:
        aa = center_atoms(a)
        if passes_cluster_seed_screening(aa, ref_stats):
            strict_filtered.append(aa)
        elif passes_cluster_weak_seed_screening(aa, ref_stats):
            weak_filtered.append(aa)

    attempts = 0
    max_attempts = max(
        SEED_GENERATION_MIN_MAX_ATTEMPTS,
        SEED_GENERATION_MAX_ATTEMPTS_FACTOR * target_initial
    )

    bulk_modes = bulk_guided_seed_modes(ref_stats, total_n)

    while (len(strict_filtered) < target_initial or len(weak_filtered) < raw_target) and attempts < max_attempts:
        attempts += 1

        if bulk_modes and (attempts % 5 == 0):
            mode = bulk_modes[(attempts // 5) % len(bulk_modes)]
            b = make_bulk_guided_fragment_seed(syms, ref_stats, mode=mode)
            if b is None:
                b = random.choice(base_more).copy()
        else:
            mode = attempts % 6
            if mode == 0:
                b = make_compact_random_3d_seed(syms, ref_stats)
            elif mode == 1:
                b = make_planar_compact_seed(syms, ref_stats)
            elif mode == 2:
                b = make_layered_seed(syms, ref_stats)
            elif mode == 3 and total_n >= 3:
                b = make_zigzag_cluster(syms, ref_stats)
            else:
                b = random.choice(base_more).copy()

        b = apply_random_rotation(b)

        sigma = MUTATION_RATTLE_SIGMA
        if total_n >= 10:
            sigma = 0.16
        elif total_n >= 8:
            sigma = 0.14
        elif total_n >= 5:
            sigma = 0.12
        b = add_small_random_displacements(b, sigma=sigma)

        scale_lo, scale_hi = MUTATION_SCALE_RANGE
        if total_n >= 10:
            scale_lo, scale_hi = 0.92, 1.08
        elif total_n >= 6:
            scale_lo, scale_hi = 0.94, 1.06
        elif total_n >= 4:
            scale_lo, scale_hi = 0.95, 1.05
        scale = np.random.uniform(scale_lo, scale_hi)

        pos = b.get_positions()
        com = pos.mean(axis=0)
        pos = (pos - com) * scale + com
        b.set_positions(pos)
        b = center_atoms(b)

        if passes_cluster_seed_screening(b, ref_stats):
            strict_filtered.append(b)
            weak_filtered.append(b)
        elif passes_cluster_weak_seed_screening(b, ref_stats):
            weak_filtered.append(b)

    strict_filtered = dedup_seed_candidates(strict_filtered, formula, ref_stats)
    weak_filtered = dedup_seed_candidates(weak_filtered, formula, ref_stats)

    if len(strict_filtered) < max(SEED_SUPPLEMENT_MIN, target_initial // 3):
        need = max(target_initial, SEED_SUPPLEMENT_MIN) - len(strict_filtered)
        supp = supplement_diverse_seed_atoms(weak_filtered, formula, ref_stats, max(need, SEED_SUPPLEMENT_MIN))
        combined = strict_filtered + supp
        combined = dedup_seed_candidates(combined, formula, ref_stats)
        return combined

    return strict_filtered

def make_zigzag_cluster(symbols, ref_stats, angle_deg=110.0):
    n = len(symbols)
    pos = [np.array([0.0, 0.0, 0.0])]
    if n >= 2:
        d = ref_bond_length(symbols[0], symbols[1], ref_stats)
        pos.append(np.array([d, 0.0, 0.0]))
    for i in range(2, n):
        d = ref_bond_length(symbols[i - 1], symbols[i], ref_stats)
        theta = math.radians(angle_deg if i % 2 == 0 else -angle_deg)
        direction = np.array([math.cos(theta), math.sin(theta), 0.2*np.random.randn()])
        direction /= np.linalg.norm(direction)
        pos.append(pos[i - 1] + d * direction)
    return center_atoms(Atoms(symbols=symbols, positions=np.array(pos)))


# =========================================================
# 演化搜索
# =========================================================
def make_seed_record(atoms, formula, ref_stats, source="seed_raw"):
    atoms_c = center_atoms(atoms)
    return {
        "atoms": atoms_c,
        "formula": formula,
        "source": source,
        "adj_sig": adjacency_signature(atoms_c, ref_stats),
        "pairwise_dists": sorted_pairwise_distances(atoms_c),
        "geometry_class": classify_cluster_geometry(atoms_c),
    }


def dedup_seed_candidates(candidates, formula, ref_stats):
    unique = []
    for atoms in candidates:
        rec = make_seed_record(atoms, formula, ref_stats)
        dup = False
        for u in unique:
            if seed_records_are_duplicate(rec, u):
                dup = True
                break
        if not dup:
            unique.append(rec)
    return [x["atoms"] for x in unique]


def make_result_record(atoms, energy, calculator, formula, source, ref_stats):
    atoms_c = center_atoms(atoms)
    metrics = cluster_metrics(atoms_c, ref_stats)
    return {
        "atoms": atoms_c,
        "energy": float(energy),
        "calculator": calculator,
        "formula": formula,
        "wl_sig": wl_graph_signature(atoms_c, ref_stats),
        "adj_sig": adjacency_signature(atoms_c, ref_stats),
        "coord_env_sig": local_coordination_environment_signature(atoms_c, ref_stats),
        "bond_len_sig": bond_length_signature_by_pairtype(atoms_c, ref_stats),
        "pairwise_dists": sorted_pairwise_distances(atoms_c),
        "cm_sig": coulomb_like_eigenspectrum(atoms_c),
        "geometry_class": classify_cluster_geometry(atoms_c),
        "metrics": metrics,
        "quality_score": float(metrics.get("quality_score", 0.0)),
        "bulk_similarity_penalty": float(metrics.get("bulk_similarity_penalty", 0.0)),
        "bulk_similarity_details": metrics.get("bulk_similarity_details", {}),
        "coordination_details": metrics.get("coordination_details", {}),
        "local_coordination_hist_by_elem": metrics.get("local_coordination_hist_by_elem", {}),
        "local_coordination_details": metrics.get("local_coordination_details", {}),
        "source": source,
    }


def ranking_key(rec):
    return (float(rec.get("quality_score", 0.0)), float(rec.get("energy", 1e30)))


def dedup_records(records):
    unique = []
    for rec in sorted(records, key=ranking_key):
        dup = False
        for u in unique:
            if structures_are_duplicate(rec, u):
                dup = True
                break
        if not dup:
            unique.append(rec)
    return unique


def get_stage_limits(n_atoms: int):
    if n_atoms <= ULTRAFAST_DIRECT_RETURN_N:
        return {
            "single_keep": max(SINGLE_POINT_KEEP_SMALL, diversity_keep_limit(n_atoms)),
            "mdmin_keep": 1,
            "refine_keep": 0,
        }
    if n_atoms <= ULTRAFAST_SMALL_N:
        return {
            "single_keep": max(SINGLE_POINT_KEEP_SMALL, diversity_keep_limit(n_atoms)),
            "mdmin_keep": max(MDMIN_KEEP_SMALL, diversity_keep_limit(n_atoms)),
            "refine_keep": REFINE_KEEP_SMALL,
        }
    if n_atoms <= 14:
        return {
            "single_keep": max(SINGLE_POINT_KEEP_LARGE + 1, diversity_keep_limit(n_atoms)),
            "mdmin_keep": max(MDMIN_KEEP_MEDIUM, diversity_keep_limit(n_atoms)),
            "refine_keep": REFINE_KEEP_MEDIUM,
        }
    return {
        "single_keep": max(SINGLE_POINT_KEEP_LARGE + 2, diversity_keep_limit(n_atoms)),
        "mdmin_keep": max(MDMIN_KEEP_LARGE, diversity_keep_limit(n_atoms)),
        "refine_keep": REFINE_KEEP_LARGE,
    }



def diversity_keep_limit(n_atoms: int):
    if n_atoms <= 4:
        return DIVERSITY_KEEP_SMALL
    if n_atoms <= 8:
        return DIVERSITY_KEEP_MEDIUM
    return DIVERSITY_KEEP_LARGE


def select_diverse_records(records, keep_n):
    """
    优先从不同 geometry_class 中各取最低评分结构，再按总评分补齐。
    这样在输出中更容易同时保留 planar / layered / 3d 等多样性。
    """
    if keep_n <= 0 or not records:
        return []

    ordered = sorted(records, key=ranking_key)
    buckets = defaultdict(list)
    for rec in ordered:
        buckets[rec.get("geometry_class", "unknown")].append(rec)

    selected = []
    selected_ids = set()

    # 第一轮：每类先取一个
    for g in sorted(buckets.keys(), key=lambda x: min(ranking_key(r) for r in buckets[x])):
        rec = buckets[g][0]
        rid = id(rec)
        if rid not in selected_ids:
            selected.append(rec)
            selected_ids.add(rid)
            if len(selected) >= keep_n:
                return selected[:keep_n]

    # 第二轮：整体按评分补齐
    for rec in ordered:
        rid = id(rec)
        if rid in selected_ids:
            continue
        selected.append(rec)
        selected_ids.add(rid)
        if len(selected) >= keep_n:
            break

    return selected[:keep_n]



def supplement_diverse_seed_atoms(raw_atoms, formula, ref_stats, keep_n):
    records = []
    for at in raw_atoms:
        try:
            rec = make_seed_record(at, formula, ref_stats, source="seed_fallback")
            rec["weak_score"] = weak_seed_score(at, ref_stats)
            records.append(rec)
        except Exception:
            continue
    if not records:
        return []
    # 先按弱分数排序，再按 geometry class 补充多样性
    records = sorted(records, key=lambda r: (float(r.get("weak_score", 1e30)), r.get("geometry_class", "")))
    buckets = defaultdict(list)
    for rec in records:
        buckets[rec.get("geometry_class", "unknown")].append(rec)
    selected = []
    seen = []
    for g in sorted(buckets.keys(), key=lambda x: min(r.get("weak_score", 1e30) for r in buckets[x])):
        for rec in buckets[g]:
            dup = False
            for u in seen:
                if seed_records_are_duplicate(rec, u):
                    dup = True
                    break
            if not dup:
                selected.append(rec["atoms"])
                seen.append(rec)
                break
            if len(selected) >= keep_n:
                return selected[:keep_n]
    for rec in records:
        dup = False
        for u in seen:
            if seed_records_are_duplicate(rec, u):
                dup = True
                break
        if dup:
            continue
        selected.append(rec["atoms"])
        seen.append(rec)
        if len(selected) >= keep_n:
            break
    return selected[:keep_n]


def single_point_prescreen(candidates, formula, ref_stats):
    strict = []
    weak = []
    n_atoms = len(candidates[0]) if candidates else 0
    for atoms in candidates:
        seed_ok = passes_cluster_seed_screening(atoms, ref_stats)
        weak_ok = passes_cluster_weak_seed_screening(atoms, ref_stats)
        if not (seed_ok or weak_ok):
            continue
        ok, at_eval, energy, calc_name = evaluate_single_point(atoms, ref_stats)
        if not ok:
            continue
        rec = make_result_record(at_eval, energy, calc_name, formula, "single_point", ref_stats)
        if seed_ok:
            strict.append(rec)
        else:
            weak.append(rec)

    strict = dedup_records(strict)
    strict = sorted(strict, key=ranking_key)
    if strict:
        return select_diverse_records(strict, min(len(strict), max(diversity_keep_limit(n_atoms), 1) * 2))

    weak = dedup_records(weak)
    weak = sorted(weak, key=ranking_key)
    return select_diverse_records(weak, min(len(weak), max(diversity_keep_limit(n_atoms), 1) * 2))


def pre_relax_stage(candidates, formula, ref_stats):
    out = []
    fallback = []
    for atoms in candidates:
        if not passes_cluster_seed_screening(atoms, ref_stats):
            continue
        ok, at_relaxed, energy, calc_name = pre_relax_fast(atoms, ref_stats)
        if not ok:
            continue
        rec = make_result_record(at_relaxed, energy, calc_name, formula, "mdmin_pre", ref_stats)
        if passes_cluster_screening(at_relaxed, ref_stats):
            out.append(rec)
        elif passes_cluster_seed_screening(at_relaxed, ref_stats):
            fallback.append(rec)
    out = dedup_records(out)
    if out:
        return sorted(out, key=ranking_key)
    fallback = dedup_records(fallback)
    return sorted(fallback, key=ranking_key)


def refine_stage(candidates, formula, ref_stats):
    out = []
    fallback = []
    for atoms in candidates:
        if not passes_cluster_seed_screening(atoms, ref_stats):
            continue
        ok, at_relaxed, energy, calc_name = refine_relax_balanced(atoms, ref_stats)
        if not ok:
            continue
        rec = make_result_record(at_relaxed, energy, calc_name, formula, "lbfgs_refine", ref_stats)
        if passes_cluster_screening(at_relaxed, ref_stats):
            out.append(rec)
        elif passes_cluster_seed_screening(at_relaxed, ref_stats):
            fallback.append(rec)
    out = dedup_records(out)
    if out:
        return sorted(out, key=ranking_key)
    fallback = dedup_records(fallback)
    return sorted(fallback, key=ranking_key)



def fast_search(seed_candidates, formula, ref_stats):
    if not seed_candidates:
        return []

    n_atoms = len(seed_candidates[0])
    limits = get_stage_limits(n_atoms)

    # 阶段 0：不优化粗筛
    prescored = single_point_prescreen(seed_candidates, formula, ref_stats)
    if not prescored:
        return []
    prescored = select_diverse_records(prescored, min(len(prescored), limits["single_keep"]))

    # 小体系不做优化，但输出时尽量保留多样性，而不是只留一个代表结构。
    if n_atoms <= ULTRAFAST_DIRECT_RETURN_N:
        return select_diverse_records(prescored, min(len(prescored), diversity_keep_limit(n_atoms)))

    # 阶段 1：短 MDMin 预优化
    stage1 = pre_relax_stage([x["atoms"] for x in prescored], formula, ref_stats)
    if not stage1:
        return select_diverse_records(prescored, min(len(prescored), limits["mdmin_keep"]))
    stage1 = select_diverse_records(sorted(dedup_records(stage1), key=ranking_key), min(len(stage1), limits["mdmin_keep"]))

    # 阶段 2：仅对更少量候选做很短的 LBFGS 精修
    refine_keep = int(limits.get("refine_keep", 0))
    if refine_keep <= 0:
        return stage1

    stage2_input = stage1[:min(len(stage1), max(refine_keep, 1))]
    stage2 = refine_stage([x["atoms"] for x in stage2_input], formula, ref_stats)
    if not stage2:
        return stage1

    final = dedup_records(stage2)
    final = sorted(final, key=ranking_key)
    return select_diverse_records(final, min(len(final), max(refine_keep, diversity_keep_limit(n_atoms) if n_atoms <= 8 else refine_keep)))


# =========================================================
# 输出
# =========================================================
def ensure_dir(path: Path):
    path.mkdir(parents=True, exist_ok=True)



def make_output_orthogonal_cell(atoms: Atoms, min_image_gap: float = MIN_OUTPUT_IMAGE_GAP):
    at = atoms.copy()
    if len(at) == 0:
        at.set_cell(np.diag([min_image_gap, min_image_gap, min_image_gap]))
        at.set_pbc([False, False, False])
        return at

    pos = at.get_positions()
    mins = np.min(pos, axis=0)
    maxs = np.max(pos, axis=0)
    spans = np.maximum(maxs - mins, 0.0)
    lengths = np.maximum(spans + float(min_image_gap), float(min_image_gap))
    at.set_cell(np.diag(lengths))
    at.set_pbc([False, False, False])
    at.center()
    return at


def write_cluster_files(outdir: Path, atoms: Atoms):
    ensure_dir(outdir)
    out_atoms = make_output_orthogonal_cell(atoms, min_image_gap=MIN_OUTPUT_IMAGE_GAP)
    write(outdir / "cluster.xyz", out_atoms)
    write(outdir / "cluster.cif", out_atoms)
    write(outdir / "POSCAR", out_atoms, format="vasp")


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


def write_cluster_incar(workdir: Path):
    with (workdir / "INCAR").open("w", encoding="utf-8") as f:
        f.write("PREC = Normal\n")
        f.write(f"ENCUT = {ENCUT}\n")
        f.write("EDIFF = 1E-6\n")
        f.write("IBRION = 2\n")
        f.write("ISIF = 2\n")
        f.write("NSW = 300\n")
        f.write("ISMEAR = 0\n")
        f.write("SIGMA = 0.05\n")
        f.write("LCHARG = .FALSE.\n")
        f.write("LWAVE = .FALSE.\n")
        f.write("EDIFFG = -0.02\n")
        f.write("LREAL = Auto\n")
        f.write("ALGO = Fast\n")


def write_gamma_only_kpoints(workdir: Path):
    with (workdir / "KPOINTS").open("w", encoding="utf-8") as f:
        f.write("Gamma-only\n")
        f.write("0\n")
        f.write("Gamma\n")
        f.write("1 1 1\n")
        f.write("0 0 0\n")


def write_cluster_lsf_script(workdir: Path, queue_name: str):
    ncores = get_queue_cores(queue_name)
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
        f.write("mpirun  -np $NP  vasp_gam > cal.out\n")
    os.chmod(lsf_path, 0o755)


def submit_job_with_bsub(workdir: Path):
    out_path = workdir / "out"
    cmd = "bsub < vasp.lsf > out"
    result = subprocess.run(
        cmd,
        cwd=str(workdir),
        shell=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    if not out_path.is_file():
        raise RuntimeError(
            f"作业提交后未生成 out 文件。\nstdout: {result.stdout}\nstderr: {result.stderr}"
        )

    content = out_path.read_text(encoding="utf-8", errors="ignore")
    m = re.search(r"Job\s*<(\d+)>", content)
    if m:
        return m.group(1)

    combined = (content or "") + "\n" + (result.stdout or "") + "\n" + (result.stderr or "")
    m = re.search(r"Job\s*<(\d+)>", combined)
    if m:
        return m.group(1)

    raise RuntimeError(
        f"已生成 out 文件，但未能解析到 Job ID。\nout 内容:\n{content}\nstdout:\n{result.stdout}\nstderr:\n{result.stderr}"
    )


def prepare_vasp_inputs_for_cluster(workdir: Path, queue_name: str):
    poscar_path = workdir / "POSCAR"
    if not poscar_path.is_file():
        raise FileNotFoundError(f"未找到 POSCAR: {poscar_path}")
    if not POTCAR_ROOT.is_dir():
        raise FileNotFoundError(f"POTCAR 根目录不存在: {POTCAR_ROOT}")

    write_cluster_incar(workdir)
    write_gamma_only_kpoints(workdir)
    build_potcar_from_poscar(workdir, poscar_path)
    write_cluster_lsf_script(workdir, queue_name)

def init_summary_csv(csv_path: Path):
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "path",
            "combo",
            "formula",
            "total_atoms",
            "composition",
            "candidate_rank",
            "calculator",
            "cheap_energy",
            "n_atoms",
            "source",
            "bulk_ref_source",
            "total_bonds",
            "avg_cn_by_elem",
            "min_bond_length",
            "avg_bond_length",
            "connected",
            "geometry_class",
            "quality_score",
            "coordination_details",
            "local_coordination_hist_by_elem",
            "local_coordination_details",
            "bulk_similarity_penalty",
            "bulk_similarity_details",
            "bulk_structure_kind",
        ])


def append_summary_csv(csv_path: Path, row):
    with csv_path.open("a", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(row)


def process_formula_task(task):
    configure_worker_env()
    combo = task["combo"]
    combo_elems = task["combo_elems"]
    counts = tuple(task["counts"])
    total_n = int(task["total_n"])
    formula = task["formula"]
    ref_stats = task["ref_stats"]
    base_seed = int(task.get("seed", RANDOM_SEED))
    seed_offset = abs(hash((combo, formula, counts, total_n))) % (2**31 - 1)
    seed = (base_seed + seed_offset) % (2**31 - 1)
    random.seed(seed)
    np.random.seed(seed % (2**32 - 1))

    seed_candidates = generate_seed_candidates_for_formula(combo_elems, counts, ref_stats)
    if not seed_candidates:
        return {
            "combo": combo,
            "formula": formula,
            "total_n": total_n,
            "counts": counts,
            "ref_stats": ref_stats,
            "kept": [],
            "message": f"{formula}: 初始种群为空。",
        }

    kept = fast_search(seed_candidates, formula, ref_stats)
    if not kept:
        return {
            "combo": combo,
            "formula": formula,
            "total_n": total_n,
            "counts": counts,
            "ref_stats": ref_stats,
            "kept": [],
            "message": f"{formula}: 预筛后没有保留结构。",
        }

    return {
        "combo": combo,
        "formula": formula,
        "total_n": total_n,
        "counts": counts,
        "ref_stats": ref_stats,
        "kept": kept,
        "message": f"{formula}: 最终保留 {len(kept)} 个结构",
    }



def build_arg_parser():
    parser = argparse.ArgumentParser(
        description="通用 cluster 生成、bulk 参考筛选与拓扑去重脚本（v18_local_bulk_vasp，支持当前目录 bulk POSCAR、自适应晶格与 VASP 输入文件生成）"
    )
    parser.add_argument("--elements", type=str, help='元素字符串，例如 "Cu P"')
    parser.add_argument("--sizes", type=str, help='按组合顺序给出原子数范围，例如 "1-4 1-4 2-5"')
    parser.add_argument("--output-dir", type=str, default=OUTPUT_DIR, help="输出目录")
    parser.add_argument("--interactive", action="store_true", help="强制启用交互式输入模式")
    parser.add_argument("--use-bulk", choices=["yes", "no"], default=None, help="是否参考当前目录下的 bulk POSCAR 文件")
    parser.add_argument("--bulk-threshold", type=int, default=None, help="从多少个原子开始启用 bulk-guided 生成，例如 8")
    parser.add_argument("--queue", type=str, default=None, help="VASP 作业队列，例如 mem64")
    parser.add_argument("--submit-jobs", choices=["yes", "no"], default=None, help="是否自动提交生成的 VASP 作业")
    return parser


def prompt_yes_no(prompt: str, default: bool = False):
    suffix = "[Y/n]" if default else "[y/N]"
    ans = input(f"{prompt} {suffix}: ").strip().lower()
    if not ans:
        return default
    return ans in {"y", "yes"}


def ask_queue_name(default: str = DEFAULT_QUEUE):
    print("\n请选择计算队列，将写入每个结构目录下的 vasp.lsf：")
    print("可选队列：" + ", ".join(sorted(QUEUE_CORE_MAP)))
    while True:
        raw = input(f"请输入队列名称 [默认 {default}]: ").strip()
        if not raw:
            raw = default
        try:
            return validate_queue_name(raw)
        except Exception as e:
            print(e)


def ask_auto_submit(default: bool = False):
    print("\n是否在生成每个结构目录后自动提交 VASP 作业？")
    return prompt_yes_no("请输入 yes/no", default=default)


def current_dir_bulk_file_exists(name_base: str):
    suffixes = [".vasp", ".cif", ".xyz", ".poscar", ".POSCAR"]
    cwd = Path.cwd().resolve()
    for suf in suffixes:
        p = cwd / f"{name_base}{suf}"
        if p.exists():
            return True, p
    return False, None


def check_bulk_files_for_combos(combos):
    found = []
    missing = []
    for combo in combos:
        ok, p = current_dir_bulk_file_exists(combo)
        if ok:
            found.append((combo, p))
        else:
            missing.append(combo)
    return found, missing


def print_bulk_file_help(combos):
    print("\n如选择参考 bulk POSCAR，请将相关文件直接放在当前目录。")
    print(f"当前版本最多支持 {MAX_BULK_COMPONENTS} 元体系。")
    print("命名格式示例：")
    shown = 0
    for combo in combos:
        print(f"  {combo}.vasp")
        shown += 1
        if shown >= min(len(combos), 8):
            break
    if shown == 0:
        print("  Cu.vasp")
        print("  Cu-P.vasp")
    print("其中 Cu.vasp 表示 Cu 的 bulk POSCAR；Cu-P.vasp 表示 Cu-P 的某个 bulk POSCAR。")
    print("若某些组合没有对应 bulk POSCAR，程序会对这些组合自动退回原有 cluster 生成策略。")


def ask_bulk_usage_and_threshold(combos):
    print_bulk_file_help(combos)
    use_bulk = prompt_yes_no("\n是否在结构生成时参考当前目录下的 bulk POSCAR 文件？", default=False)
    if not use_bulk:
        return False, BULK_GUIDED_MIN_N

    while True:
        found, missing = check_bulk_files_for_combos(combos)
        if found:
            print("\n检测到以下 bulk POSCAR 文件：")
            for combo, p in found:
                print(f"  {combo} -> {p}")
            if missing:
                print("\n以下组合当前目录下未检测到对应 bulk POSCAR，将自动使用原有 cluster 生成策略：")
                for combo in missing:
                    print(f"  {combo}")
            break

        print("\n[WARN] 当前目录下未检测到任何与本次组合对应的 bulk POSCAR 文件。")
        print("请检查文件是否存在于当前目录，且文件名是否符合“元素组合名.vasp”的格式。")
        action = input("请输入 r 重新读取，n 不使用 bulk 继续，q 退出程序 [r/n/q]: ").strip().lower()
        if action in {"n", "no"}:
            return False, BULK_GUIDED_MIN_N
        if action in {"q", "quit"}:
            raise SystemExit("用户终止运行。")
        # 其他输入默认继续重试

    while True:
        raw = input("\n请输入从多少个原子开始参考 bulk 结构（整数，例如 8）：").strip()
        try:
            n = int(raw)
            if n <= 0:
                raise ValueError
            return True, n
        except Exception:
            print("输入无效，请输入正整数。")


def resolve_runtime_inputs(args):
    interactive_mode = bool(args.interactive or (not args.elements and not args.sizes))
    if interactive_mode:
        print("请输入需要生成 cluster 的元素，例如：Cu P")
        elem_text = input("元素 = ").strip()
        elements = parse_elements_input(elem_text)
        combos = generate_combinations(elements)
        print("\n将生成以下组合：")
        for c in combos:
            print(" ", c)
        size_map = ask_sizes_for_combos(combos)
        use_bulk, bulk_threshold = ask_bulk_usage_and_threshold(combos)
        queue_name = ask_queue_name()
        auto_submit = ask_auto_submit(default=False)
        return elements, combos, size_map, use_bulk, bulk_threshold, queue_name, auto_submit

    if not args.elements:
        raise ValueError("非交互模式下必须提供 --elements，例如 --elements \"Cu P\"")
    if not args.sizes:
        raise ValueError("非交互模式下必须提供 --sizes，例如 --sizes \"1-4 1-4 2-5\"")

    elements = parse_elements_input(args.elements)
    combos = generate_combinations(elements)
    size_map = parse_sizes_mapping(combos, args.sizes)

    use_bulk = (args.use_bulk == "yes")
    bulk_threshold = args.bulk_threshold if args.bulk_threshold is not None else BULK_GUIDED_MIN_N

    if use_bulk:
        found, missing = check_bulk_files_for_combos(combos)
        if not found:
            raise ValueError("已选择 --use-bulk yes，但当前目录下未检测到任何对应的 bulk POSCAR 文件，请检查 *.vasp 文件是否存在。")
        print("\n检测到以下 bulk POSCAR 文件：")
        for combo, p in found:
            print(f"  {combo} -> {p}")
        if missing:
            print("\n以下组合当前目录下未检测到对应 bulk POSCAR，将自动使用原有 cluster 生成策略：")
            for combo in missing:
                print(f"  {combo}")

    queue_name = validate_queue_name(args.queue) if args.queue else DEFAULT_QUEUE
    auto_submit = (args.submit_jobs == "yes") if args.submit_jobs is not None else False
    return elements, combos, size_map, use_bulk, bulk_threshold, queue_name, auto_submit


# =========================================================
# 主程序
# =========================================================
# =========================================================
# 主程序
# =========================================================

def main():
    configure_worker_env()
    parser = build_arg_parser()
    args = parser.parse_args()

    print("========== 通用 cluster 生成、bulk 参考筛选与拓扑去重脚本（v18_local_bulk_vasp，支持当前目录 bulk POSCAR、自适应晶格与 VASP 输入文件生成） ==========")

    try:
        elements, combos, size_map, use_bulk, bulk_threshold, queue_name, auto_submit = resolve_runtime_inputs(args)
    except SystemExit as e:
        print(str(e))
        return
    except Exception as e:
        parser.error(str(e))

    global USE_LOCAL_BULK_POSCAR, RUNTIME_BULK_GUIDED_MIN_N
    USE_LOCAL_BULK_POSCAR = bool(use_bulk)
    RUNTIME_BULK_GUIDED_MIN_N = int(bulk_threshold if use_bulk else BULK_GUIDED_MIN_N)

    print("\n将生成以下组合：")
    for c in combos:
        print(" ", c)

    print("\n各组合原子数设置：")
    for combo in combos:
        print(f"  {combo}: {size_map[combo]}")

    print("\n运行设置：")
    print(f"  是否参考当前目录 bulk POSCAR: {'yes' if USE_LOCAL_BULK_POSCAR else 'no'}")
    if USE_LOCAL_BULK_POSCAR:
        print(f"  从原子数 >= {RUNTIME_BULK_GUIDED_MIN_N} 开始启用 bulk-guided 生成")
    print(f"  VASP 队列: {queue_name}")
    print(f"  是否自动提交 VASP 作业: {'yes' if auto_submit else 'no'}")

    out_root = Path(args.output_dir)
    ensure_dir(out_root)

    summary_csv = out_root / "cluster_summary.csv"
    init_summary_csv(summary_csv)

    total_written = 0
    vasp_prepared = 0
    vasp_failed = []
    submitted_jobs = []

    for combo in combos:
        combo_elems = combo.split("-")
        sizes = size_map[combo]
        ref_stats = get_reference_stats_for_combo(combo_elems)

        print(f"\n{'='*70}")
        print(f"开始处理组合：{combo}")
        print(f"目标原子数：{sizes}")
        print(f"bulk 参考来源：{ref_stats['source']}")

        combo_dir = out_root / combo.replace("-", "_")
        ensure_dir(combo_dir)

        for total_n in sizes:
            print(f"\n--- 组合 {combo}, 总原子数 {total_n} ---")

            comp_list = enumerate_compositions_for_combo(combo_elems, total_n)

            for counts in comp_list:
                formula = build_formula_label(combo_elems, counts)
                formula_dir = combo_dir / f"N{total_n}_{formula}"
                ensure_dir(formula_dir)

                print(f"生成 {formula} 的初始种群...")
                seed_candidates = generate_seed_candidates_for_formula(combo_elems, counts, ref_stats)
                if not seed_candidates:
                    print(f"  {formula}: 初始种群为空。")
                    continue

                print(f"  {formula}: 粗去重后种子数 = {len(seed_candidates)}")
                kept = fast_search(seed_candidates, formula, ref_stats)
                if not kept:
                    print(f"  {formula}: 预筛后没有保留结构。")
                    continue

                print(f"  {formula}: 最终保留 {len(kept)} 个结构")

                comp_text = "-".join([f"{e}{c}" for e, c in zip(combo_elems, counts)])

                for i, item in enumerate(kept, start=1):
                    rank_dir = formula_dir / f"cand_{i:03d}"
                    write_cluster_files(rank_dir, item["atoms"])

                    try:
                        prepare_vasp_inputs_for_cluster(rank_dir, queue_name)
                        vasp_prepared += 1
                        if auto_submit:
                            job_id = submit_job_with_bsub(rank_dir)
                            submitted_jobs.append((str(rank_dir.resolve()), job_id))
                            print(f"    [已提交] {rank_dir.name} -> Job ID {job_id}")
                    except Exception as e:
                        vasp_failed.append((str(rank_dir.resolve()), str(e)))
                        print(f"    [WARN] VASP 文件准备失败: {rank_dir.name} | {e}")

                    metrics = item["metrics"]
                    append_summary_csv(summary_csv, [
                        str(rank_dir.resolve()),
                        combo,
                        formula,
                        total_n,
                        comp_text,
                        i,
                        item["calculator"],
                        item["energy"],
                        len(item["atoms"]),
                        item["source"],
                        ref_stats["source"],
                        metrics["total_bonds"],
                        ";".join([f"{k}:{v:.2f}" for k, v in sorted(metrics["avg_cn_by_elem"].items())]),
                        metrics["min_bond_length"],
                        metrics["avg_bond_length"],
                        metrics["connected"],
                        item.get("geometry_class", "unknown"),
                        item.get("quality_score", None),
                        item.get("coordination_details", ""),
                        item.get("local_coordination_hist_by_elem", ""),
                        item.get("local_coordination_details", ""),
                        metrics.get("bulk_similarity_penalty", None),
                        json.dumps(metrics.get("bulk_similarity_details", {}), ensure_ascii=False),
                        metrics.get("bulk_structure_kind", ref_stats.get("bulk_structure_kind")),
                    ])

                    total_written += 1

    print(f"\n{'='*70}")
    print("全部完成。")
    print(f"总共写出 cluster 结构数：{total_written}")
    print(f"成功准备 VASP 输入文件的结构数：{vasp_prepared}")
    print(f"VASP 输入文件准备失败的结构数：{len(vasp_failed)}")
    if auto_submit:
        print(f"已提交作业数：{len(submitted_jobs)}")
        if submitted_jobs:
            job_summary = out_root / "submitted_job_ids.txt"
            with job_summary.open("w", encoding="utf-8") as f:
                f.write("Directory\tJobID\n")
                for dirname, jobid in submitted_jobs:
                    f.write(f"{dirname}\t{jobid}\n")
            print(f"作业 ID 汇总已写入：{job_summary.resolve()}")
    if vasp_failed:
        failed_file = out_root / "vasp_prepare_failed.txt"
        with failed_file.open("w", encoding="utf-8") as f:
            for dirname, msg in vasp_failed:
                f.write(f"{dirname}\t{msg}\n")
        print(f"VASP 准备失败列表已写入：{failed_file.resolve()}")
    print(f"输出目录：{out_root.resolve()}")
    print(f"汇总文件：{summary_csv.resolve()}")

if __name__ == "__main__":
    main()
