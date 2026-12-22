#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import math
import shutil
import subprocess
import itertools
from decimal import Decimal
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pymatgen.core import Structure, Lattice
from pymatgen.io.vasp import Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.analysis.eos import EOS


# =========================
# 用户可修改参数
# =========================
POTCAR_ROOT = Path("/share/home/USER/soft/potpaw_PBE.64")
ENCUT = 400

USER_POTCAR_MAP = {
    # "Ti": "Ti_pv",
    # "Ga": "Ga_d",
}

# 目录名中晶格缩放系数保留的小数位数
SCALE_DECIMALS = 3


# =========================
# 原脚本保留功能：POTCAR / INCAR / KPOINTS / LSF
# =========================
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
    rec = structure.lattice.reciprocal_lattice
    b1, b2, b3 = rec.abc

    k1 = max(1, math.ceil(b1 / spacing))
    k2 = max(1, math.ceil(b2 / spacing))
    k3 = max(1, math.ceil(b3 / spacing))

    with (workdir / "KPOINTS").open("w", encoding="utf-8") as f:
        f.write(f"K-Spacing Value ~ {spacing:.3f} A^-1 (reciprocal vectors include 2pi)\n")
        f.write("0\n")
        f.write("Gamma\n")
        f.write(f"{k1} {k2} {k3}\n")
        f.write("0 0 0\n")


def get_ncores_from_queue(queue_name: str) -> int:
    queue_to_n = {
        "mem64": 24,
        "mem128": 24,
        "mem256": 56,
        "mem384": 48,
    }
    return queue_to_n.get(queue_name, 24)


def write_lsf_script(workdir: Path, queue_name: str):
    ncores = get_ncores_from_queue(queue_name)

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
        f.write("#-------------intelmpi+ifort------------------------------------------\n")
        f.write("module load vasp/6.5.0\n")
        f.write("mpirun  -np $NP  vasp_std > cal.out\n")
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
        text=True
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

    raise RuntimeError(f"已生成 out 文件，但未能解析到 Job ID。\nout 内容:\n{content}")


# =========================
# 原脚本保留功能：对称处理与新结构生成
# =========================
def standardize_structure(structure: Structure, mode: str, symprec: float):
    if mode == "none":
        return structure.copy(), {"mode": "none", "crystal_system": "unknown"}

    sga = SpacegroupAnalyzer(structure, symprec=symprec, angle_tolerance=5)
    info = {
        "space_group_symbol": sga.get_space_group_symbol(),
        "space_group_number": sga.get_space_group_number(),
        "crystal_system": sga.get_crystal_system(),
        "lattice_type": sga.get_lattice_type(),
        "mode": mode,
        "symprec": symprec,
    }

    if mode == "conventional":
        std = sga.get_conventional_standard_structure()
    elif mode == "refined":
        std = sga.get_refined_structure()
    elif mode == "primitive":
        std = sga.get_primitive_standard_structure()
    else:
        raise ValueError(f"未知标准化模式: {mode}")

    return std, info



def get_structure_summary(structure: Structure, symprec: float = 0.01):
    """Return a compact, human-readable summary of a pymatgen Structure.

    This is only used for printing diagnostic information before and after
    symmetry standardization.  It does not modify the structure.
    """
    a, b, c = structure.lattice.abc
    alpha, beta, gamma = structure.lattice.angles

    try:
        sga = SpacegroupAnalyzer(structure, symprec=symprec, angle_tolerance=5)
        spg_symbol = sga.get_space_group_symbol()
        spg_number = sga.get_space_group_number()
        crystal_system = sga.get_crystal_system()
        lattice_type = sga.get_lattice_type()
    except Exception:
        spg_symbol = "unknown"
        spg_number = "unknown"
        crystal_system = "unknown"
        lattice_type = "unknown"

    return {
        "formula": structure.composition.formula,
        "reduced_formula": structure.composition.reduced_formula,
        "num_sites": len(structure),
        "abc": (a, b, c),
        "angles": (alpha, beta, gamma),
        "volume": structure.volume,
        "space_group_symbol": spg_symbol,
        "space_group_number": spg_number,
        "crystal_system": crystal_system,
        "lattice_type": lattice_type,
    }


def print_structure_summary(title: str, structure: Structure, symprec: float = 0.01):
    """Print a concise structure summary for checking standardization effects."""
    info = get_structure_summary(structure, symprec=symprec)
    a, b, c = info["abc"]
    alpha, beta, gamma = info["angles"]

    print(title)
    print(f"  formula           = {info['formula']}  (reduced: {info['reduced_formula']})")
    print(f"  number of atoms   = {info['num_sites']}")
    print(
        "  lattice abc (A)   = "
        f"{a:.10f}, {b:.10f}, {c:.10f}"
    )
    print(
        "  angles (deg)      = "
        f"{alpha:.6f}, {beta:.6f}, {gamma:.6f}"
    )
    print(f"  volume (A^3)      = {info['volume']:.10f}")
    print(
        "  symmetry          = "
        f"{info['space_group_symbol']} ({info['space_group_number']}), "
        f"crystal_system={info['crystal_system']}, lattice_type={info['lattice_type']}"
    )


def print_standardization_change_report(before: Structure, after: Structure, mode: str, symprec: float):
    """Print diagnostics comparing structures before and after standardization."""
    print("\n结构标准化诊断信息：")
    print(f"  symmetry mode     = {mode}")
    print(f"  symprec           = {symprec}")
    print_structure_summary("\n[标准化前参考结构]", before, symprec=symprec)
    print_structure_summary("\n[标准化后用于生成计算目录的结构]", after, symprec=symprec)

    n_before = len(before)
    n_after = len(after)
    if n_before != n_after:
        ratio = n_after / n_before if n_before else float('nan')
        print(
            "\n[提醒] 标准化后原子数发生变化："
            f"{n_before} -> {n_after} (倍数 {ratio:.6g})。"
        )
        print(
            "       这通常是因为 conventional/refined/primitive 标准化改变了晶胞选择，"
            "不一定是错误。若想完全保留原始 POSCAR，请选择 mode = none。"
        )

    rb = before.composition.reduced_formula
    ra = after.composition.reduced_formula
    if rb != ra:
        print(
            "\n[警告] 标准化前后的 reduced formula 不一致："
            f"{rb} -> {ra}。请检查输入 POSCAR 或 symprec 是否合适。"
        )

def get_independent_parameters(crystal_system: str):
    cs = crystal_system.lower()
    if cs == "cubic":
        return ["a"]
    elif cs in ("tetragonal", "hexagonal", "trigonal"):
        return ["a", "c"]
    elif cs == "orthorhombic":
        return ["a", "b", "c"]
    elif cs in ("monoclinic", "triclinic", "unknown"):
        return ["iso"]
    else:
        return ["iso"]


def build_scaled_structure_by_params(structure: Structure, crystal_system: str, scale_dict: dict) -> Structure:
    """Build a scaled structure while preserving the standardized lattice basis.

    Important design choice
    -----------------------
    Older versions rebuilt the lattice from (a, b, c, alpha, beta, gamma) via
    ``Lattice.from_parameters``.  That keeps the metric tensor but can rotate or
    rewrite the lattice vectors into another mathematically equivalent basis.
    For fcc primitive cells, this may turn the familiar basis

        (0, a/2, a/2), (a/2, 0, a/2), (a/2, a/2, 0)

    into a less intuitive equivalent primitive basis.

    Here we instead scale the *lattice matrix itself*.  Therefore, if the input
    has first been standardized to a primitive cell, every generated POSCAR keeps
    the same standardized primitive basis direction, including the case with
    scale factor 1.000.

    Scaling rules
    -------------
    cubic or iso:
        scale all three lattice vectors by the same factor.
    tetragonal / hexagonal / trigonal:
        scale lattice vectors 1 and 2 by the ``a`` factor and vector 3 by the
        ``c`` factor.  This is most meaningful for standardized conventional
        cells and also preserves the chosen standardized basis.
    orthorhombic:
        scale lattice vectors 1, 2, and 3 by ``a``, ``b``, and ``c`` factors.
    other systems:
        use isotropic scaling.
    """
    cs = crystal_system.lower()

    if "iso" in scale_dict:
        vector_scales = [scale_dict.get("iso", 1.0)] * 3
    elif cs == "cubic":
        sf = scale_dict.get("a", 1.0)
        vector_scales = [sf, sf, sf]
    elif cs in ("tetragonal", "hexagonal", "trigonal"):
        sf_a = scale_dict.get("a", 1.0)
        sf_c = scale_dict.get("c", 1.0)
        vector_scales = [sf_a, sf_a, sf_c]
    elif cs == "orthorhombic":
        vector_scales = [
            scale_dict.get("a", 1.0),
            scale_dict.get("b", 1.0),
            scale_dict.get("c", 1.0),
        ]
    else:
        sf = scale_dict.get("iso", 1.0)
        vector_scales = [sf, sf, sf]

    old_matrix = structure.lattice.matrix
    new_matrix = []
    for vec, sf in zip(old_matrix, vector_scales):
        new_matrix.append([float(x) * float(sf) for x in vec])

    new_lattice = Lattice(new_matrix)

    new_structure = Structure(
        lattice=new_lattice,
        species=structure.species,
        coords=structure.frac_coords,
        coords_are_cartesian=False,
        site_properties=structure.site_properties,
        properties=structure.properties,
    )
    return new_structure


def generate_parameter_combinations(indep_params, scale_factors):
    combinations = []
    fmt = f".{SCALE_DECIMALS}f"
    for vals in itertools.product(scale_factors, repeat=len(indep_params)):
        scale_dict = dict(zip(indep_params, vals))
        label_parts = [f"{p}_{format(scale_dict[p], fmt)}" for p in indep_params]
        label = "_".join(label_parts)
        combinations.append((label, scale_dict))
    return combinations


# =========================
# 分析已有扫描目录
# =========================
SCAN_DIR_PATTERN = re.compile(r"^(?:[a-z]+_-?\d+\.\d+(?:_[a-z]+_-?\d+\.\d+)*)$")


def is_scan_dir(path: Path) -> bool:
    return path.is_dir() and bool(SCAN_DIR_PATTERN.fullmatch(path.name))


def parse_scan_label(label: str):
    parts = label.split("_")
    if len(parts) % 2 != 0:
        return {}

    d = {}
    for i in range(0, len(parts), 2):
        key = parts[i]
        try:
            val = float(parts[i + 1])
        except Exception:
            continue
        d[key] = val
    return d


def parse_incar_params(incar_path: Path):
    params = {}
    if not incar_path.is_file():
        return params

    with incar_path.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.split("!")[0].split("#")[0].strip()
            if "=" not in line:
                continue
            k, v = line.split("=", 1)
            params[k.strip().upper()] = v.strip()
    return params


def count_ionic_steps_from_outcar(text: str):
    return len(re.findall(r"TOTAL-FORCE\s*\(eV/Angst\)", text))


def extract_last_max_force(outcar_text: str):
    lines = outcar_text.splitlines()
    idxs = [i for i, line in enumerate(lines) if "TOTAL-FORCE" in line]
    if not idxs:
        return None

    start = idxs[-1]
    forces = []
    dash_count = 0
    started = False

    for i in range(start + 1, len(lines)):
        line = lines[i].rstrip()

        if re.match(r"^\s*-+\s*$", line):
            dash_count += 1
            if dash_count >= 2:
                started = True
            continue

        if not started:
            continue

        parts = line.split()
        if len(parts) >= 6:
            try:
                fx, fy, fz = map(float, parts[-3:])
                fmag = math.sqrt(fx * fx + fy * fy + fz * fz)
                forces.append(fmag)
            except Exception:
                continue
        else:
            if forces:
                break

    if not forces:
        return None
    return max(forces)


def extract_final_energy_from_oszicar(oszicar_path: Path):
    if not oszicar_path.is_file():
        return None

    lines = oszicar_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    target_lines = [line for line in lines if "F=" in line and "E0=" in line]
    if not target_lines:
        return None

    last = target_lines[-1]
    m = re.search(r"E0=\s*([+\-]?(?:\d+\.?\d*|\.\d+)(?:[Ee][+\-]?\d+)?)", last)
    if not m:
        return None

    raw = m.group(1)
    d = Decimal(raw)
    s = format(d, "f")
    if "." in s:
        s = s.rstrip("0").rstrip(".")
    return s


def get_structure_metrics_from_poscar(poscar_path: Path):
    if not poscar_path.is_file():
        return None

    try:
        s = Structure.from_file(str(poscar_path))
        a, b, c = s.lattice.abc
        alpha, beta, gamma = s.lattice.angles
        vol = s.volume
        return {
            "a": a,
            "b": b,
            "c": c,
            "alpha": alpha,
            "beta": beta,
            "gamma": gamma,
            "volume": vol,
        }
    except Exception:
        return None


def analyze_convergence(case_dir: Path):
    incar = case_dir / "INCAR"
    outcar = case_dir / "OUTCAR"
    oszicar = case_dir / "OSZICAR"
    poscar = case_dir / "POSCAR"

    result = {
        "directory": case_dir.name,
        "status": "UNREADABLE",
        "nsw": None,
        "ionic_steps": None,
        "nsw_exhausted": None,
        "ediffg": None,
        "max_force": None,
        "force_ok": None,
        "reached_required_accuracy": False,
        "energy": None,
        "reason": "",
        "params": parse_scan_label(case_dir.name),
        "metrics": get_structure_metrics_from_poscar(poscar),
    }

    if not outcar.is_file():
        result["status"] = "MISSING_OUTCAR"
        result["reason"] = "OUTCAR 不存在"
        return result

    incar_params = parse_incar_params(incar)
    if "NSW" in incar_params:
        try:
            result["nsw"] = int(float(incar_params["NSW"]))
        except Exception:
            pass

    if "EDIFFG" in incar_params:
        try:
            result["ediffg"] = float(incar_params["EDIFFG"])
        except Exception:
            pass

    text = outcar.read_text(encoding="utf-8", errors="ignore")
    result["reached_required_accuracy"] = (
        "reached required accuracy - stopping structural energy minimisation" in text
        or "reached required accuracy" in text
    )

    result["ionic_steps"] = count_ionic_steps_from_outcar(text)
    if result["nsw"] is not None and result["ionic_steps"] is not None:
        result["nsw_exhausted"] = result["ionic_steps"] >= result["nsw"]

    result["max_force"] = extract_last_max_force(text)

    if result["ediffg"] is not None and result["ediffg"] < 0 and result["max_force"] is not None:
        result["force_ok"] = result["max_force"] <= abs(result["ediffg"])

    if result["reached_required_accuracy"]:
        if result["force_ok"] is False:
            result["status"] = "NOT_CONVERGED"
            result["reason"] = "出现 reached required accuracy，但最后一步最大力未满足 EDIFFG"
        else:
            result["status"] = "CONVERGED"
            result["reason"] = "出现 reached required accuracy"
    else:
        if result["force_ok"] is True and result["nsw_exhausted"] is not True:
            result["status"] = "CONVERGED"
            result["reason"] = "最后一步最大力满足 EDIFFG，且 NSW 未耗尽"
        elif result["nsw_exhausted"] is True:
            result["status"] = "NOT_CONVERGED"
            result["reason"] = "NSW 已耗尽，且未出现明确收敛标志"
        else:
            result["status"] = "NOT_CONVERGED"
            result["reason"] = "未出现明确收敛标志，或最大力未满足 EDIFFG"

    if result["status"] == "CONVERGED":
        result["energy"] = extract_final_energy_from_oszicar(oszicar)
        if result["energy"] is None:
            result["status"] = "MISSING_OSZICAR"
            result["reason"] = "已判定收敛，但 OSZICAR 不存在或无法提取 E0"

    return result


def write_analysis_reports(current_dir: Path, results):
    conv_file = current_dir / "convergence_report.txt"
    energy_file = current_dir / "converged_energy_report.txt"

    with conv_file.open("w", encoding="utf-8") as f:
        f.write("Directory\tStatus\tNSW\tIonicSteps\tNSWExhausted\tEDIFFG\tMaxForce\tForceOK\tReachedRequiredAccuracy\tReason\n")
        for r in results:
            f.write(
                f"{r['directory']}\t{r['status']}\t{r['nsw']}\t{r['ionic_steps']}\t"
                f"{r['nsw_exhausted']}\t{r['ediffg']}\t{r['max_force']}\t{r['force_ok']}\t"
                f"{r['reached_required_accuracy']}\t{r['reason']}\n"
            )

    converged = [r for r in results if r["status"] == "CONVERGED"]
    with energy_file.open("w", encoding="utf-8") as f:
        f.write("Directory\tEnergy(E0)\n")
        for r in converged:
            f.write(f"{r['directory']}\t{r['energy']}\n")

    return conv_file, energy_file


def write_energy_vs_lattice_and_volume(current_dir: Path, results):
    lattice_file = current_dir / "energy_vs_lattice_constants.txt"
    volume_file = current_dir / "energy_vs_volume.txt"

    converged = [r for r in results if r["status"] == "CONVERGED" and r["energy"] is not None and r["metrics"] is not None]

    with lattice_file.open("w", encoding="utf-8") as f:
        f.write("Directory\tEnergy(E0)\ta\tb\tc\talpha\tbeta\tgamma\tVolume\n")
        for r in converged:
            m = r["metrics"]
            f.write(
                f"{r['directory']}\t{r['energy']}\t"
                f"{m['a']:.10f}\t{m['b']:.10f}\t{m['c']:.10f}\t"
                f"{m['alpha']:.10f}\t{m['beta']:.10f}\t{m['gamma']:.10f}\t"
                f"{m['volume']:.10f}\n"
            )

    converged_sorted = sorted(converged, key=lambda x: x["metrics"]["volume"])
    with volume_file.open("w", encoding="utf-8") as f:
        f.write("Directory\tVolume\tEnergy(E0)\n")
        for r in converged_sorted:
            f.write(f"{r['directory']}\t{r['metrics']['volume']:.10f}\t{r['energy']}\n")

    return lattice_file, volume_file


def get_lower_envelope_by_volume(results):
    converged = [r for r in results if r["status"] == "CONVERGED" and r["energy"] is not None and r["metrics"] is not None]
    tmp = {}

    for r in converged:
        vol = round(r["metrics"]["volume"], 8)
        try:
            ene = float(r["energy"])
        except Exception:
            continue

        if vol not in tmp or ene < tmp[vol][0]:
            tmp[vol] = (ene, r)

    vols = []
    enes = []
    refs = []
    for vol in sorted(tmp.keys()):
        ene, ref = tmp[vol]
        vols.append(vol)
        enes.append(ene)
        refs.append(ref)

    return vols, enes, refs


def try_eos_fit_and_plot(current_dir: Path, results, crystal_system_for_fit=None):
    vols, enes, refs = get_lower_envelope_by_volume(results)

    pdf_path = current_dir / "energy_vs_volume.pdf"
    png_path = current_dir / "energy_vs_volume.png"
    eos_summary = current_dir / "eos_fit_summary.txt"

    if len(vols) == 0:
        return None, None, None

    fig, ax = plt.subplots(figsize=(6.5, 4.8))
    ax.plot(vols, enes, marker="o", linestyle="-")
    ax.set_xlabel("Volume")
    ax.set_ylabel("Energy (E0)")
    ax.set_title("Energy vs Volume")
    ax.grid(True, alpha=0.3)

    fit_msg = ""
    suggested_a0 = None
    reference_a = None
    center_scale = None
    refine_scales = None

    if len(vols) >= 4:
        try:
            eos = EOS("birch_murnaghan")
            eos_fit = eos.fit(vols, enes)

            if crystal_system_for_fit is not None and str(crystal_system_for_fit).lower() == "cubic":
                try:
                    suggested_a0 = eos_fit.v0 ** (1.0 / 3.0)

                    ref_poscar = current_dir / "POSCAR"
                    if ref_poscar.is_file():
                        ref_structure = Structure.from_file(str(ref_poscar))
                        a_ref, _, _ = ref_structure.lattice.abc
                        reference_a = a_ref

                        if reference_a and reference_a > 0:
                            center_scale = suggested_a0 / reference_a
                            refine_scales = [
                                max(center_scale - 0.01, 1e-6),
                                max(center_scale - 0.005, 1e-6),
                                center_scale,
                                center_scale + 0.005,
                                center_scale + 0.01,
                            ]
                except Exception:
                    suggested_a0 = None
                    reference_a = None
                    center_scale = None
                    refine_scales = None

            fit_msg = (
                f"Birch-Murnaghan fit succeeded.\n"
                f"v0 = {eos_fit.v0}\n"
                f"e0 = {eos_fit.e0}\n"
                f"b0 (eV/A^3) = {eos_fit.b0}\n"
                f"b0 (GPa) = {eos_fit.b0_GPa}\n"
                f"b1 = {eos_fit.b1}\n"
            )

            if suggested_a0 is not None:
                fit_msg += f"suggested_a0_for_this_cell = {suggested_a0}\n"
            if reference_a is not None:
                fit_msg += f"reference_a_from_current_POSCAR = {reference_a}\n"
            if center_scale is not None:
                fit_msg += f"center_scale_relative_to_current_a_1.00 = {center_scale}\n"
            if refine_scales is not None:
                fit_msg += f"suggested_refine_scale_range_for_cubic = [{refine_scales[0]}, {refine_scales[-1]}]\n"
                fit_msg += "suggested_refine_scale_points_for_cubic = [" + ", ".join(str(x) for x in refine_scales) + "]\n"

            try:
                import numpy as np
                xgrid = np.linspace(min(vols), max(vols), 400)
                ygrid = [eos_fit.func(v) for v in xgrid]
                ax.plot(xgrid, ygrid, linestyle="--")
                ax.axvline(eos_fit.v0, linestyle=":")
                ax.text(
                    eos_fit.v0,
                    min(enes),
                    f"v0={eos_fit.v0:.6f}",
                    rotation=90,
                    va="bottom",
                    ha="right"
                )
            except Exception:
                pass

        except Exception as e:
            fit_msg = f"Birch-Murnaghan fit failed: {e}\n"
    else:
        fit_msg = "Not enough unique volume points for Birch-Murnaghan fit.\n"

    fig.tight_layout()
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=300)
    plt.close(fig)

    with eos_summary.open("w", encoding="utf-8") as f:
        f.write("Energy-Volume EOS Fit Summary\n")
        f.write("=============================\n\n")
        f.write(f"Number of unique envelope points used: {len(vols)}\n\n")
        f.write("Points used (Volume, Energy):\n")
        for v, e, r in zip(vols, enes, refs):
            f.write(f"{r['directory']}\t{v:.10f}\t{e}\n")
        f.write("\n")
        f.write(fit_msg)

    return pdf_path, png_path, eos_summary


def suggest_refinement_from_results(results):
    converged = [r for r in results if r["status"] == "CONVERGED" and r["energy"] is not None]
    if len(converged) < 3:
        return "已收敛点过少，建议先在最低能附近继续补点后再拟合。"

    energies = []
    for r in converged:
        try:
            energies.append((Decimal(r["energy"]), r))
        except Exception:
            continue

    if len(energies) < 3:
        return "有效能量点过少，建议继续补点。"

    energies.sort(key=lambda x: x[0])
    best_r = energies[0][1]

    params = best_r["params"]
    if params:
        for key, val in params.items():
            vals = sorted({rr["params"].get(key) for rr in converged if key in rr["params"]})
            if vals and (abs(val - vals[0]) < 1e-10 or abs(val - vals[-1]) < 1e-10):
                return f"最低能点 {best_r['directory']} 落在参数 {key} 的扫描边界，建议扩展范围或局部加密。"

    return f"当前最低能目录为 {best_r['directory']}，建议围绕该点局部加密后再做进一步拟合。"


def write_lattice_optimization_summary(current_dir: Path, results):
    summary = current_dir / "lattice_optimization_summary.txt"
    suggestion = suggest_refinement_from_results(results)

    converged = [r for r in results if r["status"] == "CONVERGED" and r["energy"] is not None]
    with summary.open("w", encoding="utf-8") as f:
        f.write("Converged points used for lattice optimization:\n")
        for r in converged:
            f.write(f"{r['directory']}\t{r['energy']}\n")
        f.write("\nSuggestion:\n")
        f.write(suggestion + "\n")

    return summary


# =========================
# 是否继续生成新结构
# =========================
def ask_generate_new_poscars():
    print("\n是否需要继续产生新的 POSCAR 计算目录？")
    while True:
        s = input("请输入 yes 或 no: ").strip().lower()
        if s in ("yes", "no"):
            return s
        print("输入无效，请输入 yes 或 no。")


def ask_range():
    print("\n请输入新的晶格变化范围（以 1.000 为基准）")
    while True:
        raw = input("请输入最小值和最大值，例如：0.98 1.02\n").strip().split()
        if len(raw) != 2:
            print("请输入两个数字，例如：0.98 1.02")
            continue
        try:
            lo, hi = map(float, raw)
            if lo <= 0 or hi <= 0 or lo > hi:
                print("范围无效，请重新输入。")
                continue
            return lo, hi
        except ValueError:
            print("输入格式错误，请重新输入。")


def ask_num_points(lo: float, hi: float):
    print("\n请输入在该区间内需要使用的晶格变化个数（包含端点）")
    if abs(lo - hi) < 1e-12:
        print("由于最小值和最大值相等，此时整数必须输入 1。")
    while True:
        s = input("请输入整数，例如 5\n").strip()
        try:
            n = int(s)
            if abs(lo - hi) < 1e-12:
                if n != 1:
                    print("当最小值和最大值相等时，整数必须为 1，请重新输入。")
                    continue
                return n
            else:
                if n < 2:
                    print("当最小值和最大值不相等时，至少需要 2 个点，请重新输入。")
                    continue
                return n
        except ValueError:
            print("输入无效，请输入整数。")


def linspace_values(lo, hi, n):
    """
    生成缩放因子：
    1. 若 lo != hi，则生成包含端点的 n 个点
    2. 若 lo == hi，则只生成这一个点（且 n 必须为 1）
    3. 无论什么情况，都强制包含 1.000
    4. 最终按 SCALE_DECIMALS 位小数去重并排序
    """
    if abs(lo - hi) < 1e-12:
        if n != 1:
            raise ValueError("最小值和最大值相等时，点数必须为 1。")
        vals = [lo]
    else:
        if n < 2:
            raise ValueError("当最小值和最大值不相等时，点数必须至少为 2。")
        step = (hi - lo) / (n - 1)
        vals = [lo + i * step for i in range(n)]
        vals[0] = lo
        vals[-1] = hi

    # 强制加入 1.000
    vals.append(1.0)

    # 按目录命名精度去重，避免 0.9999999 / 1.0000001 之类重复
    fmt = f".{SCALE_DECIMALS}f"
    uniq = {}
    for v in vals:
        key = format(v, fmt)
        uniq[key] = float(key)

    # 升序排列，便于查看
    final_vals = sorted(uniq.values())
    return final_vals


def all_scale_tokens_are_one(dirname: str):
    vals = re.findall(r"_(-?\d+\.\d+)", dirname)
    if not vals:
        return False
    return all(abs(float(v) - 1.00) < 1e-8 for v in vals)


def find_reference_poscar(current_dir: Path):
    candidates = []
    for d in current_dir.iterdir():
        if is_scan_dir(d) and all_scale_tokens_are_one(d.name):
            poscar = d / "POSCAR"
            if poscar.is_file():
                candidates.append(poscar)

    if candidates:
        return sorted(candidates, key=lambda p: p.parent.name)[0]

    fallback = current_dir / "POSCAR"
    if fallback.is_file():
        return fallback

    raise FileNotFoundError("当前目录下找不到可用的参考 POSCAR。")


def ask_symmetry_mode():
    print("\n请选择对称标准化模式：")
    print("1. conventional  -> 标准 conventional cell（推荐）")
    print("2. refined       -> refined structure")
    print("3. primitive     -> primitive cell")
    print("4. none          -> 不做标准化，直接使用原始结构")

    choice_map = {
        "1": "conventional",
        "2": "refined",
        "3": "primitive",
        "4": "none",
    }

    while True:
        s = input("请输入编号 1-4: ").strip()
        if s in choice_map:
            selected = choice_map[s]
            print(f"已选择: {s} -> {selected}")
            return selected
        print("输入无效：请输入 1、2、3 或 4。")


def ask_symprec():
    print("\n请输入对称分析的 symprec（单位 Å）")
    print("建议值：0.01 或 0.001；若结构较噪声，可尝试 0.1")
    while True:
        s = input("请输入 symprec: ").strip()
        try:
            val = float(s)
            if val <= 0:
                print("symprec 必须是正数，请重新输入。")
                continue
            return val
        except ValueError:
            print("输入无效，请输入一个数字，例如 0.01。")


def ask_queue_name():
    print("\n请选择合适的计算队列（将写入 #BSUB -q）：")
    print("1. mem64   -> #BSUB -n 24")
    print("2. mem128  -> #BSUB -n 24")
    print("3. mem256  -> #BSUB -n 56")
    print("4. mem384  -> #BSUB -n 48")

    choice_map = {
        "1": "mem64",
        "2": "mem128",
        "3": "mem256",
        "4": "mem384",
    }

    while True:
        s = input("请输入编号 1-4: ").strip()
        if s in choice_map:
            selected = choice_map[s]
            print(f"已选择: {s} -> {selected}")
            return selected
        print("输入无效：请输入 1、2、3 或 4。")


def ask_kspacing():
    print("请输入 reciprocal-space spacing，单位是 Å^-1；reciprocal lattice vectors 包含 2π")
    print("结构优化建议：半导体 L_i*N_i≈15，kspacing≈0.419（建议 0.42）")
    print("结构优化建议：金属 L_i*N_i≈25，kspacing≈0.251（建议 0.25）；数值越小 mesh 越密")
    while True:
        s = input("请输入 reciprocal-space spacing: ").strip()
        try:
            val = float(s)
            if val <= 0:
                print("输入必须是正数，请重新输入。")
                continue
            return val
        except ValueError:
            print("输入无效，请输入一个数字，例如半导体 0.42 或金属 0.25。")



# =========================
# POSCAR 输入文件发现与目录命名
# =========================
def clean_formula_string(s: str) -> str:
    """Clean formula strings so that they are safe for directory names."""
    s = s.strip().replace(" ", "")
    s = re.sub(r"[^A-Za-z0-9+\-\.]", "", s)
    return s if s else "UNKNOWN"


def parse_workdir_name(filename: str) -> str:
    """
    Parse a Materials-Project-style POSCAR filename and generate a workdir name.

    Examples
    --------
    POSCAR_Cu_only_mp-1059259_Cu      -> mp-1059259_Cu
    POSCAR_CuP_only_mp-7540_Cu 3 P    -> mp-7540_Cu3P
    POSCAR_Au_only_mp-81_Au           -> mp-81_Au
    """
    parts = filename.split("_")
    mp_idx = None
    for i, p in enumerate(parts):
        if re.fullmatch(r"mp-\d+", p):
            mp_idx = i
            break

    if mp_idx is None:
        stem = Path(filename).stem
        stem = re.sub(r"^POSCAR[_\-]*", "", stem)
        stem = clean_formula_string(stem)
        if stem:
            return stem
        raise ValueError(f"无法从文件名中解析工作目录名: {filename}")

    mpid = parts[mp_idx]
    formula = "_".join(parts[mp_idx + 1:]).strip()
    formula = clean_formula_string(formula)
    return f"{mpid}_{formula}"


def find_input_poscar_jobs(current_dir: Path):
    """
    Find input POSCAR files.

    Priority:
    1. If a plain POSCAR exists, use it and generate scan directories directly
       under current_dir. This preserves the old single-reference workflow.
    2. Otherwise, use all files whose names start with POSCAR_ and create one
       root workdir for each file, following the v3 workflow.

    Files such as POSCAR-out are intentionally ignored.
    """
    plain_poscar = current_dir / "POSCAR"
    if plain_poscar.is_file():
        return [(plain_poscar, current_dir, "POSCAR")]

    poscar_files = sorted(
        p for p in current_dir.iterdir()
        if p.is_file() and p.name.startswith("POSCAR_")
    )

    jobs = []
    for p in poscar_files:
        workdir_name = parse_workdir_name(p.name)
        jobs.append((p, current_dir / workdir_name, workdir_name))

    if jobs:
        return jobs

    raise FileNotFoundError(
        "当前目录下找不到可用的参考 POSCAR。\n"
        "脚本会优先读取名为 POSCAR 的文件；若没有 POSCAR，则读取所有以 POSCAR_ 开头的文件，"
        "例如 POSCAR_Au_only_mp-81_Au。"
    )


def analyze_existing_scan_dirs(scan_root: Path, label: str = None):
    """Analyze existing scan directories under a given root directory."""
    scan_dirs = sorted([d for d in scan_root.iterdir() if is_scan_dir(d)], key=lambda x: x.name)
    if not scan_dirs:
        if label:
            print(f"{label}: 没有找到已有的晶格参数变化目录，跳过已有结果分析。")
        return []

    prefix = f"{label}: " if label else ""
    print(f"{prefix}找到 {len(scan_dirs)} 个已有晶格参数变化目录，开始分析收敛性...\n")
    results = []
    for d in scan_dirs:
        r = analyze_convergence(d)
        results.append(r)
        print(f"{prefix}{r['directory']}: {r['status']} | {r['reason']}")
        if r["status"] == "CONVERGED":
            print(f"  E0 = {r['energy']}")

    conv_file, energy_file = write_analysis_reports(scan_root, results)
    lattice_file, volume_file = write_energy_vs_lattice_and_volume(scan_root, results)

    crystal_system_for_fit = None
    try:
        ref_poscar = scan_root / "POSCAR"
        if ref_poscar.is_file():
            ref_structure = Structure.from_file(str(ref_poscar))
            sga_fit = SpacegroupAnalyzer(ref_structure, symprec=0.01, angle_tolerance=5)
            crystal_system_for_fit = sga_fit.get_crystal_system()
    except Exception:
        crystal_system_for_fit = None

    pdf_path, png_path, eos_file = try_eos_fit_and_plot(
        scan_root,
        results,
        crystal_system_for_fit=crystal_system_for_fit,
    )
    opt_file = write_lattice_optimization_summary(scan_root, results)

    print(f"\n{prefix}收敛报告已写入: {conv_file}")
    print(f"{prefix}收敛能量报告已写入: {energy_file}")
    print(f"{prefix}能量-晶格常数数据已写入: {lattice_file}")
    print(f"{prefix}能量-体积数据已写入: {volume_file}")
    if pdf_path:
        print(f"{prefix}能量-体积 PDF 图片已写入: {pdf_path}")
    if png_path:
        print(f"{prefix}能量-体积 PNG 图片已写入: {png_path}")
    if eos_file:
        print(f"{prefix}EOS 拟合摘要已写入: {eos_file}")
    print(f"{prefix}晶格优化建议已写入: {opt_file}")

    return results


def main():
    current_dir = Path.cwd()
    print(f"当前工作目录: {current_dir}\n")

    # 先分析当前目录下已有的旧式扫描目录，例如 a_1.000。
    # 如果当前目录只有 POSCAR_... 输入文件而没有 POSCAR，则后面会在各自 mp-xxx_formula 子目录中生成扫描目录。
    analyze_existing_scan_dirs(current_dir)

    gen_new = ask_generate_new_poscars()
    if gen_new == "no":
        print("\n不产生新的 POSCAR，程序结束。")
        return

    try:
        input_jobs = find_input_poscar_jobs(current_dir)
    except Exception as e:
        print(f"\n无法找到用于继续生成结构的参考 POSCAR：{e}")
        return

    if len(input_jobs) == 1 and input_jobs[0][1] == current_dir:
        print(f"\n使用参考 POSCAR: {input_jobs[0][0]}")
    else:
        print(f"\n找到 {len(input_jobs)} 个以 POSCAR_ 开头的输入文件，将分别建立计算目录：")
        for src, root_workdir, workdir_name in input_jobs:
            print(f"  {src.name}  ->  {root_workdir.name}/")

    lo, hi = ask_range()
    npts = ask_num_points(lo, hi)
    new_scale_factors = linspace_values(lo, hi, npts)

    print("\n将使用以下晶格缩放因子（已确保包含 1.000）：")
    print(", ".join(format(x, f".{SCALE_DECIMALS}f") for x in new_scale_factors))

    print("\n生成新的输入文件时，继续使用对称性处理。")
    sym_mode = ask_symmetry_mode()
    symprec = ask_symprec()
    kspacing_target = ask_kspacing()
    queue_name = ask_queue_name()

    print("\n是否提交新产生目录下的作业？")
    while True:
        submit_new = input("请输入 yes 或 no: ").strip().lower()
        if submit_new in ("yes", "no"):
            break
        print("输入无效，请输入 yes 或 no。")

    submitted_jobs = []
    total_created = 0
    total_skipped_existing = 0
    failed_jobs = []

    for src_poscar, root_workdir, workdir_name in input_jobs:
        print("\n" + "=" * 80)
        print(f"处理输入 POSCAR: {src_poscar.name}")
        print(f"计算根目录: {root_workdir}")
        print("=" * 80)

        try:
            root_workdir.mkdir(exist_ok=True)

            # 若输入文件不是根目录下的标准 POSCAR，则复制一份原始输入文件，便于追踪来源。
            if src_poscar.parent.resolve() != root_workdir.resolve():
                shutil.copy2(src_poscar, root_workdir / src_poscar.name)

            base_structure = Structure.from_file(str(src_poscar))
            standardized_structure, symm_info = standardize_structure(
                base_structure, mode=sym_mode, symprec=symprec
            )

            # 在每个材料根目录下写入标准化后的 POSCAR，方便后续检查和继续计算。
            Poscar(standardized_structure).write_file(str(root_workdir / "POSCAR"))

            print_standardization_change_report(
                base_structure,
                standardized_structure,
                mode=sym_mode,
                symprec=symprec,
            )

            # 如果该材料根目录下已经有旧扫描目录，则顺便分析。
            analyze_existing_scan_dirs(root_workdir, label=workdir_name)

        except Exception as e:
            print(f"[失败] {src_poscar.name}: 标准化或读取结构失败：{e}")
            failed_jobs.append((src_poscar.name, str(e)))
            continue

        crystal_system = symm_info.get("crystal_system", "unknown")
        indep_params = get_independent_parameters(crystal_system)
        combos = generate_parameter_combinations(indep_params, new_scale_factors)

        print(f"\n标准化后晶系: {crystal_system}")
        print(f"独立参数: {indep_params}")
        print(f"将要考虑的新组合数: {len(combos)}\n")

        created = 0
        skipped_existing = 0

        for label, scale_dict in combos:
            case_dir = root_workdir / label

            if case_dir.exists():
                print(f"[跳过] {workdir_name}/{label} 已存在，不重复生成。")
                skipped_existing += 1
                total_skipped_existing += 1
                continue

            try:
                case_dir.mkdir(exist_ok=False)

                scaled_structure = build_scaled_structure_by_params(
                    standardized_structure, crystal_system, scale_dict
                )
                scaled_poscar_path = case_dir / "POSCAR"
                Poscar(scaled_structure).write_file(str(scaled_poscar_path))

                write_incar(case_dir)
                write_kpoints(case_dir, scaled_structure, kspacing_target)
                build_potcar_from_poscar(case_dir, scaled_poscar_path)
                write_lsf_script(case_dir, queue_name)

                created += 1
                total_created += 1
                print(f"[生成] {workdir_name}/{label}")

                if submit_new == "yes":
                    job_id = submit_job_with_bsub(case_dir)
                    rel_label = str(case_dir.relative_to(current_dir)) if case_dir.is_relative_to(current_dir) else str(case_dir)
                    submitted_jobs.append((rel_label, job_id))
                    print(f"[提交] {workdir_name}/{label} -> Job ID {job_id}")

            except Exception as e:
                print(f"[失败] {workdir_name}/{label}: {e}")
                failed_jobs.append((f"{workdir_name}/{label}", str(e)))

        print(f"\n{workdir_name} 处理完成。")
        print(f"  新生成目录数: {created}")
        print(f"  已存在而跳过的目录数: {skipped_existing}")

    if submit_new == "yes" and submitted_jobs:
        job_summary = current_dir / "submitted_job_ids_new.txt"
        with job_summary.open("w", encoding="utf-8") as f:
            f.write("Directory\tJobID\n")
            for dirname, jobid in submitted_jobs:
                f.write(f"{dirname}\t{jobid}\n")
        print(f"\n新提交作业汇总已写入: {job_summary}")

    print("\n全部处理完成。")
    print(f"新生成目录总数: {total_created}")
    print(f"已存在而跳过的目录总数: {total_skipped_existing}")
    print(f"失败项总数: {len(failed_jobs)}")

    if failed_jobs:
        print("\n失败列表：")
        for name, msg in failed_jobs:
            print(f"- {name}: {msg}")


if __name__ == "__main__":
    main()
