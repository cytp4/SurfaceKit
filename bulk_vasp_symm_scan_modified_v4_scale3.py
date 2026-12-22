#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import math
import shutil
import subprocess
import itertools
from pathlib import Path

from pymatgen.core import Structure, Lattice
from pymatgen.io.vasp import Poscar
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer


# =========================
# 用户可修改参数
# =========================
POTCAR_ROOT = Path("/share/home/USER/soft/potpaw_PBE.64")
ENCUT = 400

# 若你想强制指定某些元素使用特定 POTCAR，可在这里手动添加
USER_POTCAR_MAP = {
    # "Ti": "Ti_pv",
    # "Ga": "Ga_d",
}

# 目录名称中晶格缩放因子保留的小数位数。
# 例如 1.025 会写成 a_1.025，而不是 a_1.02。
SCALE_DECIMALS = 3


# =========================
# 基础工具
# =========================
def clean_formula_string(s: str) -> str:
    s = s.strip().replace(" ", "")
    s = re.sub(r"[^A-Za-z0-9+\-\.]", "", s)
    return s if s else "UNKNOWN"


def parse_workdir_name(filename: str) -> str:
    """
    例如:
      POSCAR_Cu_only_mp-1059259_Cu -> mp-1059259_Cu
      POSCAR_CuP_only_mp-7540_Cu 3 P -> mp-7540_Cu3P
    """
    parts = filename.split("_")
    mp_idx = None
    for i, p in enumerate(parts):
        if re.fullmatch(r"mp-\d+", p):
            mp_idx = i
            break

    if mp_idx is None:
        raise ValueError(f"无法从文件名中解析 mp 编号: {filename}")

    mpid = parts[mp_idx]
    formula = "_".join(parts[mp_idx + 1:]).strip()
    formula = clean_formula_string(formula)
    return f"{mpid}_{formula}"


def choose_potcar_folder(element: str) -> str:
    """
    通用 POTCAR 选择策略：
    1. 若 USER_POTCAR_MAP 中指定，则优先使用
    2. 否则优先同名标准势
    3. 再尝试若干常见后缀
    """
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
    """
    使用包含 2*pi 的 reciprocal_lattice 生成 Gamma-centered mesh
    spacing 单位为 Å^-1
    """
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
            f"作业提交后未生成 out 文件。\n"
            f"stdout: {result.stdout}\n"
            f"stderr: {result.stderr}"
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
        f"已生成 out 文件，但未能解析到 Job ID。\n"
        f"out 内容:\n{content}\n"
        f"stdout:\n{result.stdout}\n"
        f"stderr:\n{result.stderr}"
    )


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


def ask_yes_no(prompt: str) -> str:
    while True:
        s = input(prompt).strip().lower()
        if s in ("yes", "no"):
            return s
        print("输入无效，请输入 yes 或 no。")


def _scale_label_value(v: float) -> str:
    return f"{v:.{SCALE_DECIMALS}f}"


def _deduplicate_scale_factors(vals):
    """
    按 SCALE_DECIMALS 位小数去重，避免 1.020 和 1.02 生成同一个目录。
    返回按数值从大到小排列的 float 列表。
    """
    uniq = {}
    duplicated = []
    for v in vals:
        key = _scale_label_value(v)
        if key in uniq:
            duplicated.append((v, key))
            continue
        uniq[key] = float(key)

    if duplicated:
        print("\n[提醒] 以下缩放因子在目录命名精度下重复，已自动去重：")
        for raw_v, key in duplicated:
            print(f"  {raw_v} -> {key}")

    return sorted(uniq.values(), reverse=True)


def ask_scale_factors():
    print("\n是否使用默认晶格缩放因子？")
    print("默认值为：1.030, 1.020, 1.010, 1.000, 0.990, 0.980, 0.970")
    ans = ask_yes_no("输入 yes 使用默认值，输入 no 自定义: ")

    if ans == "yes":
        return [1.030, 1.020, 1.010, 1.000, 0.990, 0.980, 0.970]

    while True:
        raw = input("请输入缩放因子，用空格分隔，例如：1.025 1.020 1.015 1.010 1.000\n").strip()
        if not raw:
            print("输入不能为空，请重新输入。")
            continue
        try:
            vals = [float(x) for x in raw.split()]
            if any(v <= 0 for v in vals):
                print("所有缩放因子都必须为正数，请重新输入。")
                continue
            vals = _deduplicate_scale_factors(vals)
            if not vals:
                print("没有有效缩放因子，请重新输入。")
                continue
            print("\n将使用以下缩放因子：")
            print(", ".join(_scale_label_value(v) for v in vals))
            return vals
        except ValueError:
            print("输入格式错误，请重新输入。")




def ask_queue_name():
    print("\n请选择合适的计算队列（将写入 #BSUB -q）：")
    print("1. mem64   -> #BSUB -n 24")
    print("2. mem128  -> #BSUB -n 24")
    print("3. mem256  -> #BSUB -n 56")
    print("4. mem384  -> #BSUB -n 48")

    mapping = {
        "1": "mem64",
        "2": "mem128",
        "3": "mem256",
        "4": "mem384",
    }

    while True:
        s = input("请输入编号 1-4: ").strip()
        if s in mapping:
            return mapping[s]
        print("输入无效：请输入 1、2、3 或 4。")


def ask_auto_submit():
    print("\n是否自动提交作业？选项：yes / no")
    return ask_yes_no("请输入 yes 或 no: ")


def ask_symmetry_mode():
    print("\n请选择对称标准化模式：")
    print("1. conventional  -> 标准 conventional cell（推荐）")
    print("2. refined       -> refined structure")
    print("3. primitive     -> primitive cell")
    print("4. none          -> 不做标准化，直接使用原始结构")

    mapping = {
        "1": "conventional",
        "2": "refined",
        "3": "primitive",
        "4": "none",
    }

    while True:
        s = input("请输入编号 1-4: ").strip()
        if s in mapping:
            return mapping[s]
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


def write_structure_info(workdir: Path, original: Structure, standardized: Structure, info: dict):
    info_file = workdir / "structure_info.txt"
    with info_file.open("w", encoding="utf-8") as f:
        f.write("Original formula: " + original.composition.formula + "\n")
        f.write("Standardized formula: " + standardized.composition.formula + "\n")
        for k, v in info.items():
            f.write(f"{k}: {v}\n")
        f.write(f"Original lattice abc: {original.lattice.abc}\n")
        f.write(f"Original lattice angles: {original.lattice.angles}\n")
        f.write(f"Standardized lattice abc: {standardized.lattice.abc}\n")
        f.write(f"Standardized lattice angles: {standardized.lattice.angles}\n")


def write_scan_info(root_dir: Path, crystal_system: str, indep_params, scale_factors):
    with (root_dir / "scan_info.txt").open("w", encoding="utf-8") as f:
        f.write(f"Crystal system: {crystal_system}\n")
        f.write(f"Independent scan parameters: {indep_params}\n")
        f.write("Scale factors used:\n")
        for x in scale_factors:
            f.write(f"{x:.{SCALE_DECIMALS}f}\n")


def get_independent_parameters(crystal_system: str):
    """
    返回该晶系需要组合扫描的独立参数。
    """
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
    """
    按晶系和独立参数组合构造新结构。
    scale_dict 例如：
      cubic: {"a": 1.01}
      tetragonal: {"a": 1.01, "c": 0.99}
      orthorhombic: {"a":1.01, "b":1.00, "c":0.99}
      monoclinic/triclinic: {"iso": 1.01}
    """
    lat = structure.lattice
    a, b, c = lat.abc
    alpha, beta, gamma = lat.angles
    cs = crystal_system.lower()

    new_a, new_b, new_c = a, b, c

    if "iso" in scale_dict:
        sf = scale_dict["iso"]
        new_a = a * sf
        new_b = b * sf
        new_c = c * sf

    elif cs == "cubic":
        sf_a = scale_dict.get("a", 1.0)
        new_a = a * sf_a
        new_b = b * sf_a
        new_c = c * sf_a

    elif cs in ("tetragonal", "hexagonal", "trigonal"):
        sf_a = scale_dict.get("a", 1.0)
        sf_c = scale_dict.get("c", 1.0)
        new_a = a * sf_a
        new_b = b * sf_a
        new_c = c * sf_c

    elif cs == "orthorhombic":
        sf_a = scale_dict.get("a", 1.0)
        sf_b = scale_dict.get("b", 1.0)
        sf_c = scale_dict.get("c", 1.0)
        new_a = a * sf_a
        new_b = b * sf_b
        new_c = c * sf_c

    else:
        sf = scale_dict.get("iso", 1.0)
        new_a = a * sf
        new_b = b * sf
        new_c = c * sf

    new_lattice = Lattice.from_parameters(new_a, new_b, new_c, alpha, beta, gamma)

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
    """
    根据独立参数生成所有组合。
    返回 [(label, scale_dict), ...]

    关键修正：
    1. 目录标签使用 SCALE_DECIMALS 位小数，默认 3 位。
       例如 1.025 -> a_1.025，而不是 a_1.02。
    2. 按最终目录标签去重，避免不同缩放因子因为格式化精度不足写入同一目录。
    """
    combinations = []
    seen_labels = set()

    for vals in itertools.product(scale_factors, repeat=len(indep_params)):
        scale_dict = dict(zip(indep_params, vals))
        label_parts = [f"{p}_{scale_dict[p]:.{SCALE_DECIMALS}f}" for p in indep_params]
        label = "_".join(label_parts)

        if label in seen_labels:
            print(f"[提醒] 跳过重复目录标签: {label}")
            continue

        seen_labels.add(label)
        combinations.append((label, scale_dict))

    return combinations


def main():
    if not POTCAR_ROOT.is_dir():
        print(f"错误：POTCAR 根目录不存在: {POTCAR_ROOT}")
        return

    kspacing_target = ask_kspacing()
    scale_factors = ask_scale_factors()
    sym_mode = ask_symmetry_mode()
    symprec = ask_symprec()
    queue_name = ask_queue_name()
    auto_submit = ask_auto_submit()

    current_dir = Path.cwd()
    poscar_files = sorted(
        [p for p in current_dir.iterdir() if p.is_file() and p.name.startswith("POSCAR")]
    )

    if not poscar_files:
        print("当前目录下没有找到以 POSCAR 开头的文件。")
        return

    print(f"\n当前目录: {current_dir}")
    print(f"找到 {len(poscar_files)} 个 POSCAR 文件，开始处理...\n")

    success_cases = 0
    failed = []
    submitted_jobs = []

    for src in poscar_files:
        try:
            workdir_name = parse_workdir_name(src.name)
            root_workdir = current_dir / workdir_name
            root_workdir.mkdir(exist_ok=True)

            # 保留原始文件
            shutil.copy2(src, root_workdir / src.name)

            # 原始结构
            original_structure = Structure.from_file(str(src))

            # 对称标准化
            standardized_structure, symm_info = standardize_structure(
                original_structure, mode=sym_mode, symprec=symprec
            )

            # 主目录写标准化后的 POSCAR
            Poscar(standardized_structure).write_file(str(root_workdir / "POSCAR"))
            write_structure_info(root_workdir, original_structure, standardized_structure, symm_info)

            crystal_system = symm_info.get("crystal_system", "unknown")
            indep_params = get_independent_parameters(crystal_system)
            write_scan_info(root_workdir, crystal_system, indep_params, scale_factors)

            combos = generate_parameter_combinations(indep_params, scale_factors)

            print(f"[信息] {src.name} -> 晶系: {crystal_system}, 独立参数: {indep_params}, 组合数: {len(combos)}")

            for label, scale_dict in combos:
                case_dir = root_workdir / label
                case_dir.mkdir(exist_ok=True)

                # 已有 OUTCAR 则跳过
                if (case_dir / "OUTCAR").is_file():
                    print(f"[跳过] {workdir_name}/{label} | 已存在 OUTCAR")
                    continue

                scaled_structure = build_scaled_structure_by_params(
                    standardized_structure, crystal_system, scale_dict
                )
                scaled_poscar_path = case_dir / "POSCAR"
                Poscar(scaled_structure).write_file(str(scaled_poscar_path))

                write_incar(case_dir)
                write_kpoints(case_dir, scaled_structure, kspacing_target)
                build_potcar_from_poscar(case_dir, scaled_poscar_path)
                write_lsf_script(case_dir, queue_name)

                if auto_submit == "yes":
                    job_id = submit_job_with_bsub(case_dir)
                    submitted_jobs.append((f"{workdir_name}/{label}", job_id))
                    print(f"[成功并提交] {src.name} -> {workdir_name}/{label} | Job ID = {job_id}")
                else:
                    print(f"[成功] {src.name} -> {workdir_name}/{label}")

                success_cases += 1

        except Exception as e:
            print(f"[失败] {src.name}")
            print(f"       原因: {e}")
            failed.append((src.name, str(e)))

    if auto_submit == "yes":
        job_summary = current_dir / "submitted_job_ids.txt"
        with job_summary.open("w", encoding="utf-8") as f:
            f.write("Directory\tJobID\n")
            for dirname, jobid in submitted_jobs:
                f.write(f"{dirname}\t{jobid}\n")
        print(f"\n作业 ID 汇总已写入: {job_summary}")

    print("\n处理完成。")
    print(f"成功生成的计算案例数: {success_cases}")
    print(f"失败的原始 POSCAR 文件数: {len(failed)}")

    if auto_submit == "yes" and submitted_jobs:
        print("\n已提交的作业：")
        for dirname, jobid in submitted_jobs:
            print(f"{dirname} -> Job ID {jobid}")

    if failed:
        print("\n失败列表：")
        for name, msg in failed:
            print(f"- {name}: {msg}")


if __name__ == "__main__":
    main()
