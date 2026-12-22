#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path
from itertools import combinations
import csv
from collections import Counter

import pandas as pd
from mp_api.client import MPRester

from pymatgen.symmetry.analyzer import SpacegroupAnalyzer


# ============================================================
# 用户输入部分
# ============================================================

def get_input_elements():
    """读取用户输入的元素列表，支持任意多个元素（包括 5 组元及以上）。"""
    while True:
        raw = input(
            "请输入目标元素（用空格或逗号分隔，例如: Cu P O 或 Cu, P, O）: "
        ).strip()

        if not raw:
            print("输入不能为空，请重新输入。")
            continue

        elems = raw.replace(",", " ").split()
        elems = [e.strip() for e in elems if e.strip()]

        # 去重并保持输入顺序
        unique_elems = []
        for e in elems:
            if e not in unique_elems:
                unique_elems.append(e)

        if len(unique_elems) == 0:
            print("没有识别到有效元素，请重新输入。")
            continue

        return unique_elems


def get_energy_max():
    """读取 energy_above_hull 最大值，最小值固定为 0。"""
    print("\n请输入 energy_above_hull 的最大值 e_max（最小值默认 0）")
    print("提示：e_max 需为 0 到 0.5 之间的数字")

    while True:
        try:
            e_max = float(input("请输入最大值 e_max: ").strip())
        except ValueError:
            print("输入必须是数字，请重新输入。")
            continue

        if not (0 <= e_max <= 0.5):
            print("错误：e_max 必须在 0 到 0.5 之间。")
            continue

        return e_max


def get_num_sites_max():
    """读取 num_sites 最大值，要求 1 到 200。"""
    print("\n请输入体系所包含的最大原子数目 num_sites（要求 1 到 200）")
    while True:
        try:
            nmax = int(input("请输入 num_sites 最大值: ").strip())
        except ValueError:
            print("输入必须是整数，请重新输入。")
            continue

        if not (1 <= nmax <= 200):
            print("错误：num_sites 最大值必须在 1 到 200 之间。")
            continue

        return nmax


# ============================================================
# 基础工具函数
# ============================================================

def sanitize_formula(formula):
    """处理公式字符串，便于保存为文件名。"""
    return str(formula).replace("/", "_").replace(" ", "")


def generate_nonempty_subsets(elements):
    """
    生成输入元素的所有非空子集，保持输入顺序。
    例如 ['Cu', 'P', 'O'] ->
    [('Cu',), ('P',), ('O',), ('Cu','P'), ('Cu','O'), ('P','O'), ('Cu','P','O')]
    """
    subsets = []
    n = len(elements)
    for r in range(1, n + 1):
        subsets.extend(combinations(elements, r))
    return subsets


def make_group_name(subset):
    """
    由元素子集生成 group 名称。
    ('Cu',) -> Cu_only
    ('Cu','P') -> Cu-P_only
    ('Cu','P','O') -> Cu-P-O_only
    """
    return f"{'-'.join(subset)}_only"


def subset_to_chemsys(subset):
    """
    生成 MP 查询用的 chemsys 字符串。
    ('Cu',) -> Cu
    ('Cu','P') -> Cu-P
    ('Cu','P','O') -> Cu-P-O
    """
    return "-".join(subset)


def fmt_float(x, ndigits=10):
    """统一格式化浮点数，避免输出过乱。"""
    try:
        if x is None:
            return ""
        return f"{float(x):.{ndigits}f}"
    except Exception:
        return str(x)


def composition_as_element_count_string(structure):
    """输出类似 Au:2,Te:1 的组成字符串。"""
    comp = structure.composition.get_el_amt_dict()
    parts = []
    for el in sorted(comp.keys()):
        amount = comp[el]
        if abs(amount - int(amount)) < 1e-8:
            amount_str = str(int(amount))
        else:
            amount_str = fmt_float(amount, 6)
        parts.append(f"{el}:{amount_str}")
    return "; ".join(parts)


def element_list_string(structure):
    """返回结构中所含元素列表，例如 Au,Te。"""
    return ",".join(str(el) for el in structure.composition.elements)


# ============================================================
# POSCAR / structure 信息分析
# ============================================================

def get_symmetry_data(structure, symprec=0.01):
    """
    用 pymatgen/Spglib 分析空间群、晶系、primitive cell 和 conventional cell。
    如果严格 symprec 失败，则返回 warning。
    """
    warning = ""
    try:
        sga = SpacegroupAnalyzer(structure, symprec=symprec, angle_tolerance=5)
        primitive = sga.get_primitive_standard_structure()
        conventional = sga.get_conventional_standard_structure()

        return {
            "space_group_symbol": sga.get_space_group_symbol(),
            "space_group_number": sga.get_space_group_number(),
            "crystal_system": sga.get_crystal_system(),
            "lattice_type": sga.get_lattice_type(),
            "primitive_structure": primitive,
            "conventional_structure": conventional,
            "symmetry_warning": warning,
        }
    except Exception as exc:
        return {
            "space_group_symbol": "unknown",
            "space_group_number": "unknown",
            "crystal_system": "unknown",
            "lattice_type": "unknown",
            "primitive_structure": None,
            "conventional_structure": None,
            "symmetry_warning": f"symmetry analysis failed: {exc}",
        }


def estimate_poscar_cell_type(poscar_natoms, primitive_natoms, conventional_natoms):
    """
    粗略判断 POSCAR 是 primitive cell、conventional cell 还是 supercell/non-primitive cell。

    注意：这是基于原子数的诊断判断，不是严格数学证明。
    对有序化超胞、低对称畸变、部分占位、磁性结构等，需要结合具体结构再判断。
    """
    if primitive_natoms in (None, "", 0) or conventional_natoms in (None, "", 0):
        return "unknown", ""

    try:
        poscar_n = int(poscar_natoms)
        prim_n = int(primitive_natoms)
        conv_n = int(conventional_natoms)
    except Exception:
        return "unknown", ""

    multiplier = ""
    if prim_n > 0 and poscar_n % prim_n == 0:
        multiplier = poscar_n // prim_n

    is_primitive = poscar_n == prim_n
    is_conventional = poscar_n == conv_n

    if is_primitive and is_conventional:
        return "primitive_cell+conventional_cell", multiplier
    if is_primitive:
        return "primitive_cell", multiplier
    if is_conventional:
        return "conventional_cell", multiplier
    if isinstance(multiplier, int) and multiplier > 1:
        return f"supercell_or_nonprimitive_cell_{multiplier}x_primitive", multiplier

    return "nonstandard_or_unknown_cell", multiplier


def analyze_poscar_structure(structure, symprec=0.01):
    """提取用户希望在统计信息中看到的基本晶格与对称性信息。"""
    lat = structure.lattice
    a, b, c = lat.abc
    alpha, beta, gamma = lat.angles

    symm = get_symmetry_data(structure, symprec=symprec)
    primitive = symm["primitive_structure"]
    conventional = symm["conventional_structure"]

    primitive_natoms = len(primitive) if primitive is not None else ""
    conventional_natoms = len(conventional) if conventional is not None else ""

    primitive_formula = primitive.composition.reduced_formula if primitive is not None else ""
    conventional_formula = conventional.composition.reduced_formula if conventional is not None else ""

    cell_type, multiplier = estimate_poscar_cell_type(
        len(structure), primitive_natoms, conventional_natoms
    )

    data = {
        "poscar_num_atoms": len(structure),
        "poscar_elements": element_list_string(structure),
        "poscar_num_elements": len(structure.composition.elements),
        "poscar_composition": composition_as_element_count_string(structure),
        "poscar_formula_full": structure.composition.formula.replace(" ", ""),
        "poscar_formula_reduced": structure.composition.reduced_formula,
        "lattice_a": fmt_float(a),
        "lattice_b": fmt_float(b),
        "lattice_c": fmt_float(c),
        "angle_alpha": fmt_float(alpha),
        "angle_beta": fmt_float(beta),
        "angle_gamma": fmt_float(gamma),
        "cell_volume": fmt_float(structure.volume),
        "space_group_symbol": symm["space_group_symbol"],
        "space_group_number": symm["space_group_number"],
        "crystal_system": symm["crystal_system"],
        "lattice_type": symm["lattice_type"],
        "primitive_num_atoms": primitive_natoms,
        "primitive_formula_reduced": primitive_formula,
        "conventional_num_atoms": conventional_natoms,
        "conventional_formula_reduced": conventional_formula,
        "poscar_cell_type_estimate": cell_type,
        "supercell_multiplier_vs_primitive": multiplier,
        "symmetry_warning": symm["symmetry_warning"],
    }
    return data


# ============================================================
# 输出文件
# ============================================================

def write_readable_summary_csv(records, path):
    """
    写出阅读友好的 CSV。

    格式不是传统的一行一个材料的宽表，而是：
    POSCAR record 1
    Field,Value
    xxx,yyy

    POSCAR record 2
    Field,Value
    xxx,yyy

    这样每个 POSCAR 中间有空行，终端 more/cat 查看时更容易读。
    """
    sections = [
        ("Basic Materials Project information", [
            "group",
            "query_chemsys",
            "input_elements",
            "material_id",
            "formula",
            "elements_in_material",
            "num_elements_in_material",
            "energy_above_hull",
            "is_stable",
            "nsites",
        ]),
        ("Saved POSCAR file", [
            "poscar_filename",
            "save_directory",
        ]),
        ("POSCAR composition", [
            "poscar_num_atoms",
            "poscar_elements",
            "poscar_num_elements",
            "poscar_composition",
            "poscar_formula_full",
            "poscar_formula_reduced",
        ]),
        ("Lattice parameters of current POSCAR", [
            "lattice_a",
            "lattice_b",
            "lattice_c",
            "angle_alpha",
            "angle_beta",
            "angle_gamma",
            "cell_volume",
        ]),
        ("Symmetry information", [
            "space_group_symbol",
            "space_group_number",
            "crystal_system",
            "lattice_type",
            "symmetry_warning",
        ]),
        ("Primitive/conventional cell diagnosis", [
            "primitive_num_atoms",
            "primitive_formula_reduced",
            "conventional_num_atoms",
            "conventional_formula_reduced",
            "poscar_cell_type_estimate",
            "supercell_multiplier_vs_primitive",
        ]),
    ]

    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        for idx, rec in enumerate(records, start=1):
            writer.writerow([f"POSCAR record {idx}"])
            writer.writerow(["Field", "Value"])

            for section_name, keys in sections:
                writer.writerow([f"[{section_name}]", ""])
                for key in keys:
                    writer.writerow([key, rec.get(key, "")])

            # 每个 POSCAR 之间空一行
            writer.writerow([])


def write_readable_summary_txt(records, path):
    """额外写出 txt 版，便于 more/cat 直接阅读。"""
    with path.open("w", encoding="utf-8") as f:
        for idx, r in enumerate(records, start=1):
            f.write("=" * 88 + "\n")
            f.write(f"POSCAR record {idx}: {r.get('poscar_filename', '')}\n")
            f.write("=" * 88 + "\n")

            f.write("[Basic Materials Project information]\n")
            f.write(f"  group                         : {r.get('group', '')}\n")
            f.write(f"  query_chemsys                 : {r.get('query_chemsys', '')}\n")
            f.write(f"  material_id                   : {r.get('material_id', '')}\n")
            f.write(f"  formula                       : {r.get('formula', '')}\n")
            f.write(f"  elements_in_material          : {r.get('elements_in_material', '')}\n")
            f.write(f"  energy_above_hull             : {r.get('energy_above_hull', '')}\n")
            f.write(f"  is_stable                     : {r.get('is_stable', '')}\n")
            f.write(f"  nsites from MP summary         : {r.get('nsites', '')}\n")
            f.write("\n")

            f.write("[Saved POSCAR file]\n")
            f.write(f"  poscar_filename               : {r.get('poscar_filename', '')}\n")
            f.write(f"  save_directory                : {r.get('save_directory', '')}\n")
            f.write("\n")

            f.write("[POSCAR composition]\n")
            f.write(f"  poscar_num_atoms              : {r.get('poscar_num_atoms', '')}\n")
            f.write(f"  poscar_elements               : {r.get('poscar_elements', '')}\n")
            f.write(f"  poscar_num_elements           : {r.get('poscar_num_elements', '')}\n")
            f.write(f"  poscar_composition            : {r.get('poscar_composition', '')}\n")
            f.write(f"  poscar_formula_full           : {r.get('poscar_formula_full', '')}\n")
            f.write(f"  poscar_formula_reduced        : {r.get('poscar_formula_reduced', '')}\n")
            f.write("\n")

            f.write("[Lattice parameters of current POSCAR]\n")
            f.write(f"  a, b, c                       : {r.get('lattice_a', '')}, {r.get('lattice_b', '')}, {r.get('lattice_c', '')} Å\n")
            f.write(f"  alpha, beta, gamma            : {r.get('angle_alpha', '')}, {r.get('angle_beta', '')}, {r.get('angle_gamma', '')} degree\n")
            f.write(f"  volume                        : {r.get('cell_volume', '')} Å^3\n")
            f.write("\n")

            f.write("[Symmetry information]\n")
            f.write(f"  space group                   : {r.get('space_group_symbol', '')} ({r.get('space_group_number', '')})\n")
            f.write(f"  crystal system                : {r.get('crystal_system', '')}\n")
            f.write(f"  lattice type                  : {r.get('lattice_type', '')}\n")
            warning = r.get("symmetry_warning", "")
            if warning:
                f.write(f"  symmetry warning              : {warning}\n")
            f.write("\n")

            f.write("[Primitive/conventional cell diagnosis]\n")
            f.write(f"  atoms in primitive cell        : {r.get('primitive_num_atoms', '')}\n")
            f.write(f"  primitive reduced formula      : {r.get('primitive_formula_reduced', '')}\n")
            f.write(f"  atoms in conventional cell     : {r.get('conventional_num_atoms', '')}\n")
            f.write(f"  conventional reduced formula   : {r.get('conventional_formula_reduced', '')}\n")
            f.write(f"  POSCAR cell type estimate      : {r.get('poscar_cell_type_estimate', '')}\n")
            f.write(f"  multiplier vs primitive        : {r.get('supercell_multiplier_vs_primitive', '')}\n")
            f.write("\n\n")


def write_group_counts(subsets, group_counts, path):
    count_records = []
    for subset in subsets:
        group_name = make_group_name(subset)
        count_records.append({
            "group": group_name,
            "count": group_counts.get(group_name, 0)
        })

    count_df = pd.DataFrame(count_records)
    count_df.to_csv(path, index=False)
    return count_df


# ============================================================
# 主流程
# ============================================================

def main():
    print("=" * 80)
    print("Materials Project 通用 POSCAR 下载程序")
    print("功能：输出输入元素所有非空子集所对应的纯元素/化合物 POSCAR 文件")
    print("并生成结构、空间群、晶格参数、primitive/conventional cell 信息统计")
    print("=" * 80)

    elements = get_input_elements()
    e_max = get_energy_max()
    e_min = 0.0
    nmax = get_num_sites_max()

    print("\n你的输入参数如下：")
    print(f"目标元素: {elements}")
    print(f"energy_above_hull 范围: ({e_min}, {e_max})")
    print(f"num_sites 最大值: {nmax}")

    # 输出目录
    root_name = "mp_" + "-".join(elements) + "_subgroups"
    outdir = Path.cwd() / root_name
    outdir.mkdir(exist_ok=True)

    summary_records = []
    group_counts = {}

    # 用于避免同一个 material_id 重复写入
    saved_material_ids = set()

    subsets = generate_nonempty_subsets(elements)

    print("\n将分别查询以下 group：")
    for subset in subsets:
        print(f"  {make_group_name(subset)}")

    with MPRester() as mpr:
        for subset in subsets:
            group_name = make_group_name(subset)
            chemsys = subset_to_chemsys(subset)
            group_dir = outdir / group_name
            group_dir.mkdir(exist_ok=True)

            print(f"\n正在查询 {group_name} (chemsys = {chemsys}) ...")

            docs = mpr.materials.summary.search(
                chemsys=chemsys,
                energy_above_hull=(e_min, e_max),
                num_sites=(1, nmax),
                fields=[
                    "material_id",
                    "formula_pretty",
                    "energy_above_hull",
                    "is_stable",
                    "nsites",
                    "structure",
                ],
            )

            print(f"  找到 {len(docs)} 个条目")

            group_counts[group_name] = 0

            for d in docs:
                material_id = str(d.material_id)

                # 避免重复写入
                if material_id in saved_material_ids:
                    continue

                structure = d.structure
                species_list = [str(el) for el in structure.composition.elements]
                species_set = set(species_list)

                # 严格确保该材料的元素集合恰好等于当前 subset
                if species_set != set(subset):
                    continue

                formula = str(d.formula_pretty)
                safe_formula = sanitize_formula(formula)

                poscar_name = f"POSCAR_{group_name}_{material_id}_{safe_formula}"
                poscar_path = group_dir / poscar_name

                structure.to(filename=str(poscar_path), fmt="poscar")

                structure_info = analyze_poscar_structure(structure, symprec=0.01)

                record = {
                    "group": group_name,
                    "query_chemsys": chemsys,
                    "input_elements": ",".join(elements),
                    "material_id": material_id,
                    "formula": formula,
                    "elements_in_material": ",".join(subset),
                    "num_elements_in_material": len(subset),
                    "energy_above_hull": d.energy_above_hull,
                    "is_stable": d.is_stable,
                    "nsites": d.nsites,
                    "poscar_filename": poscar_name,
                    "save_directory": str(group_dir),
                }
                record.update(structure_info)

                summary_records.append(record)
                saved_material_ids.add(material_id)
                group_counts[group_name] += 1

    # 排序，方便查看
    if summary_records:
        summary_records = sorted(
            summary_records,
            key=lambda r: (
                r.get("num_elements_in_material", 0),
                r.get("group", ""),
                r.get("formula", ""),
                r.get("material_id", ""),
            )
        )

    # 1. 阅读友好 CSV：默认名字 materials_summary.csv
    readable_csv_path = outdir / "materials_summary.csv"
    write_readable_summary_csv(summary_records, readable_csv_path)

    # 2. 阅读友好 TXT：终端查看更清楚
    readable_txt_path = outdir / "materials_summary_readable.txt"
    write_readable_summary_txt(summary_records, readable_txt_path)

    # 3. 机器友好宽表 CSV：保留原来一行一个材料的结构，便于 pandas/excel 读取
    table_csv_path = outdir / "materials_summary_table.csv"
    if summary_records:
        df = pd.DataFrame(summary_records)
        df = df.drop_duplicates(subset=["material_id"]).sort_values(
            by=["num_elements_in_material", "group", "formula", "material_id"]
        )
    else:
        df = pd.DataFrame()
    df.to_csv(table_csv_path, index=False)

    # group 数量统计
    count_csv_path = outdir / "group_counts.csv"
    count_df = write_group_counts(subsets, group_counts, count_csv_path)

    # 空间群统计
    sg_counter = Counter()
    cell_type_counter = Counter()
    for r in summary_records:
        sg_label = f"{r.get('space_group_symbol', 'unknown')} ({r.get('space_group_number', 'unknown')})"
        sg_counter[sg_label] += 1
        cell_type_counter[r.get("poscar_cell_type_estimate", "unknown")] += 1

    sg_count_path = outdir / "space_group_counts.csv"
    sg_df = pd.DataFrame([
        {"space_group": sg, "count": count}
        for sg, count in sorted(sg_counter.items(), key=lambda x: (-x[1], x[0]))
    ])
    sg_df.to_csv(sg_count_path, index=False)

    cell_type_count_path = outdir / "poscar_cell_type_counts.csv"
    cell_type_df = pd.DataFrame([
        {"poscar_cell_type_estimate": ct, "count": count}
        for ct, count in sorted(cell_type_counter.items(), key=lambda x: (-x[1], x[0]))
    ])
    cell_type_df.to_csv(cell_type_count_path, index=False)

    print("\n" + "=" * 80)
    print("运行完成")
    print("=" * 80)
    print(f"共保存 {len(summary_records)} 个材料")
    print(f"输出根目录: {outdir}")
    print(f"阅读友好汇总 CSV: {readable_csv_path}")
    print(f"阅读友好汇总 TXT: {readable_txt_path}")
    print(f"机器友好宽表 CSV: {table_csv_path}")
    print(f"group 统计文件: {count_csv_path}")
    print(f"空间群统计文件: {sg_count_path}")
    print(f"POSCAR cell 类型统计文件: {cell_type_count_path}")

    print("\n不同 group 的材料数量统计如下：")
    for _, row in count_df.iterrows():
        print(f"  {row['group']}: {row['count']}")

    if sg_counter:
        print("\n空间群统计如下：")
        for sg, count in sorted(sg_counter.items(), key=lambda x: (-x[1], x[0])):
            print(f"  {sg}: {count}")

    if cell_type_counter:
        print("\nPOSCAR 结构类型粗略统计如下：")
        for ct, count in sorted(cell_type_counter.items(), key=lambda x: (-x[1], x[0])):
            print(f"  {ct}: {count}")

    if len(summary_records) == 0:
        print("\n没有找到满足条件的材料。")


if __name__ == "__main__":
    main()
