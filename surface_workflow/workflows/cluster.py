from __future__ import annotations

import csv
import importlib.util
import json
import os
import re
import sys
from contextlib import contextmanager
from pathlib import Path
from typing import Any

from ..legacy import runtime_resource_root
from ..parsing import generate_nonempty_subsets, parse_elements
from ..project import Project
from ..summary import append_summary_csv, write_workflow_json
from ..vasp import prepare_vasp_package


COMBO_ALL = "all"
COMBO_COMPOUNDS = "compounds"
COMBO_CONTAINING = "containing"


def _repo_root() -> Path:
    return runtime_resource_root()


def _legacy_cluster() -> Any:
    path = _repo_root() / "clusters_generic.py"
    if not path.is_file():
        raise FileNotFoundError(f"Legacy cluster script not found: {path}")
    name = "surfacekit_clusters_generic"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, str(path))
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot import legacy cluster script: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@contextmanager
def _pushd(path: Path):
    old = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(old)


def _record_task_or_warning(project: Project, task_type: str, name: str, status: str, **kwargs: Any) -> str:
    try:
        db = project.db()
        try:
            db.record_task(task_type, name, status, **kwargs)
        finally:
            db.close()
        return ""
    except Exception as exc:
        return f"Workflow task record was not written: {exc}"


def _combo_to_label(combo: tuple[str, ...] | str) -> str:
    if isinstance(combo, str):
        return combo
    return "-".join(combo)


def select_cluster_combinations(elements: list[str], mode: str = COMBO_ALL, containing: str | None = None) -> list[str]:
    combos = [_combo_to_label(c) for c in generate_nonempty_subsets(elements)]
    normalized = (mode or COMBO_ALL).strip().lower()
    if normalized in {"all", "all_possible", "possible"}:
        return combos
    if normalized in {"compound", "compounds", "multi", "multi_element"}:
        return [c for c in combos if "-" in c]
    if normalized in {"containing", "contains", "specific"}:
        wanted = set(parse_elements(containing or ""))
        return [c for c in combos if wanted.issubset(set(c.split("-")))]
    explicit = [x.strip() for x in re.split(r"[\s,;]+", mode) if x.strip()]
    if explicit:
        valid = set(combos)
        bad = [x for x in explicit if x not in valid]
        if bad:
            raise ValueError(f"Unknown cluster combination(s): {', '.join(bad)}. Valid: {', '.join(combos)}")
        return explicit
    return combos


def parse_cluster_sizes(combos: list[str], sizes: str) -> dict[str, list[int]]:
    legacy = _legacy_cluster()
    return legacy.parse_sizes_mapping(combos, sizes)


def _formula_elements_from_name(path: Path) -> set[str]:
    name = path.stem
    # Cu-P style.
    if "-" in name:
        return set(parse_elements(name.replace("-", " ")))
    # Cu3P2 style.
    elems = re.findall(r"([A-Z][a-z]?)(?:\d*(?:\.\d+)?)?", name)
    return set(parse_elements(" ".join(elems))) if elems else set()


def _bulk_suffixes() -> tuple[str, ...]:
    return (".vasp", ".cif", ".xyz", ".poscar", ".POSCAR")


def find_bulk_reference_files(combos: list[str], bulk_dir: str | Path) -> tuple[list[tuple[str, Path]], list[str]]:
    base = Path(bulk_dir).resolve()
    found: list[tuple[str, Path]] = []
    missing: list[str] = []
    files = [p for p in base.iterdir() if p.is_file() and p.suffix in _bulk_suffixes()] if base.is_dir() else []
    for combo in combos:
        exact: Path | None = None
        for suf in _bulk_suffixes():
            p = base / f"{combo}{suf}"
            if p.is_file():
                exact = p
                break
        if exact is None:
            target = set(combo.split("-"))
            matches = [p for p in files if _formula_elements_from_name(p) == target]
            exact = sorted(matches, key=lambda p: (len(p.stem), p.name))[0] if matches else None
        if exact is None:
            missing.append(combo)
        else:
            found.append((combo, exact))
    return found, missing


def _patch_bulk_reference_lookup(legacy: Any, bulk_dir: Path):
    original_try = legacy.try_read_bulk_ref_file
    original_exists = legacy.bulk_ref_exists
    original_candidates = legacy.candidate_bulk_ref_dirs

    def candidates():
        return [bulk_dir.resolve()]

    def resolve_alias(name_base: str) -> str:
        base = bulk_dir.resolve()
        for suf in _bulk_suffixes():
            if (base / f"{name_base}{suf}").is_file():
                return name_base
        target = set(name_base.split("-"))
        if len(target) > 1:
            files = [p for p in base.iterdir() if p.is_file() and p.suffix in _bulk_suffixes()]
            matches = [p for p in files if _formula_elements_from_name(p) == target]
            if matches:
                return sorted(matches, key=lambda p: (len(p.stem), p.name))[0].stem
        return name_base

    def try_read(name_base: str, return_path: bool = False):
        return original_try(resolve_alias(name_base), return_path=return_path)

    def exists(name_base: str):
        return original_exists(resolve_alias(name_base))

    legacy.candidate_bulk_ref_dirs = candidates
    legacy.try_read_bulk_ref_file = try_read
    legacy.bulk_ref_exists = exists
    return original_try, original_exists, original_candidates


def _restore_bulk_reference_lookup(legacy: Any, originals: tuple[Any, Any, Any]) -> None:
    legacy.try_read_bulk_ref_file, legacy.bulk_ref_exists, legacy.candidate_bulk_ref_dirs = originals


def _write_seed_reference_files(legacy: Any, seed_dir: Path, formula: str, seeds: list[Any]) -> None:
    seed_dir.mkdir(parents=True, exist_ok=True)
    for idx, atoms in enumerate(seeds, start=1):
        out = seed_dir / f"seed_{idx:03d}"
        legacy.ensure_dir(out)
        legacy.write_cluster_files(out, atoms)


def generate_cluster_structures(
    project: Project,
    elements: str,
    sizes: str,
    combo_mode: str = COMBO_ALL,
    containing: str | None = None,
    use_bulk: bool = False,
    bulk_threshold: int | None = None,
    bulk_dir: str | Path | None = None,
    output_root: str | Path | None = None,
    queue: str | None = None,
    submit: bool = False,
    prepare_vasp: bool = True,
    prepare_lsf: bool = True,
    write_seed_references: bool = True,
) -> dict[str, Any]:
    project.ensure_layout()
    legacy = _legacy_cluster()
    parsed = parse_elements(elements)
    combos = select_cluster_combinations(parsed, combo_mode, containing)
    if not combos:
        raise ValueError("No cluster combinations selected.")
    size_map = parse_cluster_sizes(combos, sizes)

    out_root = Path(output_root) if output_root else project.path("generated", "cluster")
    if not out_root.is_absolute():
        out_root = project.root / out_root
    out_root.mkdir(parents=True, exist_ok=True)
    seed_root = out_root / "rough_dedup_seed_references"
    bulk_base = Path(bulk_dir) if bulk_dir else project.root
    if not bulk_base.is_absolute():
        bulk_base = project.root / bulk_base
    bulk_base = bulk_base.resolve()
    queue_name = legacy.validate_queue_name(queue or legacy.DEFAULT_QUEUE)

    legacy.configure_worker_env()
    legacy.USE_LOCAL_BULK_POSCAR = bool(use_bulk)
    legacy.RUNTIME_BULK_GUIDED_MIN_N = int(bulk_threshold if use_bulk and bulk_threshold else legacy.BULK_GUIDED_MIN_N)

    found_bulk, missing_bulk = find_bulk_reference_files(combos, bulk_base) if use_bulk else ([], combos)
    summary_csv = out_root / "cluster_summary.csv"
    legacy.init_summary_csv(summary_csv)

    print("\n将生成以下组合：", flush=True)
    for combo in combos:
        print(f"  {combo}", flush=True)
    print("\n各组合原子数设置：", flush=True)
    for combo in combos:
        print(f"  {combo}: {size_map[combo]}", flush=True)
    print("\n运行设置：", flush=True)
    print(f"  是否参考当前目录 bulk POSCAR: {'yes' if use_bulk else 'no'}", flush=True)
    if use_bulk:
        print(f"  从原子数 >= {legacy.RUNTIME_BULK_GUIDED_MIN_N} 开始启用 bulk-guided 生成", flush=True)
        if found_bulk:
            print("  检测到的 bulk POSCAR:", flush=True)
            for combo, path in found_bulk:
                print(f"    {combo} -> {path}", flush=True)
        if missing_bulk:
            print("  未检测到 bulk POSCAR、将回退普通 cluster 生成的组合:", flush=True)
            for combo in missing_bulk:
                print(f"    {combo}", flush=True)
    if prepare_lsf or submit:
        print(f"  VASP 队列: {queue_name}", flush=True)
    print(f"  是否生成 VASP 输入文件: {'yes' if prepare_vasp else 'no'}", flush=True)
    print(f"  是否生成 vasp.lsf: {'yes' if prepare_lsf else 'no'}", flush=True)
    print(f"  是否自动提交 VASP 作业: {'yes' if submit else 'no'}", flush=True)
    print(f"  输出目录: {out_root}", flush=True)

    rows: list[dict[str, Any]] = []
    total_written = 0
    total_seed_refs = 0
    vasp_prepared = 0
    vasp_failed: list[tuple[str, str]] = []
    submitted_jobs: list[tuple[str, str]] = []

    originals = _patch_bulk_reference_lookup(legacy, bulk_base)
    try:
        with _pushd(bulk_base):
            for combo in combos:
                combo_elems = combo.split("-")
                ref_stats = legacy.get_reference_stats_for_combo(combo_elems)
                combo_dir = out_root / combo.replace("-", "_")
                legacy.ensure_dir(combo_dir)
                print(f"\n{'='*70}", flush=True)
                print(f"开始处理组合：{combo}", flush=True)
                print(f"目标原子数：{size_map[combo]}", flush=True)
                print(f"bulk 参考来源：{ref_stats['source']}", flush=True)
                for total_n in size_map[combo]:
                    print(f"\n--- 组合 {combo}, 总原子数 {total_n} ---", flush=True)
                    comp_list = legacy.enumerate_compositions_for_combo(combo_elems, total_n)
                    for counts in comp_list:
                        formula = legacy.build_formula_label(combo_elems, counts)
                        formula_dir = combo_dir / f"N{total_n}_{formula}"
                        legacy.ensure_dir(formula_dir)
                        print(f"生成 {formula} 的初始种群...", flush=True)
                        seed_candidates = legacy.generate_seed_candidates_for_formula(combo_elems, counts, ref_stats)
                        if write_seed_references and seed_candidates:
                            seed_dir = seed_root / combo.replace("-", "_") / f"N{total_n}_{formula}"
                            _write_seed_reference_files(legacy, seed_dir, formula, seed_candidates)
                            total_seed_refs += len(seed_candidates)
                        if not seed_candidates:
                            print(f"  {formula}: 初始种群为空。", flush=True)
                        else:
                            print(f"  {formula}: 粗去重后种子数 = {len(seed_candidates)}", flush=True)
                        kept = legacy.fast_search(seed_candidates, formula, ref_stats) if seed_candidates else []
                        if not kept:
                            print(f"  {formula}: 预筛后没有保留结构。", flush=True)
                        else:
                            print(f"  {formula}: 最终保留 {len(kept)} 个结构", flush=True)
                        comp_text = "-".join([f"{e}{c}" for e, c in zip(combo_elems, counts)])
                        for i, item in enumerate(kept, start=1):
                            rank_dir = formula_dir / f"cand_{i:03d}"
                            legacy.write_cluster_files(rank_dir, item["atoms"])
                            if prepare_vasp:
                                try:
                                    prepare_vasp_package(
                                        rank_dir,
                                        rank_dir / "POSCAR",
                                        project.config,
                                        profile="cluster_relax",
                                        queue=queue_name,
                                        overwrite=True,
                                        prepare_potcar=True,
                                        prepare_lsf=prepare_lsf,
                                        vasp_command="mpirun vasp_gam > cal.out",
                                    )
                                    vasp_prepared += 1
                                    if submit:
                                        job_id = legacy.submit_job_with_bsub(rank_dir)
                                        submitted_jobs.append((str(rank_dir.resolve()), job_id))
                                        print(f"    [已提交] {rank_dir.name} -> Job ID {job_id}", flush=True)
                                except Exception as exc:
                                    vasp_failed.append((str(rank_dir.resolve()), str(exc)))
                                    print(f"    [WARN] VASP 文件准备失败: {rank_dir.name} | {exc}", flush=True)
                            metrics = item["metrics"]
                            legacy.append_summary_csv(summary_csv, [
                                str(rank_dir.resolve()), combo, formula, total_n, comp_text, i,
                                item["calculator"], item["energy"], len(item["atoms"]), item["source"],
                                ref_stats["source"], metrics["total_bonds"],
                                ";".join([f"{k}:{v:.2f}" for k, v in sorted(metrics["avg_cn_by_elem"].items())]),
                                metrics["min_bond_length"], metrics["avg_bond_length"], metrics["connected"],
                                item.get("geometry_class", "unknown"), item.get("quality_score", None),
                                item.get("coordination_details", ""), item.get("local_coordination_hist_by_elem", ""),
                                item.get("local_coordination_details", ""), metrics.get("bulk_similarity_penalty", None),
                                json.dumps(metrics.get("bulk_similarity_details", {}), ensure_ascii=False),
                                metrics.get("bulk_structure_kind", ref_stats.get("bulk_structure_kind")),
                            ])
                            total_written += 1
                        rows.append({
                            "combo": combo,
                            "formula": formula,
                            "total_atoms": total_n,
                            "composition": comp_text,
                            "rough_dedup_seed_count": len(seed_candidates),
                            "final_kept": len(kept),
                            "bulk_ref_source": ref_stats.get("source"),
                            "final_dir": str(formula_dir),
                            "seed_reference_dir": str(seed_root / combo.replace("-", "_") / f"N{total_n}_{formula}"),
                        })
    finally:
        _restore_bulk_reference_lookup(legacy, originals)

    run_summary = {
        "task_type": "cluster.generate",
        "status": "created",
        "elements": parsed,
        "combo_mode": combo_mode,
        "containing": containing,
        "combinations": combos,
        "sizes": size_map,
        "use_bulk": bool(use_bulk),
        "bulk_threshold": legacy.RUNTIME_BULK_GUIDED_MIN_N,
        "bulk_reference_dir": str(bulk_base),
        "bulk_files_found": [{"combo": combo, "path": str(path)} for combo, path in found_bulk],
        "bulk_files_missing": missing_bulk,
        "output_dir": str(out_root),
        "summary_csv": str(summary_csv),
        "seed_reference_dir": str(seed_root),
        "total_seed_reference_structures": total_seed_refs,
        "total_final_structures": total_written,
        "vasp_prepared": vasp_prepared,
        "vasp_failed": [{"path": path, "error": error} for path, error in vasp_failed],
        "submitted_jobs": [{"path": path, "job_id": job} for path, job in submitted_jobs],
        "rows": rows,
    }
    write_workflow_json(out_root / "workflow.json", run_summary)
    with (out_root / "cluster_generation_rows.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["combo", "formula", "total_atoms", "composition", "rough_dedup_seed_count", "final_kept", "bulk_ref_source", "final_dir", "seed_reference_dir"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    if vasp_failed:
        with (out_root / "vasp_prepare_failed.txt").open("w", encoding="utf-8") as handle:
            for path, error in vasp_failed:
                handle.write(f"{path}\t{error}\n")
    print(f"\n{'='*70}", flush=True)
    print("全部完成。", flush=True)
    print(f"总共写出 cluster 结构数：{total_written}", flush=True)
    print(f"粗去重后 seed 参考结构数：{total_seed_refs}", flush=True)
    print(f"成功准备 VASP 输入文件的结构数：{vasp_prepared}", flush=True)
    print(f"VASP 输入文件准备失败的结构数：{len(vasp_failed)}", flush=True)
    if submit:
        print(f"已提交作业数：{len(submitted_jobs)}", flush=True)
    print(f"输出目录：{out_root.resolve()}", flush=True)
    print(f"汇总文件：{summary_csv.resolve()}", flush=True)
    if write_seed_references:
        print(f"粗去重 seed 参考目录：{seed_root.resolve()}", flush=True)
    warning = _record_task_or_warning(
        project,
        "cluster.generate",
        "-".join(parsed),
        "created",
        output_path=out_root,
        parameters=run_summary,
        metrics={"combination_count": len(combos), "final_structures": total_written, "seed_reference_structures": total_seed_refs},
    )
    if warning:
        run_summary["task_record_warning"] = warning
    return run_summary


def generate_cluster_plan(project: Project, elements: str, sizes: str | None = None) -> dict[str, object]:
    project.ensure_layout()
    parsed = parse_elements(elements)
    combos = generate_nonempty_subsets(parsed)
    outdir = project.path("generated", "cluster_plan", "-".join(parsed))
    outdir.mkdir(parents=True, exist_ok=True)
    rows = [{"elements": "".join(combo), "size_spec": sizes or ""} for combo in combos]
    payload = {
        "task_type": "cluster.plan",
        "status": "created",
        "elements": parsed,
        "sizes": sizes,
        "combinations": rows,
        "note": "Use Cluster Workflow 01 or `surfacekit cluster generate` to generate cluster structures.",
    }
    write_workflow_json(outdir / "workflow.json", payload)
    for row in rows:
        append_summary_csv(outdir / "summary.csv", row)
    warning = _record_task_or_warning(project, "cluster.plan", "-".join(parsed), "created", output_path=outdir, parameters=payload, metrics={"combination_count": len(rows)})
    if warning:
        payload["task_record_warning"] = warning
    return payload


def summarize_cluster_outputs(project: Project, root: str | Path | None = None) -> dict[str, Any]:
    base = Path(root) if root else project.path("generated", "cluster")
    if not base.is_absolute():
        base = project.root / base
    poscars = sorted(str(path) for path in base.glob("**/POSCAR")) if base.is_dir() else []
    final = [p for p in poscars if "rough_dedup_seed_references" not in p and "supercells" not in p]
    seeds = [p for p in poscars if "rough_dedup_seed_references" in p]
    return {
        "task_type": "cluster.summarize",
        "root": str(base),
        "total_poscar_files": len(poscars),
        "final_cluster_poscars": len(final),
        "rough_dedup_seed_poscars": len(seeds),
        "summary_csv": str(base / "cluster_summary.csv") if (base / "cluster_summary.csv").is_file() else None,
        "workflow_json": str(base / "workflow.json") if (base / "workflow.json").is_file() else None,
    }
