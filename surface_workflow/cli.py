from __future__ import annotations

import argparse
from getpass import getpass
import json
import sys
from pathlib import Path

from .config import load_config, update_config_values
from .interface.menu import main_menu
from .legacy import inventory
from .project import Project
from .version import DISPLAY_VERSION
from .workflows.adsorption import (
    CollectiveAdsorptionRecipe,
    DomainAdsorptionRecipe,
    InfeasibleDomainAdsorptionError,
    generate_boundary_aware_adsorption,
    generate_collective_adsorption,
    generate_adsorption_placeholder,
    generate_single_atom_adsorption,
    generate_two_atom_adsorption,
    summarize_adsorption_outputs,
)
from .workflows.bulk import (
    analyze_bulk,
    analyze_poscars,
    copy_legacy_bulk_script,
    export_optimized_bulk,
    generate_bulk_scan,
    generate_refinement_scan_points,
    generate_symmetry_bulk_scan,
)
from .workflows.cluster import generate_cluster_plan, generate_cluster_structures, summarize_cluster_outputs
from .workflows.jobs import list_recorded_jobs, write_jobs_snapshot
from .workflows.mp import (
    QUERY_MODE_COMBINATIONS,
    create_mp_download_plan,
    download_mp_poscars,
    get_mp_api_status,
    import_mp_poscars_to_project,
    mp_library_status,
    save_mp_api_key,
    summarize_downloaded_poscars,
)
from .workflows.results import summarize_results
from .workflows.surface import analyze_surface_poscars, generate_surface_slabs, summarize_generated_slabs, symmetry_placeholder
from .workflows.surface_slip import (
    generate_surface_local_slip,
    generate_surface_registry_boundary_ensemble,
    prepare_surface_slip_full_release_validation,
)
from .workflows.surface_triangle_contraction import (
    DEFAULT_COMPRESSIONS,
    generate_surface_c3_triangle_contraction,
)
from .workflows.symmetry import (
    ReferenceFragmentSpec,
    analyze_surface_wallpaper,
    build_asymmetric_unit_bundle,
    generate_asu_exhaustive_search_seeds,
    generate_asu_grid_adsorption_structures,
    generate_symmetry_adsorption_structures,
    generate_symmetry_seed_sites,
    list_surface_symmetry_records,
    summarize_symmetry_outputs,
)

KSPACING_HELP = (
    "Physical reciprocal-space spacing in A^-1; reciprocal vectors include 2*pi. "
    "Relaxation suggestions: semiconductor 0.42 (L*N~=15), metal 0.25 (L*N~=25)."
)


def make_project(args: argparse.Namespace) -> Project:
    root = Path(getattr(args, "root", "."))
    config = load_config(root / "workflow.toml")
    return Project(root, config=config)


def print_json(payload: object) -> None:
    print(json.dumps(payload, ensure_ascii=False, indent=2, default=str))


def cmd_init(args: argparse.Namespace) -> None:
    project = make_project(args)
    project.ensure_layout()
    copied = None
    if args.copy_legacy_baseline:
        copied = str(copy_legacy_bulk_script(project))
    print_json({"status": "initialized", "root": project.root, "db": project.db_path, "legacy_baseline": copied})


def cmd_inventory(args: argparse.Namespace) -> None:
    print_json(inventory(getattr(args, "root", ".")))


def cmd_bulk_generate(args: argparse.Namespace) -> None:
    rows = generate_bulk_scan(
        make_project(args),
        poscar=args.poscar,
        scales=args.scales,
        output_name=args.name,
        queue=args.queue,
        submit=args.submit,
        prepare_potcar=args.prepare_potcar,
    )
    print_json({"created": len(rows), "tasks": rows})


def cmd_bulk_poscar_analyze(args: argparse.Namespace) -> None:
    print_json(analyze_poscars(make_project(args), source=args.source, mode=args.mode, symprec=args.symprec))


def cmd_bulk_generate_symmetry(args: argparse.Namespace) -> None:
    print_json(
        generate_symmetry_bulk_scan(
            make_project(args),
            source=args.source,
            scales=args.scales,
            mode=args.mode,
            symmetry_mode=args.symmetry_mode,
            symprec=args.symprec,
            queue=args.queue,
            submit=args.submit,
            prepare_potcar=not args.no_potcar,
            prepare_lsf=not args.no_lsf,
            kspacing=args.kspacing,
        )
    )


def cmd_bulk_analyze(args: argparse.Namespace) -> None:
    print_json(analyze_bulk(make_project(args), root=args.scan_root))


def cmd_bulk_optimized(args: argparse.Namespace) -> None:
    print_json(export_optimized_bulk(make_project(args), root=args.scan_root))


def cmd_bulk_refine(args: argparse.Namespace) -> None:
    print_json(generate_refinement_scan_points(make_project(args), root=args.scan_root, span=args.span, step=args.step, queue=args.queue, prepare_potcar=not args.no_potcar))


def cmd_surface_analyze_poscar(args: argparse.Namespace) -> None:
    print_json(analyze_surface_poscars(make_project(args), source=args.source, mode=args.mode, symprec=args.symprec))


def _parse_diagonal_arg(value: str | None) -> tuple[int, int] | None:
    if not value:
        return None
    parts = value.replace(",", " ").split()
    if len(parts) != 2:
        raise ValueError("--diagonal must contain two integers, for example: \"2 2\"")
    return int(parts[0]), int(parts[1])


def _parse_matrix2d_arg(value: str | None) -> list[list[int]] | None:
    if not value:
        return None
    parts = value.replace(",", " ").split()
    if len(parts) != 4:
        raise ValueError("--matrix2d must contain four integers, for example: \"2 1 -1 3\"")
    return [[int(parts[0]), int(parts[1])], [int(parts[2]), int(parts[3])]]


def _parse_pair_distance_args(values: list[str] | None) -> dict[str, dict[str, float]] | None:
    """Parse PAIR=HARD[:TARGET[:BOND_MIN:BOND_MAX]] CLI overrides."""

    if not values:
        return None
    result: dict[str, dict[str, float]] = {}
    for token in values:
        if "=" not in token:
            raise ValueError("--pair-distance must use PAIR=HARD[:TARGET[:BOND_MIN:BOND_MAX]].")
        pair, raw_values = token.split("=", 1)
        fields = raw_values.split(":")
        if not 1 <= len(fields) <= 4 or not fields[0].strip():
            raise ValueError("--pair-distance must use PAIR=HARD[:TARGET[:BOND_MIN:BOND_MAX]].")
        names = ("hard_min_A", "target_A", "bond_min_A", "bond_max_A")
        result[pair.strip()] = {
            name: float(value) for name, value in zip(names, fields) if value.strip()
        }
    return result


def cmd_surface_generate_slabs(args: argparse.Namespace) -> None:
    print_json(
        generate_surface_slabs(
            make_project(args),
            poscar=args.poscar,
            max_miller=args.max_miller,
            surfaces=args.surfaces,
            layers=args.layers,
            terminations=args.terminations,
            symprec=args.symprec,
            supercell_mode=args.supercell_mode,
            diagonal=_parse_diagonal_arg(args.diagonal),
            matrix2d=_parse_matrix2d_arg(args.matrix2d),
            named_choice=args.named,
            fixed_bottom_layers=args.fixed_bottom_layers,
            kspacing=args.kspacing,
            queue=args.queue,
            submit=args.submit,
            prepare_potcar=not args.no_potcar,
            output_root=args.output_root,
        )
    )


def _parse_surface_slip_size(shape: str, values: list[int]) -> int | tuple[int, int]:
    if shape == "parallelogram":
        if len(values) != 2:
            raise ValueError("--size requires two integers for parallelogram, for example: --size 8 5")
        return int(values[0]), int(values[1])
    if len(values) != 1:
        raise ValueError(f"--size requires one integer for {shape}.")
    return int(values[0])


def cmd_surface_local_slip(args: argparse.Namespace) -> None:
    common = {
        "project": make_project(args),
        "poscar": args.poscar,
        "shape": args.shape,
        "center_atom": args.center_atom,
        "size": _parse_surface_slip_size(args.shape, args.size),
        "orientation": args.orientation,
        "slip_direction": args.slip_direction,
        "conflict_alpha": args.conflict_alpha,
        "layer_tolerance_A": args.layer_tolerance,
        "kspacing": args.kspacing,
        "output_root": args.output_root,
        "prepare_potcar": not args.no_potcar,
        "preview_only": args.preview_only,
    }
    search_engine = args.search_engine
    if search_engine == "auto":
        search_engine = (
            "c3_fast"
            if args.shape == "triangle" and args.domain_topology == "patch"
            else "deterministic_fast" if args.domain_topology == "patch" else "exhaustive"
        )
    effective_vasp_shortlist = (
        int(args.vasp_shortlist_per_delta)
        if args.vasp_shortlist_per_delta is not None
        else (2 if search_engine == "c3_fast" else 5)
    )
    if args.construction_mode in {"boundary_ensemble", "continuous_wall"}:
        density_deltas = [int(value) for value in args.density_deltas.replace(",", " ").split()]
        delta_n_per_wall = [int(value) for value in args.delta_n_per_wall.replace(",", " ").split()]
        payload = generate_surface_registry_boundary_ensemble(
            common.pop("project"),
            **common,
            transition_width_rows=args.transition_width,
            gap_alpha=args.gap_alpha,
            density_deltas=density_deltas,
            max_candidates=args.max_candidates,
            boundary_element=args.boundary_element,
            domain_topology=args.domain_topology,
            calculator_factory=args.calculator_factory,
            calculator_config=args.calculator_config,
            pre_relax=args.pre_relax,
            registry_grid=args.registry_grid,
            fmax=args.fmax,
            max_steps=args.max_steps,
            construction_mode=args.construction_mode,
            search_preset=args.search_preset,
            core_policy=args.core_policy,
            wall_pairing=args.wall_pairing,
            delta_n_per_wall=delta_n_per_wall,
            height_policy=args.height_policy,
            buckling_max_ratio=args.buckling_max_ratio,
            bridge_adatom_max_ratio=args.bridge_adatom_max_ratio,
            symmetry_mode=args.symmetry_mode,
            expand_direction_star=args.expand_direction_star,
            output_policy=args.output_policy,
            vasp_shortlist_per_delta=effective_vasp_shortlist,
            pre_relax_per_delta=args.pre_relax_per_delta,
            write_full_release_validation=args.write_full_release_validation,
            search_engine=search_engine,
            triangle_orientation=args.triangle_orientation,
            c3_center=args.c3_center,
            c3_delta_n=(
                [int(value) for value in args.c3_delta_n.replace(",", " ").split()]
                if args.c3_delta_n is not None
                else None
            ),
            c3_delta_range=args.c3_delta_range,
            c3_candidates_per_delta=args.c3_candidates_per_delta,
            c3_max_boundary_shell_rows=args.c3_boundary_shell_rows,
            c3_boundary_shell_rows=args.c3_boundary_shell_rows,
            c3_connection_zone_policy="cross_domain_seam",
            c3_height_mode=args.c3_height_mode,
            include_c3_exchange=args.include_c3_exchange,
            output_layout=args.output_layout,
            complete_vasp_for_all=(None if args.output_layout == "auto" else args.output_layout == "flat_constrained"),
        )
    else:
        payload = generate_surface_local_slip(
            common.pop("project"),
            **common,
            boundary_mode=args.boundary_mode,
        )
    print_json(payload)


def cmd_surface_local_slip_release(args: argparse.Namespace) -> None:
    print_json(
        prepare_surface_slip_full_release_validation(
            make_project(args),
            args.candidate_dir,
            allow_unconverged=args.allow_unconverged,
            prepare_potcar=not args.no_potcar,
            kspacing=args.kspacing,
        )
    )




def cmd_surface_summarize(args: argparse.Namespace) -> None:
    print_json(summarize_generated_slabs(make_project(args), root=args.output_root))


def cmd_surface_triangle_contraction_slip(args: argparse.Namespace) -> None:
    if args.compression is not None and (args.compression_min is not None or args.compression_max is not None):
        raise ValueError("--compression cannot be combined with --compression-min/--compression-max")
    if args.compression is not None:
        compressions = (args.compression,)
    elif args.compression_min is not None or args.compression_max is not None:
        low = 0.02 if args.compression_min is None else args.compression_min
        high = 0.30 if args.compression_max is None else args.compression_max
        if low < 0 or high > 0.30 or low > high or args.compression_step <= 0:
            raise ValueError("Compression scan requires 0 <= min <= max <= 0.30 and step > 0")
        count = int((high - low) / args.compression_step + 1.0e-8) + 1
        compressions = tuple(round(low + index * args.compression_step, 8) for index in range(count))
    else:
        compressions = DEFAULT_COMPRESSIONS

    def progress(event: dict[str, object]) -> None:
        eta = event.get("eta_seconds")
        eta_text = "--" if eta is None else f"{eta:.1f}s"
        print(
            f"[triangle-contraction:{event['stage']}] "
            f"{event['completed']}/{event['total_upper_bound']} "
            f"accepted={event['accepted']} provisional={event['provisional']} "
            f"rejected={event['rejected']} elapsed={event['elapsed_seconds']:.1f}s ETA={eta_text}",
            file=sys.stderr, flush=True,
        )

    payload = generate_surface_c3_triangle_contraction(
        make_project(args), args.poscar, center_atom=args.center_atom,
        edge_atom_count=args.edge_atom_count, orientation=args.orientation,
        compression_fractions=compressions, translation_branch=args.translation_branch,
        construction_mode=args.construction_mode, boundary_width_rows=args.boundary_width_rows,
        symmetry_policy=args.symmetry_policy, corner_c3_tolerance_ratio=args.corner_c3_tolerance_ratio,
        outer_edge_atom_count=args.outer_edge_atom_count,
        channel_width_ratio_bounds=(args.channel_width_min_ratio,args.channel_width_max_ratio),
        edge_row_lengths=args.edge_row_lengths, max_corner_atoms=args.max_corner_atoms,
        max_net_added_atoms=args.max_net_added_atoms, max_decoration_trials=args.max_decoration_trials,
        max_output_structures=args.max_output_structures,
        max_vertex_edit_atoms=args.max_vertex_edit_atoms,
        max_composition_trials=args.max_composition_trials,
        layer_tolerance_A=args.layer_tolerance,
        progress_callback=progress if args.progress else None,
        preview_only=args.preview_only, write_provisional=args.write_provisional,
        output_root=args.output_root, prepare_potcar=not args.no_potcar,
        kspacing=args.kspacing,
    )
    payload.pop("_ensemble_object", None)
    print_json(payload)


def cmd_surface_list_records(args: argparse.Namespace) -> None:
    print_json(list_recorded_jobs(make_project(args), limit=args.limit))


def cmd_surface_symmetry(args: argparse.Namespace) -> None:
    print_json(symmetry_placeholder(make_project(args), args.poscar))


def cmd_surface_symmetry_analyze(args: argparse.Namespace) -> None:
    print_json(
        analyze_surface_wallpaper(
            make_project(args),
            source=args.source,
            slab_name=args.slab_name,
            source_mode=args.source_mode,
            bulk_miller=args.bulk_miller,
            bulk_layers=args.bulk_layers,
            bulk_terminations=args.bulk_terminations,
            symprec=args.symprec,
            supercell_mode=args.supercell_mode,
            diagonal=_parse_diagonal_arg(args.diagonal),
            matrix2d=_parse_matrix2d_arg(args.matrix2d),
            named_choice=args.named,
            output_root=args.output_root,
            atom_scope=args.atom_scope,
            top_layers=args.top_layers,
            elements=args.elements,
            xy_tolerance_A=args.xy_tolerance,
            z_tolerance_A=args.z_tolerance,
            layer_tolerance_A=args.layer_tolerance,
            analysis_basis=args.analysis_basis,
        )
    )


def cmd_surface_symmetry_asymmetric_unit(args: argparse.Namespace) -> None:
    print_json(
        build_asymmetric_unit_bundle(
            make_project(args),
            source=args.source,
            slab_name=args.slab_name,
            parent_group=args.parent_group,
            include_subgroups=args.include_subgroups,
            output_root=args.output_root,
            allow_override=getattr(args, "allow_override", False),
            atom_scope=getattr(args, "atom_scope", "top"),
            top_layers=getattr(args, "top_layers", 1),
            elements=getattr(args, "elements", None),
            xy_tolerance_A=getattr(args, "xy_tolerance", 0.05),
            z_tolerance_A=getattr(args, "z_tolerance", 0.05),
            analysis_basis=getattr(args, "analysis_basis", "atomic_primitive"),
            symmetry_origin=_parse_symmetry_origin(getattr(args, "symmetry_origin", "0 0")),
            basis_orientation=getattr(args, "basis_orientation", "standard"),
        )
    )


def cmd_surface_symmetry_seeds(args: argparse.Namespace) -> None:
    print_json(
        generate_asu_exhaustive_search_seeds(
            make_project(args),
            source=args.source,
            slab_name=args.slab_name,
            source_mode=args.source_mode,
            parent_group=args.parent_group,
            wallpaper_group=args.wallpaper_group,
            bulk_miller=args.bulk_miller,
            bulk_layers=args.bulk_layers,
            bulk_terminations=args.bulk_terminations,
            symprec=args.symprec,
            supercell_mode=args.supercell_mode,
            diagonal=_parse_diagonal_arg(args.diagonal),
            matrix2d=_parse_matrix2d_arg(args.matrix2d),
            named_choice=args.named,
            domain_kind=args.domain_kind,
            adsorbate_elements=args.adsorbate_elements,
            site_spacing=args.spacing,
            adsorption_height=args.height,
            allow_special_positions=args.allow_special_positions,
            enumeration_mode=args.enumeration_mode,
            exact_total_occupied=args.exact_total_occupied,
            max_output_structures=args.max_output_structures,
            min_ads_ads_dist=args.min_ads_ads_dist,
            min_ads_slab_dist=args.min_ads_slab_dist,
            output_root=args.output_root,
            reuse_bundle=args.reuse_bundle,
            seed_mode=None,
            generate_structures=args.generate_structures,
            allow_override=args.allow_override,
            atom_scope=args.atom_scope,
            top_layers=args.top_layers,
            elements=args.elements,
            xy_tolerance_A=args.xy_tolerance,
            z_tolerance_A=args.z_tolerance,
            analysis_basis=args.analysis_basis,
            symmetry_origin=_parse_symmetry_origin(args.symmetry_origin),
            basis_orientation=args.basis_orientation,
            site_pool=args.site_pool or args.seed_mode,
            height_mode=args.height_mode,
            height_sampling_policy=args.height_sampling_policy,
            reference_poscars=args.reference_poscar,
            manual_bond_A=args.manual_bond,
            bond_length_tolerance=args.bond_length_tolerance,
            bond_length_steps=args.bond_length_steps,
        )
    )


def cmd_surface_symmetry_generate_adsorption(args: argparse.Namespace) -> None:
    if args.independent_orbit_counts and args.independent_orbit_count != 1:
        raise ValueError("Use either --independent-orbit-count or --independent-orbit-counts, not both.")
    if args.target_adsorbate_counts and args.target_adsorbate_count is not None:
        raise ValueError("Use either --target-adsorbate-count or --target-adsorbate-counts, not both.")
    per_element_counts = None
    per_element_ranges = None
    if args.independent_orbit_count_by_element:
        per_element_counts = {}
        for token in args.independent_orbit_count_by_element:
            if "=" not in token:
                raise ValueError("--independent-orbit-count-by-element must use ELEMENT=COUNT.")
            element, count = token.split("=", 1)
            per_element_counts[element.strip()] = int(count)
    if args.independent_orbit_range_by_element:
        per_element_ranges = {}
        for token in args.independent_orbit_range_by_element:
            if "=" not in token or ".." not in token:
                raise ValueError("--independent-orbit-range-by-element must use ELEMENT=MIN..MAX.")
            element, interval = token.split("=", 1)
            lower, upper = interval.split("..", 1)
            per_element_ranges[element.strip()] = (int(lower), int(upper))
    print_json(
        generate_symmetry_adsorption_structures(
            make_project(args),
            source=args.source,
            slab_name=args.slab_name,
            parent_group=args.parent_group,
            wallpaper_group=args.wallpaper_group,
            seed_mode=None,
            domain_kind=args.domain_kind,
            adsorbate_elements=args.adsorbate_elements,
            site_spacing=args.spacing,
            adsorption_height=args.height,
            wyckoff_line_spacing=args.wyckoff_line_spacing,
            enumeration_mode=args.enumeration_mode,
            exact_total_occupied=args.exact_total_occupied,
            max_output_structures=args.max_output_structures,
            min_ads_ads_dist=args.min_ads_ads_dist,
            distance_policy=args.distance_policy,
            pair_distance_overrides=_parse_pair_distance_args(args.pair_distance),
            chemistry_profile=args.chemistry_profile,
            topology_policy=args.topology_policy,
            pair_reference_poscars=args.pair_reference_poscar,
            min_ads_slab_dist=args.min_ads_slab_dist,
            output_root=args.output_root,
            analysis_basis=args.analysis_basis,
            symmetry_origin=_parse_symmetry_origin(args.symmetry_origin),
            basis_orientation=args.basis_orientation,
            site_pool=args.site_pool or args.seed_mode,
            independent_orbit_count=args.independent_orbit_count,
            independent_orbit_counts=args.independent_orbit_counts,
            occupancy_selection=args.occupancy_selection,
            target_adsorbate_count=args.target_adsorbate_count,
            target_adsorbate_counts=args.target_adsorbate_counts,
            independent_orbit_counts_by_element=per_element_counts,
            independent_orbit_ranges_by_element=per_element_ranges,
            occupancy_count_policy=args.occupancy_count_policy,
            output_selection_policy=args.output_selection_policy,
            include_special_grid_positions=not args.no_special_grid_positions,
            dedup_basis=args.dedup_basis,
            allow_large_output=args.allow_large_output,
            physical_site_policy=args.physical_site_policy,
            grid_support_policy=args.grid_support_policy,
            physical_site_types=args.physical_site_types,
            physical_group_policy=args.physical_group_policy,
            hollow_orbit_policy=args.hollow_orbit_policy,
            symmetry_target="added_atom_decoration",
            lateral_spacing_mode=args.lateral_spacing_mode,
            lateral_spacing_A=args.lateral_spacing,
            spacing_reference_poscars=args.spacing_reference_poscar,
            allowed_seed_ids=args.allowed_seed_ids,
            excluded_seed_ids=args.excluded_seed_ids,
            excluded_site_families=args.excluded_site_families,
            grid_catalog=args.grid_catalog,
            grid_reuse_policy=args.grid_reuse_policy,
            write_count_report=not args.no_count_report,
            combination_policy="all",
            height_mode=args.height_mode,
            height_sampling_policy=args.height_sampling_policy,
            reference_poscars=args.reference_poscar,
            manual_bond_A=args.manual_bond,
            bond_length_tolerance=args.bond_length_tolerance,
            bond_length_steps=args.bond_length_steps,
            selective_dynamics_policy=args.selective_dynamics_policy,
            kspacing=args.kspacing,
            prepare_potcar=not args.no_potcar,
        )
    )


def cmd_surface_symmetry_generate_grid_adsorption(args: argparse.Namespace) -> None:
    specs = []
    for token in args.fragment or []:
        head, separator, tail = token.rpartition(":")
        if not separator:
            raise ValueError("--fragment must use POSCAR:COUNT[:ELEMENT=COUNT,...].")
        composition_text = tail if "=" in tail else ""
        if composition_text:
            path_text, separator, count_text = head.rpartition(":")
        else:
            path_text, count_text = head, tail
        if not separator and composition_text:
            raise ValueError("--fragment must use POSCAR:COUNT[:ELEMENT=COUNT,...].")
        composition = None
        if composition_text.strip():
            composition = {}
            for item in composition_text.split(","):
                element, count = item.split("=", 1)
                composition[element.strip()] = int(count)
        specs.append(ReferenceFragmentSpec(
            reference_poscar=path_text, label=f"reference:{len(specs) + 1}",
            atom_count=int(count_text), composition=composition,
            bond_scale=args.fragment_bond_scale, max_fragments=args.max_reference_fragments,
            anchor_index=args.fragment_anchor, orientation_policy=args.fragment_orientation,
            in_plane_angles_deg=tuple(args.fragment_angle or [0.0]),
            allow_normal_flip=args.fragment_normal_flip))
    final_by_element = {}
    for token in args.final_count_by_element or []:
        if "=" not in token:
            raise ValueError("--final-count-by-element must use ELEMENT=COUNT_SPEC.")
        element, value = token.split("=", 1)
        final_by_element[element.strip()] = value.strip()
    decorator_counts = {}
    for token in args.asu_count_by_decorator or []:
        if "=" not in token:
            raise ValueError("--asu-count-by-decorator must use LABEL=COUNT_SPEC.")
        label, value = token.split("=", 1)
        decorator_counts[label.strip()] = value.strip()
    print_json(generate_asu_grid_adsorption_structures(
        make_project(args), source=args.source, wallpaper_group=args.wallpaper_group,
        symmetry_origin=_parse_symmetry_origin(args.symmetry_origin),
        basis_orientation=args.basis_orientation, decoration_mode=args.decoration_mode,
        adsorbate_elements=args.adsorbate_elements, fragment_specs=specs,
        independent_orbit_counts=args.independent_orbit_counts,
        independent_decorator_counts_by_label=decorator_counts or None,
        target_adsorbate_counts=args.target_adsorbate_counts,
        final_adsorbate_counts_by_element=final_by_element or None,
        lateral_spacing_mode=args.lateral_spacing_mode, lateral_spacing_A=args.lateral_spacing,
        spacing_reference_poscars=args.spacing_reference_poscar,
        height_mode=args.height_mode, adsorption_height=args.height, manual_bond_A=args.manual_bond,
        reference_poscars=args.reference_poscar, min_ads_ads_dist=args.min_ads_ads_dist,
        min_ads_slab_dist=args.min_ads_slab_dist, distance_policy=args.distance_policy,
        pair_distance_overrides=_parse_pair_distance_args(args.pair_distance),
        chemistry_profile=args.chemistry_profile, topology_policy=args.topology_policy,
        output_selection_policy=args.output_selection_policy,
        max_output_structures=args.max_output_structures, allow_large_output=args.allow_large_output,
        output_root=args.output_root, preview_only=args.preview_only,
        prepare_potcar=not args.no_potcar, kspacing=args.kspacing))


def cmd_surface_symmetry_summarize(args: argparse.Namespace) -> None:
    print_json(summarize_symmetry_outputs(make_project(args), root=args.output_root))


def cmd_surface_symmetry_records(args: argparse.Namespace) -> None:
    print_json(list_surface_symmetry_records(make_project(args), limit=args.limit))


def _parse_symmetry_origin(value: str) -> tuple[float, float]:
    parts = str(value).replace(",", " ").split()
    if len(parts) != 2:
        raise ValueError("--symmetry-origin requires two fractional values: u v")
    return float(parts[0]) % 1.0, float(parts[1]) % 1.0


def cmd_adsorption_generate(args: argparse.Namespace) -> None:
    print_json(generate_adsorption_placeholder(make_project(args), args.surface_poscar, args.adsorbates))


def cmd_adsorption_single(args: argparse.Namespace) -> None:
    print_json(
        generate_single_atom_adsorption(
            make_project(args),
            mode=args.mode,
            source=args.source,
            slab_name=args.slab_name,
            adsorbate_element=args.adsorbate_elements,
            operation=args.operation,
            adsorption_height=args.height,
            symprec=args.symprec,
            fixed_bottom_layers=args.fixed_bottom_layers,
            kspacing=args.kspacing,
            queue=args.queue,
            submit=args.submit,
            prepare_potcar=not args.no_potcar,
            height_mode=args.height_mode,
            height_sampling_policy=args.height_sampling,
            reference_poscars=args.reference_poscar,
            selective_dynamics_policy=args.selective_dynamics_policy,
            max_miller=args.max_miller,
            surfaces=args.surfaces,
            layers=args.layers,
            terminations=args.terminations,
            supercell_mode=args.supercell_mode,
            diagonal=_parse_diagonal_arg(args.diagonal),
            matrix2d=_parse_matrix2d_arg(args.matrix2d),
            named_choice=args.named,
        )
    )


def cmd_adsorption_collective(args: argparse.Namespace) -> None:
    repeat_cells: list[tuple[int, int]] = []
    for raw in args.repeat_cell or []:
        match = __import__("re").fullmatch(r"\s*(\d+)\s*[xX×]\s*(\d+)\s*", raw)
        if not match:
            raise ValueError(f"Invalid --repeat-cell {raw!r}; use m x n, for example 2x3.")
        repeat_cells.append((int(match.group(1)), int(match.group(2))))
    coverage_range = tuple(args.coverage_range) if args.coverage_range else None
    print_json(
        generate_collective_adsorption(
            make_project(args),
            mode=args.mode,
            source=args.source,
            slab_name=args.slab_name,
            adsorbate_element=args.adsorbate_element,
            site_types=args.site_types,
            coverage_templates=args.template,
            repeat_cells=repeat_cells,
            coverage_values=args.coverage,
            coverage_range=coverage_range,
            fallback_candidates_per_group=args.fallback_candidates,
            adsorption_height=args.height,
            height_mode=args.height_mode,
            height_sampling_policy=args.height_sampling,
            reference_poscars=args.reference_poscar,
            selective_dynamics_policy=args.selective_dynamics_policy,
            fixed_bottom_layers=args.fixed_bottom_layers,
            kspacing=args.kspacing,
            prepare_potcar=not args.no_potcar,
            preview_only=args.preview_only,
            allow_large_output=args.allow_large_output,
            output_root=args.output_root,
            supercell_mode=args.supercell_mode,
            diagonal=_parse_diagonal_arg(args.diagonal),
            matrix2d=_parse_matrix2d_arg(args.matrix2d),
            named_choice=args.named,
        )
    )


def cmd_adsorption_two(args: argparse.Namespace) -> None:
    print_json(
        generate_two_atom_adsorption(
            make_project(args),
            mode=args.mode,
            source=args.source,
            slab_name=args.slab_name,
            adsorbate_elements=args.adsorbate_elements,
            adsorption_form=args.adsorption_form,
            operation=args.operation,
            adsorption_height=args.height,
            symprec=args.symprec,
            min_distance=args.min_distance,
            distance_filter=args.distance_filter,
            distance_min=args.distance_min,
            distance_max=args.distance_max,
            shell_tol=args.shell_tol,
            bond_length=args.bond_length,
            orientations=args.orientations,
            include_swapped_order=args.include_swapped_order,
            tilt_angle=args.tilt_angle,
            fixed_bottom_layers=args.fixed_bottom_layers,
            kspacing=args.kspacing,
            queue=args.queue,
            submit=args.submit,
            prepare_potcar=not args.no_potcar,
            max_miller=args.max_miller,
            surfaces=args.surfaces,
            layers=args.layers,
            terminations=args.terminations,
            supercell_mode=args.supercell_mode,
            diagonal=_parse_diagonal_arg(args.diagonal),
            matrix2d=_parse_matrix2d_arg(args.matrix2d),
            named_choice=args.named,
        )
    )


def cmd_adsorption_summarize(args: argparse.Namespace) -> None:
    print_json(summarize_adsorption_outputs(make_project(args), root=args.output_root))


def cmd_adsorption_list_records(args: argparse.Namespace) -> None:
    print_json(list_recorded_jobs(make_project(args), limit=args.limit))


def cmd_adsorption_boundary_aware(args: argparse.Namespace) -> None:
    legacy_counts = any(
        value is not None
        for value in (args.unshifted_count, args.shifted_count, args.boundary_count)
    )
    count_kwargs: dict[str, object] = {}
    recipe_kwargs: dict[str, object] = {}
    if legacy_counts:
        if any(
            value is not None
            for value in (
                args.shifted_target_count,
                args.unshifted_target_count,
                args.boundary_adsorbate_count,
                args.boundary_orbits,
            )
        ):
            raise ValueError("Legacy regional counts cannot be mixed with strict-C3 target counts or boundary orbits.")
        count_kwargs = {
            "unshifted_count": int(args.unshifted_count or 0),
            "shifted_count": int(args.shifted_count or 0),
            "boundary_count": int(args.boundary_count if args.boundary_count is not None else 1),
        }
    else:
        if args.boundary_adsorbate_count is not None and args.boundary_orbits is not None:
            raise ValueError("Use either --boundary-adsorbate-count or --boundary-orbits, not both.")
        recipe_kwargs = {
            "shifted_recipe": DomainAdsorptionRecipe(
                args.shifted_site, args.shifted_coverage, args.shifted_target_count
            ),
            "unshifted_recipe": DomainAdsorptionRecipe(
                args.unshifted_site, args.unshifted_coverage, args.unshifted_target_count
            ),
            "boundary_height_mode": args.boundary_height_mode,
            "symmetry_policy": "strict_c3",
            "source_structure_policy": args.source_structure_policy,
            "bond_length_mode": args.bond_length_mode,
            "manual_bond_A": args.manual_bond,
        }
        if args.boundary_adsorbate_count is not None:
            recipe_kwargs["boundary_adsorbate_count"] = args.boundary_adsorbate_count
        elif args.boundary_orbits is not None:
            recipe_kwargs["boundary_orbit_count"] = args.boundary_orbits
        else:
            recipe_kwargs["boundary_adsorbate_count"] = 3
    try:
        result = generate_boundary_aware_adsorption(
            make_project(args),
            source=args.source,
            adsorbate_element=args.adsorbate_element,
            adsorption_height=args.height,
            site_scope=args.site_scope,
            height_mode=args.height_mode,
            height_sampling_policy=args.height_sampling,
            reference_poscars=args.reference_poscar,
            min_adsorbate_distance_A=args.min_distance,
            max_output_structures=args.max_output_structures,
            template_subset_policy=args.template_subset_policy,
            allow_large_output=args.allow_large_output,
            large_output_threshold=args.large_output_threshold,
            fixed_bottom_layers=args.fixed_bottom_layers,
            kspacing=args.kspacing,
            prepare_potcar=not args.no_potcar,
            output_root=args.output_root,
            preview_only=args.preview_only,
            calculator_factory=args.calculator_factory,
            calculator_config=args.calculator_config,
            pre_relax=args.pre_relax,
            fmax=args.fmax,
            max_steps=args.max_steps,
            **count_kwargs,
            **recipe_kwargs,
        )
    except InfeasibleDomainAdsorptionError as exc:
        print_json(
            {
                "status": "infeasible",
                "error": str(exc),
                "region": exc.region,
                "recipe": {
                    "site_type": exc.recipe.site_type,
                    "coverage": exc.recipe.coverage,
                    "target_count": exc.recipe.target_count,
                },
                "feasible_counts": exc.feasible_counts,
                "suggestions": exc.suggestions,
            }
        )
        return
    print_json(result)


def cmd_cluster_generate(args: argparse.Namespace) -> None:
    print_json(
        generate_cluster_structures(
            make_project(args),
            elements=args.elements,
            sizes=args.sizes,
            combo_mode=args.combo_mode,
            containing=args.containing,
            use_bulk=args.use_bulk,
            bulk_threshold=args.bulk_threshold,
            bulk_dir=args.bulk_dir,
            output_root=args.output_root,
            queue=args.queue,
            submit=args.submit,
            prepare_vasp=not args.no_vasp,
            write_seed_references=not args.no_seed_references,
        )
    )


def cmd_cluster_plan(args: argparse.Namespace) -> None:
    print_json(generate_cluster_plan(make_project(args), args.elements, sizes=args.sizes))


def cmd_cluster_summarize(args: argparse.Namespace) -> None:
    print_json(summarize_cluster_outputs(make_project(args), root=args.output_root))


def cmd_mp_download(args: argparse.Namespace) -> None:
    print_json(download_mp_poscars(make_project(args), args.elements, args.energy_max, args.num_sites_max, query_mode=args.query_mode, output_name=args.name))


def cmd_mp_plan(args: argparse.Namespace) -> None:
    print_json(create_mp_download_plan(make_project(args), args.elements, args.energy_max, args.num_sites_max, query_mode=args.query_mode))


def cmd_mp_api_status(args: argparse.Namespace) -> None:
    print_json(get_mp_api_status(make_project(args)))


def cmd_mp_api_set(args: argparse.Namespace) -> None:
    print_json(save_mp_api_key(make_project(args), getpass("Materials Project API key: ")))


def cmd_mp_library_status(args: argparse.Namespace) -> None:
    print_json(mp_library_status(make_project(args)))


def cmd_mp_library_set(args: argparse.Namespace) -> None:
    root = Path(getattr(args, "root", "."))
    cfg_path = update_config_values(root / "workflow.toml", {("directories", "mp_library"): args.path})
    project = Project(root, config=load_config(cfg_path))
    project.mp_library_root.mkdir(parents=True, exist_ok=True)
    print_json({"status": "updated", "workflow_toml": cfg_path, "mp_library": project.mp_library_root})


def cmd_mp_import(args: argparse.Namespace) -> None:
    print_json(import_mp_poscars_to_project(make_project(args), source_dir=args.source_dir, mode=args.mode, limit=args.limit))


def cmd_mp_summarize(args: argparse.Namespace) -> None:
    print_json(summarize_downloaded_poscars(make_project(args), source_dir=args.source_dir))


def cmd_jobs_status(args: argparse.Namespace) -> None:
    project = make_project(args)
    if args.write_snapshot:
        out = write_jobs_snapshot(project, limit=args.limit)
        print_json({"snapshot": out})
    else:
        print_json(list_recorded_jobs(project, limit=args.limit))


def cmd_results_summarize(args: argparse.Namespace) -> None:
    print_json(summarize_results(make_project(args), root=args.scan_root))


def prompt(default: str | None = None) -> str:
    suffix = f" [{default}]" if default is not None else ""
    value = input(f"> {suffix}: ").strip()
    return value or (default or "")


def cmd_menu(args: argparse.Namespace) -> None:
    project = make_project(args)
    main_menu(project)


def cmd_web(args: argparse.Namespace) -> None:
    from .web.__main__ import main as web_main
    options=['--state-dir',str(Path(args.root)/'.surfacekit-web'),'--port',str(args.port),'--host',args.host]
    if args.no_browser:options.append('--no-browser')
    web_main(options)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="surfacekit",
        description=f"SiMatKit {DISPLAY_VERSION}: Surface and Interface Materials Toolkit",
    )
    parser.add_argument("--version", action="version", version=f"SiMatKit {DISPLAY_VERSION}")
    parser.add_argument("--root", default=".", help="Project root")
    sub = parser.add_subparsers(dest="command")
    web = sub.add_parser('web', help='Start the local SurfaceKit web workbench (install [web] extra)')
    web.add_argument('--port',type=int,default=8765)
    web.add_argument('--host',default='127.0.0.1')
    web.add_argument('--no-browser',action='store_true')
    web.set_defaults(func=cmd_web)

    init = sub.add_parser("init", help="Create project directories and SQLite DB")
    init.add_argument("--copy-legacy-baseline", action="store_true")
    init.set_defaults(func=cmd_init)

    inv = sub.add_parser("inventory", help="List legacy scripts and hashes")
    inv.set_defaults(func=cmd_inventory)

    menu = sub.add_parser("menu", help="Open the numbered interactive workflow menu")
    menu.set_defaults(func=cmd_menu)

    mp = sub.add_parser("mp", help="Materials Project workflows")
    mp_sub = mp.add_subparsers(dest="mp_command", required=True)
    mp_status = mp_sub.add_parser("api-status", help="Show Materials Project API key status")
    mp_status.set_defaults(func=cmd_mp_api_status)
    mp_set = mp_sub.add_parser("api-set", help="Save or update Materials Project API key")
    mp_set.set_defaults(func=cmd_mp_api_set)
    mp_lib_status = mp_sub.add_parser("library-status", help="Show Materials Project POSCAR library status")
    mp_lib_status.set_defaults(func=cmd_mp_library_status)
    mp_lib_set = mp_sub.add_parser("library-set", help="Set Materials Project POSCAR library path")
    mp_lib_set.add_argument("path")
    mp_lib_set.set_defaults(func=cmd_mp_library_set)
    mp_plan = mp_sub.add_parser("plan", help="Create an MP download plan")
    mp_plan.add_argument("--elements", required=True)
    mp_plan.add_argument("--energy-max", type=float, default=0.2)
    mp_plan.add_argument("--num-sites-max", type=int, default=200)
    mp_plan.add_argument("--query-mode", default=QUERY_MODE_COMBINATIONS, choices=["combinations", "full-system"])
    mp_plan.set_defaults(func=cmd_mp_plan)
    mp_download = mp_sub.add_parser("download", help="Download POSCAR files from Materials Project")
    mp_download.add_argument("--elements", required=True)
    mp_download.add_argument("--energy-max", type=float, default=0.2)
    mp_download.add_argument("--num-sites-max", type=int, default=200)
    mp_download.add_argument("--query-mode", default=QUERY_MODE_COMBINATIONS, choices=["combinations", "full-system"])
    mp_download.add_argument("--name")
    mp_download.set_defaults(func=cmd_mp_download)
    mp_import = mp_sub.add_parser("import", help="Import MP library POSCAR files into the current project")
    mp_import.add_argument("--source-dir")
    mp_import.add_argument("--mode", default="copy", choices=["copy", "reference"])
    mp_import.add_argument("--limit", type=int)
    mp_import.set_defaults(func=cmd_mp_import)
    mp_summary = mp_sub.add_parser("summarize", help="Summarize downloaded POSCAR files")
    mp_summary.add_argument("--source-dir")
    mp_summary.set_defaults(func=cmd_mp_summarize)

    bulk = sub.add_parser("bulk", help="Bulk workflows")
    bulk_sub = bulk.add_subparsers(dest="bulk_command", required=True)
    bulk_poscar = bulk_sub.add_parser("poscar-analyze", help="Analyze POSCAR symmetry and lattice information")
    bulk_poscar.add_argument("--source", default=".")
    bulk_poscar.add_argument("--mode", default="auto", choices=["auto", "single", "all"])
    bulk_poscar.add_argument("--symprec", type=float, default=0.01)
    bulk_poscar.set_defaults(func=cmd_bulk_poscar_analyze)
    bulk_gen = bulk_sub.add_parser("generate", help="Generate legacy-compatible bulk VASP input directories")
    bulk_gen.add_argument("--poscar", default="POSCAR")
    bulk_gen.add_argument("--scales", required=True, help='Example: "0.98 1.00 1.02"')
    bulk_gen.add_argument("--name")
    bulk_gen.add_argument("--queue")
    bulk_gen.add_argument("--submit", action="store_true", help="Submit through scheduler; dry_run follows workflow.toml")
    bulk_gen.add_argument("--prepare-potcar", action="store_true")
    bulk_gen.set_defaults(func=cmd_bulk_generate)
    bulk_sym = bulk_sub.add_parser("generate-symmetry", help="Generate symmetry-aware ISIF=2 bulk scan inputs")
    bulk_sym.add_argument("--source", default=".")
    bulk_sym.add_argument("--scales", default="0.98 0.99 1.00 1.01 1.02")
    bulk_sym.add_argument("--mode", default="auto", choices=["auto", "single", "all"])
    bulk_sym.add_argument("--symmetry-mode", default="preserve_input", choices=["preserve_input", "conventional", "refined", "primitive", "none"])
    bulk_sym.add_argument("--symprec", type=float, default=0.01)
    bulk_sym.add_argument("--queue")
    bulk_sym.add_argument("--submit", action="store_true")
    bulk_sym.add_argument("--no-potcar", action="store_true")
    bulk_sym.add_argument("--no-lsf", action="store_true")
    bulk_sym.add_argument("--kspacing", type=float, help=KSPACING_HELP)
    bulk_sym.set_defaults(func=cmd_bulk_generate_symmetry)
    bulk_an = bulk_sub.add_parser("analyze", help="Analyze bulk scan results and run EOS fitting")
    bulk_an.add_argument("--scan-root")
    bulk_an.set_defaults(func=cmd_bulk_analyze)
    bulk_opt = bulk_sub.add_parser("optimized", help="Export optimized bulk structures")
    bulk_opt.add_argument("--scan-root")
    bulk_opt.set_defaults(func=cmd_bulk_optimized)
    bulk_refine = bulk_sub.add_parser("refine", help="Generate refinement scan points near optimum")
    bulk_refine.add_argument("--scan-root")
    bulk_refine.add_argument("--span", type=float, default=0.01)
    bulk_refine.add_argument("--step", type=float, default=0.005)
    bulk_refine.add_argument("--queue")
    bulk_refine.add_argument("--no-potcar", action="store_true")
    bulk_refine.set_defaults(func=cmd_bulk_refine)

    surface = sub.add_parser("surface", help="Surface workflows")
    surface_sub = surface.add_subparsers(dest="surface_command", required=True)
    surface_analyze = surface_sub.add_parser("analyze-poscar", help="Analyze bulk POSCAR symmetry and lattice information for slab generation")
    surface_analyze.add_argument("--source", default=".")
    surface_analyze.add_argument("--mode", default="auto", choices=["auto", "single", "all"])
    surface_analyze.add_argument("--symprec", type=float, default=0.01)
    surface_analyze.set_defaults(func=cmd_surface_analyze_poscar)
    surface_gen = surface_sub.add_parser("generate-slabs", help="Generate slab models and complete VASP input packages")
    surface_gen.add_argument("--poscar", default="POSCAR")
    surface_gen.add_argument("--max-miller", type=int, default=3)
    surface_gen.add_argument("--surfaces", default="all", help='Example: "111" or "100 111 211" or "all"')
    surface_gen.add_argument("--layers", default="6", help='Example: "6" or "4-8"')
    surface_gen.add_argument("--terminations", default="all", help='Example: "1" or "1 2" or "all"')
    surface_gen.add_argument("--symprec", type=float, default=0.01)
    surface_gen.add_argument("--supercell-mode", default="none", choices=["none", "diagonal", "named_surface_cell", "matrix2d"])
    surface_gen.add_argument("--diagonal", help='Two integers for diagonal mode, for example: "2 2"')
    surface_gen.add_argument("--matrix2d", help='Four integers for matrix2d mode, for example: "2 1 -1 3"')
    surface_gen.add_argument("--named", help='Named surface cell, for example: "sqrt3xsqrt3_R30" or "r111xr111"')
    surface_gen.add_argument("--fixed-bottom-layers", type=int, default=0)
    surface_gen.add_argument("--kspacing", type=float, help=KSPACING_HELP)
    surface_gen.add_argument("--queue")
    surface_gen.add_argument("--submit", action="store_true")
    surface_gen.add_argument("--no-potcar", action="store_true")
    surface_gen.add_argument("--output-root")
    surface_gen.set_defaults(func=cmd_surface_generate_slabs)
    surface_slip = surface_sub.add_parser(
        "local-slip",
        help="Apply a local top-layer registry slip to an existing FCC(111)/HCP(0001) slab",
    )
    surface_slip.add_argument("--poscar", default="POSCAR")
    surface_slip.add_argument("--shape", choices=["triangle", "parallelogram", "hexagon"], default="triangle")
    surface_slip.add_argument("--center-atom", type=int, required=True, help="1-based top-layer POSCAR atom index")
    surface_slip.add_argument("--size", type=int, nargs="+", default=[6], help="One integer, or two for parallelogram; exact-C3 triangle default: 6")
    surface_slip.add_argument("--orientation", type=int, default=1)
    surface_slip.add_argument(
        "--search-engine",
        choices=["auto", "c3_fast", "deterministic_fast", "exhaustive"],
        default="auto",
        help="auto uses the fast exact-C3 generator for a triangular patch; exhaustive is the legacy MILP/Delaunay research search",
    )
    surface_slip.add_argument("--c3-center", choices=["auto", "atom", "fcc_hollow", "hcp_hollow"], default="auto")
    surface_slip.add_argument("--triangle-orientation", choices=["up", "down"], default="up")
    c3_delta_group = surface_slip.add_mutually_exclusive_group()
    c3_delta_group.add_argument(
        "--c3-delta-range",
        type=int,
        nargs=2,
        metavar=("MIN", "MAX"),
        help="Inclusive total delta-N bounds; allowed values are orientation-specific and separated by 3; default: -6 18",
    )
    c3_delta_group.add_argument(
        "--c3-delta-n",
        help='Explicit exact-C3 total delta-N values; values must match the orientation-specific modulo-3 residue reported by preflight',
    )
    surface_slip.add_argument("--c3-candidates-per-delta", type=int, default=6)
    surface_slip.add_argument(
        "--include-c3-exchange",
        action="store_true",
        help="Advanced: also generate simultaneous delete/add exchange candidates inside the active C3 seam",
    )
    surface_slip.add_argument(
        "--c3-boundary-shell-rows",
        "--c3-max-boundary-shell-rows",
        dest="c3_boundary_shell_rows",
        type=int,
        choices=[1, 2, 3],
        default=1,
        help="Exact mutable C3 seam rows; default 1. Values 2/3 are advanced and never selected automatically from delta-N bounds.",
    )
    surface_slip.add_argument(
        "--c3-height-mode",
        choices=["planar", "outward", "both"],
        default="both",
        help="Height families for exact-C3 seam additions; default: both",
    )
    surface_slip.add_argument("--slip-direction", default="auto", choices=["auto", "1", "2", "3"])
    surface_slip.add_argument(
        "--construction-mode",
        choices=["boundary_ensemble", "continuous_wall", "rigid_overlap"],
        default="boundary_ensemble",
        help="For patch, boundary_ensemble keeps every patch/far-field core atom ideal and searches only the smallest outer shell",
    )
    surface_slip.add_argument(
        "--transition-width",
        default="auto",
        help="For the recommended patch ensemble: mutable outer shell auto/1..3; for continuous walls: width auto/1..6",
    )
    surface_slip.add_argument(
        "--domain-topology",
        choices=["patch", "periodic_stripe_pair"],
        default="patch",
        help="patch is recommended and keeps an exact shifted region with only a minimal outer shell mutable",
    )
    surface_slip.add_argument("--gap-alpha", type=float, default=1.30, help="Maximum patch-edge to boundary-connector distance in units of d_NN")
    surface_slip.add_argument("--density-deltas", default="-1 0 1", help='Top-layer density changes, for example "-1 0 1"')
    surface_slip.add_argument("--max-candidates", type=int, default=100)
    surface_slip.add_argument("--search-preset", choices=["conservative", "balanced", "broad"], default="balanced")
    surface_slip.add_argument("--core-policy", choices=["staged"], default="staged")
    surface_slip.add_argument("--wall-pairing", choices=["equivalent", "independent"], default="equivalent")
    surface_slip.add_argument(
        "--delta-n-per-wall", "--boundary-delta-n",
        dest="delta_n_per_wall",
        default="-1 0 1",
        help='For patch: total compact-boundary atom changes; for stripe pair: changes per wall',
    )
    surface_slip.add_argument("--boundary-element", help="Required for a mixed-element top layer")
    surface_slip.add_argument(
        "--boundary-mode",
        choices=["preserve_shifted", "minimum_delete"],
        default="preserve_shifted",
        help="Legacy rigid_overlap collision-removal policy",
    )
    surface_slip.add_argument("--conflict-alpha", type=float, default=0.75)
    surface_slip.add_argument("--layer-tolerance", type=float, default=0.35, help="Layer grouping tolerance in A")
    surface_slip.add_argument("--kspacing", type=float, help=KSPACING_HELP)
    surface_slip.add_argument("--output-root")
    surface_slip.add_argument("--preview-only", action="store_true")
    surface_slip.add_argument("--no-potcar", action="store_true")
    surface_slip.add_argument("--calculator-factory", help="Trusted ASE Calculator factory in module:function form")
    surface_slip.add_argument("--calculator-config", help="JSON kwargs file passed to the calculator factory")
    surface_slip.add_argument(
        "--pre-relax",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="Run calculator registry sampling and constrained ASE pre-relaxation for the shortlist",
    )
    surface_slip.add_argument("--registry-grid", type=int, help="Odd registry-energy grid size, default 7")
    surface_slip.add_argument("--fmax", type=float, help="ASE pre-relaxation force threshold in eV/A")
    surface_slip.add_argument("--max-steps", type=int, help="Maximum FIRE steps per relaxation stage")
    surface_slip.add_argument(
        "--height-policy",
        choices=["planar", "planar_and_outward"],
        default="planar_and_outward",
    )
    surface_slip.add_argument("--buckling-max-ratio", type=float, default=0.30)
    surface_slip.add_argument("--bridge-adatom-max-ratio", type=float, default=0.75)
    surface_slip.add_argument(
        "--symmetry-mode", choices=["both", "preserve", "annotate"], default="both"
    )
    surface_slip.add_argument("--expand-direction-star", action="store_true")
    surface_slip.add_argument(
        "--output-policy",
        choices=["funnel", "full"],
        default="funnel",
        help="Candidate VASP selection for staged_legacy output; flat_constrained always writes all",
    )
    surface_slip.add_argument(
        "--output-layout",
        choices=["auto", "flat_constrained", "staged_legacy"],
        default="auto",
        help="auto uses one complete flat constrained workdir per c3_fast candidate",
    )
    surface_slip.add_argument(
        "--vasp-shortlist-per-delta",
        type=int,
        default=None,
        help="Used by staged_legacy only; flat_constrained writes every accepted candidate",
    )
    surface_slip.add_argument("--pre-relax-per-delta", type=int, default=3)
    surface_slip.add_argument("--write-full-release-validation", action="store_true")
    surface_slip.set_defaults(func=cmd_surface_local_slip)
    surface_slip_release = surface_sub.add_parser(
        "local-slip-release",
        help="Prepare diagnostic full-release VASP input from a constrained registry-boundary CONTCAR",
    )
    surface_slip_release.add_argument("--candidate-dir", required=True)
    surface_slip_release.add_argument("--allow-unconverged", action="store_true")
    surface_slip_release.add_argument("--kspacing", type=float, help=KSPACING_HELP)
    surface_slip_release.add_argument("--no-potcar", action="store_true")
    surface_slip_release.set_defaults(func=cmd_surface_local_slip_release)
    triangle_slip = surface_sub.add_parser(
        "triangle-contraction-slip",
        help="Build two equally scaled regular triangles with three empty periodic channels",
    )
    triangle_slip.add_argument("--poscar", default="POSCAR")
    triangle_slip.add_argument("--center-atom", type=int, required=True, help="1-based top-layer atom location hint")
    triangle_slip.add_argument("--edge-atom-count", type=int, required=True, help="n lattice atoms on each inner triangle edge")
    triangle_slip.add_argument("--orientation", choices=["up", "down"], default="up")
    triangle_slip.add_argument("--compression", type=float, help="Common contraction of both regular triangles in 0..0.30")
    triangle_slip.add_argument("--construction-mode", choices=['flexible_triangle_channels','paired_triangle_channels','boundary_redistributed', 'legacy_rigid'], default='paired_triangle_channels')
    triangle_slip.add_argument("--edge-row-lengths", default='auto', help="Flexible mode: auto, 0 (no rows), or comma-separated lengths")
    triangle_slip.add_argument("--max-corner-atoms", type=int, default=9, help="Flexible mode: total vertex decoration budget, multiple of 3")
    triangle_slip.add_argument("--max-net-added-atoms", type=int, default=9, help="Flexible mode: maximum top-layer net increase, multiple of 3")
    triangle_slip.add_argument("--max-decoration-trials", type=int, default=2000)
    triangle_slip.add_argument("--max-output-structures", type=int, default=50)
    triangle_slip.add_argument("--outer-edge-atom-count", default='max', help="Largest feasible outer solid triangle, or explicit integer size")
    triangle_slip.add_argument("--channel-width-min-ratio", type=float, default=.9, help="Minimum width / g0, g0=2*dNN/sqrt(3)")
    triangle_slip.add_argument("--channel-width-max-ratio", type=float, default=1.1, help="Maximum width / g0")
    triangle_slip.add_argument("--boundary-width-rows", choices=['auto','1','2','3'], default='auto')
    triangle_slip.add_argument("--symmetry-policy", choices=['strict', 'strict_then_corner_relaxed'], default='strict_then_corner_relaxed')
    triangle_slip.add_argument("--corner-c3-tolerance-ratio", type=float, default=.10)
    triangle_slip.add_argument("--compression-min", type=float)
    triangle_slip.add_argument("--compression-max", type=float)
    triangle_slip.add_argument("--compression-step", type=float, default=0.02)
    triangle_slip.add_argument("--translation-branch", choices=["auto", "1", "2"], default="auto")
    triangle_slip.add_argument("--max-vertex-edit-atoms", type=int, default=9)
    triangle_slip.add_argument("--max-composition-trials", type=int, default=128)
    triangle_slip.add_argument("--layer-tolerance", type=float, default=0.35)
    triangle_slip.add_argument("--preview-only", action="store_true")
    triangle_slip.add_argument("--write-provisional", action="store_true")
    triangle_slip.add_argument("--progress", action=argparse.BooleanOptionalAction, default=True)
    triangle_slip.add_argument("--output-root")
    triangle_slip.add_argument("--kspacing", type=float, help=KSPACING_HELP)
    triangle_slip.add_argument("--no-potcar", action="store_true")
    triangle_slip.set_defaults(func=cmd_surface_triangle_contraction_slip)
    surface_summary = surface_sub.add_parser("summarize", help="Summarize generated slab outputs")
    surface_summary.add_argument("--output-root")
    surface_summary.set_defaults(func=cmd_surface_summarize)
    surface_records = surface_sub.add_parser("list-records", help="List recorded surface workflow tasks")
    surface_records.add_argument("--limit", type=int, default=20)
    surface_records.set_defaults(func=cmd_surface_list_records)
    surface_symm = surface_sub.add_parser("symmetry", help="Surface wallpaper-group symmetry workflows")
    surface_symm.add_argument("--poscar", default="POSCAR")
    surface_symm.set_defaults(func=cmd_surface_symmetry)
    symm_sub = surface_symm.add_subparsers(dest="symmetry_command")

    def add_symmetry_source_args(parser: argparse.ArgumentParser) -> None:
        parser.add_argument("--source", default="POSCAR")
        parser.add_argument("--slab-name")
        parser.add_argument("--output-root")
        parser.add_argument("--analysis-basis", default="atomic_primitive",
                            choices=["atomic_primitive", "input_cell_metric"])
        parser.add_argument("--symmetry-origin", default="0 0", metavar="UV",
                            help="Fractional input-cell origin as 'u v'")
        parser.add_argument("--basis-orientation", default="standard")

    symm_analyze = symm_sub.add_parser("analyze", help="Analyze 2D lattice and wallpaper group candidates")
    add_symmetry_source_args(symm_analyze)
    symm_analyze.add_argument("--source-mode", default="slab", choices=["slab", "bulk", "slab_mode", "bulk_mode"])
    symm_analyze.add_argument("--bulk-miller", default="111")
    symm_analyze.add_argument("--bulk-layers", default="6")
    symm_analyze.add_argument("--bulk-terminations", default="all")
    symm_analyze.add_argument("--symprec", type=float, default=0.01)
    symm_analyze.add_argument("--supercell-mode", default="none", choices=["none", "diagonal", "named_surface_cell", "matrix2d"])
    symm_analyze.add_argument("--diagonal")
    symm_analyze.add_argument("--matrix2d")
    symm_analyze.add_argument("--named")
    symm_analyze.add_argument("--atom-scope", default="top", choices=["top", "top_n", "all"])
    symm_analyze.add_argument("--top-layers", type=int, default=1)
    symm_analyze.add_argument("--elements", help="Optional space-separated surface elements")
    symm_analyze.add_argument("--xy-tolerance", type=float, default=0.05, help="In-plane atom matching tolerance in A")
    symm_analyze.add_argument("--z-tolerance", type=float, default=0.05, help="Surface-normal atom matching tolerance in A")
    symm_analyze.add_argument("--layer-tolerance", type=float, default=0.20, help="Layer clustering tolerance in A")
    symm_analyze.set_defaults(func=cmd_surface_symmetry_analyze)

    symm_au = symm_sub.add_parser("asymmetric-unit", help="Generate asymmetric surface unit for a wallpaper group")
    add_symmetry_source_args(symm_au)
    symm_au.add_argument("--parent-group", default="p1")
    symm_au.add_argument("--include-subgroups", action="store_true")
    symm_au.add_argument("--allow-override", action="store_true", help="Allow a metric-compatible group that failed atomic validation")
    symm_au.add_argument("--atom-scope", default="top", choices=["top", "top_n", "all"])
    symm_au.add_argument("--top-layers", type=int, default=1)
    symm_au.add_argument("--elements")
    symm_au.add_argument("--xy-tolerance", type=float, default=0.05)
    symm_au.add_argument("--z-tolerance", type=float, default=0.05)
    symm_au.set_defaults(func=cmd_surface_symmetry_asymmetric_unit)

    symm_seeds = symm_sub.add_parser("seeds", help="Generate adsorption seed sites in the asymmetric unit")
    add_symmetry_source_args(symm_seeds)
    symm_seeds.add_argument("--source-mode", default="slab", choices=["slab", "bulk", "slab_mode", "bulk_mode"])
    symm_seeds.add_argument("--bulk-miller", default="111")
    symm_seeds.add_argument("--bulk-layers", default="6")
    symm_seeds.add_argument("--bulk-terminations", default="all")
    symm_seeds.add_argument("--symprec", type=float, default=0.01)
    symm_seeds.add_argument("--supercell-mode", default="none", choices=["none", "diagonal", "named_surface_cell", "matrix2d"])
    symm_seeds.add_argument("--diagonal")
    symm_seeds.add_argument("--matrix2d")
    symm_seeds.add_argument("--named")
    symm_seeds.add_argument("--parent-group", default="p1")
    symm_seeds.add_argument("--wallpaper-group")
    symm_seeds.add_argument("--seed-mode", default="physical_sites", choices=["physical_sites", "fixed_spacing_grid", "fixed_spacing"])
    symm_seeds.add_argument("--site-pool", choices=["physical_sites", "fixed_spacing_grid"])
    symm_seeds.add_argument("--domain-kind", default="search_domain", choices=["search_domain", "validation_domain"])
    symm_seeds.add_argument("--adsorbate-elements", default="H",
                            help="One to five element symbols, space separated")
    symm_seeds.add_argument("--spacing", default="2.0", metavar="A|auto",
                            help="Grid spacing in A for fixed-spacing grids, or 'auto' from covalent radii")
    symm_seeds.add_argument("--height", type=float, default=2.0)
    symm_seeds.add_argument("--allow-special-positions", action=argparse.BooleanOptionalAction, default=None)
    symm_seeds.add_argument("--enumeration-mode", default="single_test", choices=["single_test", "full_occupancy_enumeration", "fixed_total_occupied", "occupied_range"])
    symm_seeds.add_argument("--exact-total-occupied", type=int)
    symm_seeds.add_argument("--max-output-structures", type=int, default=100)
    symm_seeds.add_argument("--min-ads-ads-dist", type=float, default=1.2)
    symm_seeds.add_argument("--min-ads-slab-dist", type=float, default=1.0)
    symm_seeds.add_argument("--reuse-bundle", action="store_true")
    symm_seeds.add_argument("--generate-structures", action="store_true", help="Generate one single-adsorbate structure per accepted inequivalent seed")
    symm_seeds.add_argument("--height-mode", default="manual_height",
                            choices=["manual_height", "radius_scan", "reference_bond", "manual_bond"])
    symm_seeds.add_argument("--height-sampling-policy", default="recommended", choices=["recommended", "scan"])
    symm_seeds.add_argument("--reference-poscar", action="append", default=[])
    symm_seeds.add_argument("--manual-bond", type=float)
    symm_seeds.add_argument("--bond-length-tolerance", type=float, default=0.10,
                            help="Fractional bond-length window, e.g. 0.10 for 0.9x-1.1x")
    symm_seeds.add_argument("--bond-length-steps", type=int, default=5)
    symm_seeds.add_argument("--allow-override", action="store_true")
    symm_seeds.add_argument("--atom-scope", default="top", choices=["top", "top_n", "all"])
    symm_seeds.add_argument("--top-layers", type=int, default=1)
    symm_seeds.add_argument("--elements")
    symm_seeds.add_argument("--xy-tolerance", type=float, default=0.05)
    symm_seeds.add_argument("--z-tolerance", type=float, default=0.05)
    symm_seeds.set_defaults(func=cmd_surface_symmetry_seeds)

    symm_ads = symm_sub.add_parser("generate-adsorption", help="Generate adsorption structures from symmetry seeds")
    add_symmetry_source_args(symm_ads)
    symm_ads.add_argument("--parent-group", default="p1")
    symm_ads.add_argument("--wallpaper-group")
    symm_ads.add_argument("--seed-mode", default="physical_sites",
                          choices=["physical_sites", "physical_snap_grid", "lattice_aligned_grid",
                                   "fixed_spacing_grid"])
    symm_ads.add_argument("--site-pool",
                          choices=["physical_sites", "physical_snap_grid", "lattice_aligned_grid",
                                   "fixed_spacing_grid"])
    symm_ads.add_argument("--independent-orbit-count", type=int, default=1)
    symm_ads.add_argument("--independent-orbit-counts",
                          help="ASU K list/range: 1,3,5; 1..5; 1..9:2; or all")
    symm_ads.add_argument("--domain-kind", default="search_domain", choices=["search_domain", "validation_domain"])
    symm_ads.add_argument("--adsorbate-elements", default="H")
    symm_ads.add_argument("--spacing", default="2.0", metavar="A|auto",
                          help="Grid spacing in A, or 'auto' from the adsorbate radii")
    symm_ads.add_argument("--height", type=float, default=2.0)
    symm_ads.add_argument("--wyckoff-line-spacing", type=float)
    symm_ads.add_argument("--enumeration-mode", default="single_test", choices=["single_test", "full_occupancy_enumeration", "fixed_total_occupied", "occupied_range"])
    symm_ads.add_argument("--exact-total-occupied", type=int)
    symm_ads.add_argument("--occupancy-selection", default="independent_orbits",
                          choices=["independent_orbits", "per_element_orbits", "total_adsorbates"])
    symm_ads.add_argument("--target-adsorbate-count", type=int)
    symm_ads.add_argument("--target-adsorbate-counts",
                          help="Final N list/range: 3,6,9; 3..12:3; or all")
    symm_ads.add_argument("--independent-orbit-count-by-element", action="append", default=[],
                          metavar="ELEMENT=COUNT")
    symm_ads.add_argument("--independent-orbit-range-by-element", action="append", default=[],
                          metavar="ELEMENT=MIN..MAX")
    symm_ads.add_argument("--occupancy-count-policy", default="exact",
                          choices=["exact", "ranges", "all_nonempty"])
    symm_ads.add_argument("--output-selection-policy", default="ranked_limit",
                          choices=["ranked_limit", "exhaustive"])
    symm_ads.add_argument("--no-special-grid-positions", action="store_true")
    symm_ads.add_argument("--dedup-basis", default="top_layer_plus_adsorbates",
                          choices=["top_layer_plus_adsorbates", "wallpaper_decoration"])
    symm_ads.add_argument("--allow-large-output", action="store_true")
    symm_ads.add_argument("--physical-site-policy", default="strict_same_site",
                          choices=["symmetry_priority", "strict_same_site", "strict_same_type"])
    symm_ads.add_argument("--grid-support-policy", default="nearest_surface_support",
                          choices=["nearest_surface_support"])
    symm_ads.add_argument("--physical-site-types", default="all",
                          help="Space/comma separated top, bridge, fcc_hollow, hcp_hollow, or all")
    symm_ads.add_argument("--physical-group-policy", default="keep_requested_group",
                          choices=["keep_requested_group", "highest_compatible_subgroup"])
    symm_ads.add_argument("--hollow-orbit-policy", default="merge_fcc_hcp",
                          choices=["merge_fcc_hcp", "separate"])
    symm_ads.add_argument("--lateral-spacing-mode", default="covalent_radius",
                          choices=["covalent_radius", "manual", "reference"])
    symm_ads.add_argument("--lateral-spacing", type=float,
                          help="Requested lateral spacing in A for manual spacing mode")
    symm_ads.add_argument("--spacing-reference-poscar", action="append", default=[],
                          help="Reference POSCAR file/directory used to estimate lateral spacing")
    symm_ads.add_argument("--allowed-seed-ids", default="all",
                          help="Allowed ASU seed IDs, e.g. '1 2 5-8' or all")
    symm_ads.add_argument("--excluded-seed-ids", default=None,
                          help="Excluded ASU seed IDs, e.g. '4 9-11'")
    symm_ads.add_argument("--excluded-site-families", default=None,
                          help="Comma/space separated site families to exclude")
    symm_ads.add_argument("--grid-catalog",
                          help="Locked lattice-aligned grid_catalog.json to reuse")
    symm_ads.add_argument("--grid-reuse-policy", default="prefer_locked",
                          choices=["prefer_locked", "create_new", "require_locked"])
    symm_ads.add_argument("--no-count-report", action="store_true")
    symm_ads.add_argument("--max-output-structures", type=int, default=100)
    symm_ads.add_argument("--min-ads-ads-dist", type=float, default=1.2)
    symm_ads.add_argument("--distance-policy", default="element_aware",
                          choices=["element_aware", "legacy_global"],
                          help="Element-pair hard minima (default) or the legacy shared cutoff")
    symm_ads.add_argument("--pair-distance", action="append", default=[],
                          metavar="PAIR=HARD[:TARGET[:BOND_MIN:BOND_MAX]]",
                          help="Override one adsorbate pair distance rule; repeat as needed")
    symm_ads.add_argument("--chemistry-profile",
                          help="p_au_au111 or a chemistry-profile JSON file")
    symm_ads.add_argument("--topology-policy", default="guided",
                          choices=["off", "guided", "strict"])
    symm_ads.add_argument("--pair-reference-poscar", action="append", default=[],
                          help="Reference POSCAR file/directory for adsorbate pair targets")
    symm_ads.add_argument("--min-ads-slab-dist", type=float, default=1.0)
    symm_ads.add_argument("--height-mode", default="radius_scan",
                          choices=["radius_scan", "reference_bond", "manual_bond", "manual_height"])
    symm_ads.add_argument("--height-sampling-policy", default="recommended", choices=["recommended", "scan"])
    symm_ads.add_argument("--reference-poscar", action="append", default=[])
    symm_ads.add_argument("--manual-bond", type=float)
    symm_ads.add_argument("--bond-length-tolerance", type=float, default=0.10,
                          help="Fractional bond-length window, e.g. 0.10 for 0.9x-1.1x")
    symm_ads.add_argument("--bond-length-steps", type=int, default=5)
    symm_ads.add_argument("--selective-dynamics-policy", default="preserve_source",
                          choices=["preserve_source", "bottom_layers"])
    symm_ads.add_argument("--kspacing", type=float)
    symm_ads.add_argument("--no-potcar", action="store_true")
    symm_ads.set_defaults(func=cmd_surface_symmetry_generate_adsorption)

    symm_grid = symm_sub.add_parser(
        "generate-grid-adsorption",
        help="Generate substrate-independent ASU free-grid atomic/rigid-fragment decorations")
    add_symmetry_source_args(symm_grid)
    symm_grid.add_argument("--wallpaper-group", default="p1")
    symm_grid.add_argument("--decoration-mode", default="atomic",
                           choices=["atomic", "reference_fragment", "mixed"])
    symm_grid.add_argument("--adsorbate-elements", default="H")
    symm_grid.add_argument("--fragment", action="append", default=[],
                           metavar="POSCAR:COUNT[:E=N,...]",
                           help="Connected rigid reference fragment; repeat for multiple templates")
    symm_grid.add_argument("--fragment-bond-scale", type=float, default=1.35)
    symm_grid.add_argument("--max-reference-fragments", type=int, default=100)
    symm_grid.add_argument("--fragment-anchor", type=int, help="1-based atom index inside each fragment")
    symm_grid.add_argument("--fragment-orientation", default="auto_principal_plane",
                           choices=["auto_principal_plane", "preserve_reference"])
    symm_grid.add_argument("--fragment-angle", type=float, action="append", default=[])
    symm_grid.add_argument("--fragment-normal-flip", action="store_true")
    symm_grid.add_argument("--independent-orbit-counts",
                           help="ASU decorator K count spec: 1,3,5; 1..5; 1..9:2; or all")
    symm_grid.add_argument("--target-adsorbate-counts",
                           help="Final atom N count spec: 3,6,9; 3..12:3; or all")
    symm_grid.add_argument("--final-count-by-element", action="append", default=[],
                           metavar="ELEMENT=COUNT_SPEC")
    symm_grid.add_argument("--asu-count-by-decorator", action="append", default=[],
                           metavar="LABEL=COUNT_SPEC",
                           help="ASU counts for atom:H or reference:1; repeat as needed")
    symm_grid.add_argument("--lateral-spacing-mode", default="covalent_radius",
                           choices=["covalent_radius", "manual", "reference"])
    symm_grid.add_argument("--lateral-spacing", type=float)
    symm_grid.add_argument("--spacing-reference-poscar", action="append", default=[])
    symm_grid.add_argument("--height-mode", default="radius_scan",
                           choices=["radius_scan", "reference_bond", "manual_bond", "manual_height"])
    symm_grid.add_argument("--height", type=float, default=2.0)
    symm_grid.add_argument("--manual-bond", type=float)
    symm_grid.add_argument("--reference-poscar", action="append", default=[])
    symm_grid.add_argument("--min-ads-ads-dist", type=float, default=1.2)
    symm_grid.add_argument("--min-ads-slab-dist", type=float, default=1.0)
    symm_grid.add_argument("--distance-policy", default="element_aware",
                           choices=["element_aware", "legacy_global"])
    symm_grid.add_argument("--pair-distance", action="append", default=[])
    symm_grid.add_argument("--chemistry-profile")
    symm_grid.add_argument("--topology-policy", default="guided", choices=["off", "guided", "strict"])
    symm_grid.add_argument("--output-selection-policy", default="ranked_limit",
                           choices=["ranked_limit", "exhaustive"])
    symm_grid.add_argument("--max-output-structures", type=int, default=100)
    symm_grid.add_argument("--allow-large-output", action="store_true")
    symm_grid.add_argument("--preview-only", action="store_true")
    symm_grid.add_argument("--kspacing", type=float)
    symm_grid.add_argument("--no-potcar", action="store_true")
    symm_grid.set_defaults(func=cmd_surface_symmetry_generate_grid_adsorption)

    symm_summary = symm_sub.add_parser("summarize", help="Summarize surface symmetry outputs")
    symm_summary.add_argument("--output-root")
    symm_summary.set_defaults(func=cmd_surface_symmetry_summarize)
    symm_records = symm_sub.add_parser("records", help="List surface-symmetry workflow records")
    symm_records.add_argument("--limit", type=int, default=50)
    symm_records.set_defaults(func=cmd_surface_symmetry_records)

    ads = sub.add_parser("adsorption", help="Adsorption workflows")
    ads_sub = ads.add_subparsers(dest="adsorption_command", required=True)
    def add_adsorption_base_args(parser: argparse.ArgumentParser) -> None:
        parser.add_argument("--mode", default="slab", choices=["slab", "bulk", "slab_mode", "bulk_mode"])
        parser.add_argument("--source", default=".")
        parser.add_argument("--slab-name", help="For slab mode, e.g. 111 or POSCAR111")
        parser.add_argument("--adsorbate-elements", default="H")
        parser.add_argument("--operation", default="surface_adsorption")
        parser.add_argument("--height", type=float, default=2.0)
        parser.add_argument("--symprec", type=float, default=0.01)
        parser.add_argument("--max-miller", type=int, default=3)
        parser.add_argument("--surfaces", default="111")
        parser.add_argument("--layers", default="6")
        parser.add_argument("--terminations", default="all")
        parser.add_argument("--supercell-mode", default="none", choices=["none", "diagonal", "named_surface_cell", "matrix2d"])
        parser.add_argument("--diagonal")
        parser.add_argument("--matrix2d")
        parser.add_argument("--named")
        parser.add_argument("--fixed-bottom-layers", type=int, default=0)
        parser.add_argument("--kspacing", type=float, help=KSPACING_HELP)
        parser.add_argument("--queue")
        parser.add_argument("--submit", action="store_true")
        parser.add_argument("--no-potcar", action="store_true")

    ads_single = ads_sub.add_parser("single", help="Generate single-atom adsorption structures")
    add_adsorption_base_args(ads_single)
    ads_single.add_argument("--height-mode", default="manual", choices=["manual", "reference_bond", "radius_scan"])
    ads_single.add_argument("--height-sampling", default="recommended", choices=["recommended", "scan"])
    ads_single.add_argument("--reference-poscar", action="append", help="Reference POSCAR for reference_bond height mode")
    ads_single.add_argument(
        "--selective-dynamics-policy",
        default="bottom_layers",
        choices=["bottom_layers", "preserve_source"],
    )
    ads_single.set_defaults(func=cmd_adsorption_single)
    ads_collective = ads_sub.add_parser(
        "collective",
        help="Generate equivalent-site adsorption structures at periodic or numerical coverages",
    )
    ads_collective.add_argument("--mode", default="slab", choices=["slab", "bulk", "slab_mode", "bulk_mode"])
    ads_collective.add_argument("--source", required=True)
    ads_collective.add_argument("--slab-name")
    ads_collective.add_argument("--adsorbate-element", default="H")
    ads_collective.add_argument(
        "--site-types",
        default="all",
        help="Separate site families: top, bridge, fcc_hollow, hcp_hollow, numeric choices, or all",
    )
    ads_collective.add_argument(
        "--template",
        action="append",
        choices=["2x2", "sqrt3xsqrt3_R30"],
        help="Strict periodic coverage template; repeat to request both",
    )
    ads_collective.add_argument("--repeat-cell", action="append", help="Custom m x n template, for example 2x3")
    ads_collective.add_argument("--coverage", action="append", help="Coverage value as decimal, fraction, or percent")
    ads_collective.add_argument("--coverage-range", type=float, nargs=3, metavar=("MIN", "MAX", "STEP"))
    ads_collective.add_argument("--fallback-candidates", type=int, default=6)
    ads_collective.add_argument("--height-mode", default="radius_scan", choices=["radius_scan", "manual", "reference_bond"])
    ads_collective.add_argument("--height", type=float, default=2.0)
    ads_collective.add_argument("--height-sampling", default="recommended", choices=["recommended", "scan"])
    ads_collective.add_argument("--reference-poscar", action="append")
    ads_collective.add_argument("--selective-dynamics-policy", default="preserve_source", choices=["preserve_source", "bottom_layers"])
    ads_collective.add_argument("--fixed-bottom-layers", type=int, default=0)
    ads_collective.add_argument("--supercell-mode", default="none", choices=["none", "diagonal", "named_surface_cell", "matrix2d"])
    ads_collective.add_argument("--diagonal")
    ads_collective.add_argument("--matrix2d")
    ads_collective.add_argument("--named")
    ads_collective.add_argument("--kspacing", type=float, help=KSPACING_HELP)
    ads_collective.add_argument("--output-root")
    ads_collective.add_argument("--preview-only", action="store_true")
    ads_collective.add_argument("--allow-large-output", action="store_true", help="Write more than 100 previewed structures")
    ads_collective.add_argument("--no-potcar", action="store_true")
    ads_collective.set_defaults(func=cmd_adsorption_collective)
    ads_two = ads_sub.add_parser("two", help="Generate two-atom adsorption structures")
    add_adsorption_base_args(ads_two)
    ads_two.add_argument("--adsorption-form", default="separate", choices=["separate", "dimer"])
    ads_two.add_argument("--min-distance", type=float, default=1.0)
    ads_two.add_argument("--distance-filter", default="all_valid_pairs", choices=["all_valid_pairs", "nearest_neighbor", "next_nearest_neighbor", "distance_range"])
    ads_two.add_argument("--distance-min", type=float)
    ads_two.add_argument("--distance-max", type=float)
    ads_two.add_argument("--shell-tol", type=float, default=0.05)
    ads_two.add_argument("--bond-length", type=float, default=1.5)
    ads_two.add_argument("--orientations", default="vertical")
    ads_two.add_argument("--include-swapped-order", action="store_true")
    ads_two.add_argument("--tilt-angle", type=float, default=45.0)
    ads_two.set_defaults(func=cmd_adsorption_two)
    ads_boundary = ads_sub.add_parser(
        "boundary-aware",
        help="Generate adsorption combinations on shifted, unshifted, and registry-boundary regions",
    )
    ads_boundary.add_argument("--source", required=True, help="One continuous registry-boundary candidate workdir")
    ads_boundary.add_argument("--adsorbate-element", default="H")
    ads_boundary.add_argument("--unshifted-count", type=int, help="Legacy count mode")
    ads_boundary.add_argument("--shifted-count", type=int, help="Legacy count mode")
    ads_boundary.add_argument("--boundary-count", type=int, help="Legacy count mode")
    ads_boundary.add_argument("--shifted-site", default="top", choices=["top", "bridge", "fcc_hollow", "hcp_hollow"])
    ads_boundary.add_argument("--shifted-coverage", default="off", choices=["off", "single", "one_c3_orbit", "c3_orbit_subset", "2x2", "sqrt3xsqrt3_R30"])
    ads_boundary.add_argument("--shifted-target-count", type=int, help="Exact shifted-interior adsorbate count for strict-C3 pattern mode")
    ads_boundary.add_argument("--unshifted-site", default="top", choices=["top", "bridge", "fcc_hollow", "hcp_hollow"])
    ads_boundary.add_argument("--unshifted-coverage", default="off", choices=["off", "single", "one_c3_orbit", "c3_orbit_subset", "2x2", "sqrt3xsqrt3_R30"])
    ads_boundary.add_argument("--unshifted-target-count", type=int, help="Exact unshifted-interior adsorbate count for strict-C3 pattern mode")
    ads_boundary.add_argument("--boundary-adsorbate-count", type=int, help="Exact total boundary count; must be a multiple of 3")
    ads_boundary.add_argument("--boundary-orbits", type=int, help="Compatibility option: number of complete C3 boundary-site orbits")
    ads_boundary.add_argument("--boundary-height-mode", default="both", choices=["planar", "outward", "both"])
    ads_boundary.add_argument("--source-structure-policy", default="audited_poscar", choices=["audited_poscar", "auto_relaxed"])
    ads_boundary.add_argument("--height", type=float, default=2.0)
    ads_boundary.add_argument(
        "--site-scope",
        default="cross_boundary",
        choices=["cross_boundary", "boundary_all", "regional"],
        help="cross_boundary requires every default boundary site to have support from both registry domains",
    )
    ads_boundary.add_argument(
        "--height-mode",
        default="radius_scan",
        choices=["manual", "reference_bond", "radius_scan"],
        help="Legacy height option; recipe mode uses --bond-length-mode",
    )
    ads_boundary.add_argument("--bond-length-mode", default="radius_scan", choices=["radius_scan", "reference_bond", "manual_bond", "manual_height"])
    ads_boundary.add_argument(
        "--height-sampling",
        default="recommended",
        choices=["recommended", "scan"],
        help="recommended uses the 1.00 radius estimate; scan emits 0.95/1.00/1.05 height variants",
    )
    ads_boundary.add_argument("--manual-bond", type=float, help="Target adsorbate-support bond length in A")
    ads_boundary.add_argument(
        "--reference-poscar",
        action="append",
        default=[],
        help="Reference POSCAR for reference_bond height mode; repeat for multiple files",
    )
    ads_boundary.add_argument("--min-distance", type=float, default=1.2)
    ads_boundary.add_argument(
        "--max-output-structures",
        type=int,
        default=100,
        help="Legacy/best-per-phase cap; exact template policy=all does not truncate",
    )
    ads_boundary.add_argument(
        "--template-subset-policy",
        default="all",
        choices=["all", "best_per_phase"],
        help="For exact 2x2/sqrt3 templates, emit every strict-C3 subset or one best subset per phase",
    )
    ads_boundary.add_argument(
        "--large-output-threshold",
        type=int,
        default=100,
        help="Require --allow-large-output above this number of structures",
    )
    ads_boundary.add_argument(
        "--allow-large-output",
        action="store_true",
        help="Write every exact template combination when the preview count exceeds the safety threshold",
    )
    ads_boundary.add_argument("--fixed-bottom-layers", type=int, default=0)
    ads_boundary.add_argument("--kspacing", type=float, help=KSPACING_HELP)
    ads_boundary.add_argument("--output-root")
    ads_boundary.add_argument("--preview-only", action="store_true")
    ads_boundary.add_argument("--no-potcar", action="store_true")
    ads_boundary.add_argument("--calculator-factory", help="Trusted ASE Calculator factory in module:function form")
    ads_boundary.add_argument("--calculator-config", help="JSON kwargs file passed to the calculator factory")
    ads_boundary.add_argument("--pre-relax", action=argparse.BooleanOptionalAction, default=None)
    ads_boundary.add_argument("--fmax", type=float, help="ASE pre-relaxation force threshold in eV/A")
    ads_boundary.add_argument("--max-steps", type=int, help="Maximum FIRE steps per relaxation stage")
    ads_boundary.set_defaults(func=cmd_adsorption_boundary_aware)
    ads_summary = ads_sub.add_parser("summarize", help="Summarize generated adsorption structures")
    ads_summary.add_argument("--output-root")
    ads_summary.set_defaults(func=cmd_adsorption_summarize)
    ads_records = ads_sub.add_parser("list-records", help="List recorded adsorption workflow tasks")
    ads_records.add_argument("--limit", type=int, default=20)
    ads_records.set_defaults(func=cmd_adsorption_list_records)
    ads_gen = ads_sub.add_parser("generate", help="Create a tracked adsorption generation task")
    ads_gen.add_argument("--surface-poscar", default="POSCAR")
    ads_gen.add_argument("--adsorbates", required=True)
    ads_gen.set_defaults(func=cmd_adsorption_generate)

    cluster = sub.add_parser("cluster", help="Cluster workflows")
    cluster_sub = cluster.add_subparsers(dest="cluster_command", required=True)
    cluster_gen = cluster_sub.add_parser("generate", help="Generate cluster structures")
    cluster_gen.add_argument("--elements", required=True)
    cluster_gen.add_argument("--sizes", required=True)
    cluster_gen.add_argument("--combo-mode", default="all", help="all, compounds, containing, or explicit combos like 'Cu Cu-P'")
    cluster_gen.add_argument("--containing", help="Elements that selected combinations must contain, for --combo-mode containing")
    cluster_gen.add_argument("--use-bulk", action="store_true")
    cluster_gen.add_argument("--bulk-threshold", type=int)
    cluster_gen.add_argument("--bulk-dir", default=".")
    cluster_gen.add_argument("--output-root")
    cluster_gen.add_argument("--queue")
    cluster_gen.add_argument("--submit", action="store_true")
    cluster_gen.add_argument("--no-vasp", action="store_true")
    cluster_gen.add_argument("--no-seed-references", action="store_true")
    cluster_gen.set_defaults(func=cmd_cluster_generate)
    cluster_plan = cluster_sub.add_parser("plan", help="Create a cluster generation plan only")
    cluster_plan.add_argument("--elements", required=True)
    cluster_plan.add_argument("--sizes")
    cluster_plan.set_defaults(func=cmd_cluster_plan)
    cluster_summary = cluster_sub.add_parser("summarize", help="Summarize generated cluster outputs")
    cluster_summary.add_argument("--output-root")
    cluster_summary.set_defaults(func=cmd_cluster_summarize)

    jobs = sub.add_parser("jobs", help="Job status workflows")
    jobs_sub = jobs.add_subparsers(dest="jobs_command", required=True)
    jobs_status = jobs_sub.add_parser("status", help="List recorded workflow tasks")
    jobs_status.add_argument("--limit", type=int, default=50)
    jobs_status.add_argument("--write-snapshot", action="store_true")
    jobs_status.set_defaults(func=cmd_jobs_status)

    results = sub.add_parser("results", help="Result analysis workflows")
    results_sub = results.add_subparsers(dest="results_command", required=True)
    res_sum = results_sub.add_parser("summarize", help="Summarize OUTCAR energies")
    res_sum.add_argument("--scan-root")
    res_sum.set_defaults(func=cmd_results_summarize)
    return parser


def main(argv: list[str] | None = None) -> None:
    if argv is None:
        argv = sys.argv[1:]
    if not argv:
        main_menu(Project("."))
        return
    parser = build_parser()
    args = parser.parse_args(argv)
    if not hasattr(args, "func"):
        main_menu(make_project(args))
        return
    args.func(args)
