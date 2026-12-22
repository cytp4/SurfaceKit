"""Read the existing optimized bulk libraries without scanning calculation outputs."""
import json
import re

from . import files
from .mp_sources import paths_on_host


def _public_path(root, path):
    try:
        return files.path_for(root, path)
    except (OSError, ValueError, RuntimeError):
        return None


def _read_record(root, path):
    file = _public_path(root, path)
    if file is None or not file.is_file():
        return {}
    try:
        result = json.loads(file.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return {}
    return result if isinstance(result, dict) else {}


def bulk_library(root):
    _, _, inputs, _, archive = paths_on_host(root)
    inputs = (inputs / 'bulk').resolve()
    archive = archive.resolve()
    records = []

    def add(base, folder, material, scope, manifest, encut=None):
        poscar = _public_path(base, folder / 'POSCAR')
        if poscar is None or not poscar.is_file():
            return
        info = manifest.get('structure_info')
        if not isinstance(info, dict):
            info = {}
        records.append(dict(scope=scope, directory=str(poscar.parent), poscar=str(poscar),
            material=material.name, material_dir=str(material) if scope == 'archive' else None,
            formula=info.get('reduced_formula') or info.get('formula') or material.name,
            space_group_symbol=info.get('space_group_symbol'),
            space_group_number=info.get('space_group_number'), cell_type=info.get('cell_type_estimate'),
            method=manifest.get('method'), source_scan_root=manifest.get('source_scan_root'),
            encut=encut, updated=poscar.stat().st_mtime))

    for folder in inputs.glob('opt_*'):
        if _public_path(inputs, folder) and folder.is_dir():
            metadata = _read_record(inputs, folder / 'optimized_bulk_manifest.json')
            add(inputs, folder, folder, 'inputs', metadata)

    for material in archive.iterdir() if archive.is_dir() else ():
        if not _public_path(archive, material) or not material.is_dir():
            continue
        for folder in (material, *material.iterdir()):
            if not _public_path(archive, folder) or not folder.is_dir():
                continue
            metadata = _read_record(archive, material / f'{folder.name}.archive.json')
            match = re.fullmatch(r'(?:ENCUT[_-]?)?(\d+(?:\.\d+)?)(?:_run\d+)?(?:\s*eV)?', folder.name, re.I)
            cutoff = metadata.get('encut')
            encut = cutoff.get('value_eV') if isinstance(cutoff, dict) else None
            if encut is None and match:
                encut = float(match[1])
            add(archive, folder, material, 'archive', metadata, encut)

    unique = {(row['scope'], row['poscar']): row for row in records}
    return dict(input_root=str(inputs), archive_root=str(archive),
                records=sorted(unique.values(), key=lambda row: (-row['updated'], row['directory'])))


def bulk_library_lattice(root, source, path):
    from surface_workflow.workflows.bulk import get_structure_metrics_from_poscar

    _, _, inputs, _, archive = paths_on_host(root)
    poscar = files.path_for(inputs / 'bulk' if source == 'inputs' else archive, path)
    if poscar.name != 'POSCAR' or not poscar.is_file():
        raise ValueError('请选择库中实际存在的 POSCAR。')
    return get_structure_metrics_from_poscar(poscar)
