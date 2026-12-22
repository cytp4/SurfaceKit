"""Archive a completed bulk calculation without changing local POSCAR export."""
import filecmp
import math
from pathlib import Path
import re
import shutil

from ..summary import write_workflow_json


def calculation_encut(workdir):
    values = {}
    pattern = re.compile(r'\bENCUT\s*=\s*([+\-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+\-]?\d+)?)', re.I)
    for name in ('OUTCAR','INCAR'):
        path = Path(workdir)/name
        if not path.is_file():
            continue
        with path.open(encoding='utf-8',errors='replace') as stream:
            for line in stream:
                if name == 'INCAR':
                    line = re.split(r'[!#]',line,maxsplit=1)[0]
                for match in pattern.finditer(line):
                    value = float(match[1].replace('D','E').replace('d','e'))
                    if math.isfinite(value) and value > 0:
                        values[name] = value
                if name == 'OUTCAR' and name in values:
                    break
    if not values:
        raise ValueError('No positive ENCUT was found in OUTCAR or INCAR; archive not created.')
    origin = 'OUTCAR' if 'OUTCAR' in values else 'INCAR'
    warnings = []
    if len(values)==2 and values['OUTCAR']!=values['INCAR']:
        warnings.append('INCAR and OUTCAR ENCUT differ; archived under actual OUTCAR ENCUT.')
    return dict(value_eV=values[origin],source=origin,detected=values,warnings=warnings)


def archive_bulk_calculation(workdir, scan_root, structure, *, archive_root=None,
                             local_export_method='best_calculated', symprec=.01):
    from .bulk import analyze_structure_object, bulk_generated_dir_name
    source = Path(workdir).resolve()
    encut = calculation_encut(source)
    info = analyze_structure_object(structure,symprec=symprec)
    label = bulk_generated_dir_name(structure,info,'preserve')
    root = Path(archive_root).expanduser().resolve() if archive_root is not None else Path.home()/'surfacekit_data'/'opt_bulk'
    material = root/label
    if material.resolve().is_relative_to(source):
        raise ValueError('Archive directory cannot be inside its source calculation directory.')
    material.mkdir(parents=True,exist_ok=True)
    base = f"ENCUT_{encut['value_eV']:.12g}"
    destination = material/base
    serial = 2
    while destination.exists() or destination.is_symlink():
        destination = material/f'{base}_run{serial}'
        serial += 1
    # Preserve complete calculation contents, including large VASP outputs and
    # symbolic links. Never run scripts or rewrite POSCAR/CONTCAR in the copy.
    shutil.copytree(source,destination,symlinks=True,copy_function=shutil.copy2)
    plots = {}; missing = []
    for name in ('energy_vs_volume.png','energy_vs_volume.pdf'):
        original = Path(scan_root)/name
        if not original.is_file():
            missing.append(name)
            continue
        target = material/name
        if target.exists() and not filecmp.cmp(original,target,shallow=False):
            target = material/f'{original.stem}_{destination.name}{original.suffix}'
            counter = 2
            while target.exists():
                target = material/f'{original.stem}_{destination.name}_{counter}{original.suffix}'
                counter += 1
        if not target.exists():
            shutil.copy2(original,target)
        plots[name] = str(target)
    record = dict(status='archived',source_workdir=str(source),source_scan_root=str(Path(scan_root).resolve()),
        archive_dir=str(destination),material_dir=str(material),encut=encut,structure_info=info,
        local_export_method=local_export_method,archived_structure_kind='best_converged_calculated',
        plots=plots,missing_plots=missing,warnings=list(encut['warnings']))
    if local_export_method!='best_calculated':
        record['warnings'].append('Local POSCAR is a fitted prediction; the archive is the best actual converged calculation, not a computed fitted point.')
    if missing:
        record['warnings'].append('Analysis plots not found: '+', '.join(missing))
    write_workflow_json(material/f'{destination.name}.archive.json',record)
    return record
