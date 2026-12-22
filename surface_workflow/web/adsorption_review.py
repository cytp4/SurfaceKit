"""Review, archive and prepare candidates from a completed Web adsorption batch."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os

import numpy as np
from pymatgen.io.vasp import Poscar

from ..project import Project
from ..summary import write_workflow_json
from ..workflows.adsorption import write_adsorption_structure_files
from ..workflows.jobs import missing_vasp_input_files
from ..workflows.surface import surface_case_has_calculation, surface_case_receipt, _surface_metadata_from_workdir
from ..workflows.slab_convergence import surface_convergence_workdirs
from ..workflows.surface_energy_reporting import inspect_analysis_result
from . import files, tasks
from .surface_review import _case, _in_flight, _record


def recent_slabs(root):
    project = Project(root)
    base = project.path('generated', 'surface').resolve()
    computed = []
    for folder in surface_convergence_workdirs(base):
        path = folder / 'CONTCAR'
        if not path.is_symlink() and path.is_file() and path.stat().st_size:
            computed.append((path.stat().st_mtime, path))
    rows = []
    for _, path in sorted(computed, reverse=True):
        if not inspect_analysis_result(path.parent, 'slab')['converged']:
            continue
        meta = _surface_metadata_from_workdir(path.parent)
        rows.append({'path': str(path), 'formula': meta.get('material_formula'),
                     'hkl': meta.get('surface_hkl'), 'layers': meta.get('requested_layers'),
                     'supercell': meta.get('supercell_label', path.parent.name)})
        if len(rows) == 12:
            break
    return rows


def _entry(root, task, output, row, index, active):
    folder = _case(output, row)
    archive = Path(root) / '.surfacekit-web' / 'adsorption-trash' / task / str(index)
    poscar = folder / 'POSCAR'
    has_poscar = not poscar.is_symlink() and poscar.is_file() and poscar.stat().st_size > 0
    manifest = _record(folder / 'case_info.json')
    receipt = surface_case_receipt(folder)
    protected = str(folder) in active or surface_case_has_calculation(folder, manifest, receipt)
    ready = has_poscar and not protected and manifest.get('workdir') == str(folder)
    return {'index': index, 'workdir': str(folder), 'has_poscar': has_poscar, 'protected': protected,
            'removed': archive.is_dir() and not folder.exists(), 'submit_ready': ready, 'removable': ready,
            'missing': missing_vasp_input_files(folder) if has_poscar else [], 'receipt': receipt,
            'edited': (folder / 'POSCAR.before_edit').is_file(),
            'fixed_atoms': manifest.get('selective_dynamics_fixed_atoms')}


def _apply_edit(root, folder, edit):
    source = files.path_for(root, edit)
    if not source.is_file() or source == folder / 'POSCAR':
        raise ValueError('请先从编辑器另存一份 POSCAR。')
    target = folder / 'POSCAR'
    old = Poscar.from_file(str(target), check_for_potcar=False)
    data = source.read_bytes()
    new = Poscar.from_str(data.decode('utf-8-sig'))
    if not np.allclose(old.structure.lattice.matrix, new.structure.lattice.matrix, rtol=0, atol=1e-7):
        raise ValueError('编辑后的 POSCAR 晶胞与此算例不同。')
    flags = new.selective_dynamics
    species_changed = old.site_symbols != new.site_symbols
    manifest = _record(folder / 'case_info.json')
    manifest.update(species_order=new.site_symbols, selective_dynamics_fixed_atoms=sum(not all(row) for row in flags) if flags is not None else 0,
                    edited_poscar=str(source))
    if species_changed:
        manifest.update(potcar_status='not_requested', potcar_sha256=None)
    with TemporaryDirectory(dir=folder, prefix='.poscar-edit-') as stage:
        staged = Path(stage)
        write_adsorption_structure_files(staged, new.structure, selective_dynamics=flags)
        (staged / 'POSCAR').write_bytes(data)
        write_workflow_json(staged / 'case_info.json', manifest)
        backup = folder / 'POSCAR.before_edit'
        if not backup.exists():
            backup.write_bytes(target.read_bytes())
        if species_changed:
            for name in ('POTCAR', 'INCAR'):
                path = folder / name
                if path.is_file():
                    path.replace(folder / (name + '.before_edit'))
        for name in ('POSCAR', 'adsorption.cif', 'adsorption.xyz', 'case_info.json'):
            os.replace(staged / name, folder / name)


def adsorption_review(root, task, remove=None, apply=None, edited_poscar=None):
    folder = tasks.directory(root, task)
    if folder.resolve() != folder or folder.is_symlink():
        raise ValueError('吸附批次记录超出项目范围。')
    state = _record(folder / 'status.json')
    result = _record(folder / 'result.json')
    if state.get('operation') != 'ads_models' or state.get('status') != 'succeeded':
        raise ValueError('请选择已完成的吸附构型生成任务。')
    output = files.path_for(root, result['output_root'])
    active, _ = _in_flight(root)
    cases = result.get('rows') or []
    if remove is not None or apply is not None:
        index = remove if remove is not None else apply
        if type(index) is not int or not 0 <= index < len(cases):
            raise ValueError('请选择本批生成的算例。')
        row = _entry(root, task, output, cases[index], index, active)
        if not row['removable']:
            raise ValueError('该算例已提交、已有计算结果或已移除。')
        if remove is not None:
            archive = files.path_for(root, Path(root) / '.surfacekit-web' / 'adsorption-trash' / task / str(index),
                                     allow_private=True)
            archive.parent.mkdir(parents=True, exist_ok=True)
            if archive.exists():
                raise ValueError('该算例已有回收记录。')
            Path(row['workdir']).rename(archive)
        else:
            _apply_edit(root, Path(row['workdir']), edited_poscar)
    return {'output_root': str(output), 'rows': [_entry(root, task, output, row, index, active)
                                                for index, row in enumerate(cases)]}
