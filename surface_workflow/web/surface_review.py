"""Review only cases belonging to a completed surface generation task."""
import json
from pathlib import Path

from ..project import Project
from ..workflows.jobs import missing_vasp_input_files
from ..workflows.surface import (inspect_surface_case, surface_case_has_calculation, surface_case_matches,
                                 surface_case_receipt, surface_case_record)
from . import files, tasks


def _record(path):
    return json.loads(path.read_text(encoding='utf-8')) if path.is_file() else {}


def _run(root, task):
    folder = tasks.directory(root, task)
    if folder.resolve() != folder:
        raise ValueError('表面任务记录超出项目范围。')
    state = _record(folder / 'status.json')
    if state.get('operation') != 'surface_generate' or state.get('status') != 'succeeded':
        raise ValueError('请选择已完成的表面生成任务。')
    result = _record(folder / 'result.json')
    project = Project(root)
    output = Path(result['output_root']).resolve()
    supported = (project.root, project.path('generated', 'surface').resolve())
    if not any(output.is_relative_to(base) for base in supported):
        raise ValueError('表面生成目录超出当前项目的输出范围。')
    files.check_public_parts(output.parts)
    return state, result, output


def _case(output, row):
    candidate = Path(row['workdir'])
    folder = files.path_for(output, candidate)
    if candidate != folder or folder == output:
        raise ValueError('算例目录当前指向其他位置。')
    return folder


def _in_flight(root):
    active = set()
    generating = False
    for path in tasks.task_root(root).glob('*/status.json'):
        state = _record(path)
        if state.get('status') in {'queued', 'running'}:
            generating |= state.get('operation') == 'surface_generate'
            params = state.get('parameters') or {}
            active.update(str((Path(root) / item).resolve()) for item in (params.get('workdirs') or []))
            if params.get('workdir'):
                active.add(str((Path(root) / params['workdir']).resolve()))
    return active, generating


def _entry(root, task, output, row, index, active, generating, finished):
    folder = _case(output, row)
    archive = Path(root) / '.surfacekit-web' / 'surface-trash' / task / str(index)
    receipt = surface_case_receipt(folder)
    metadata = folder / 'workflow.json'
    removed = archive.is_dir() and not folder.exists()
    manifest = surface_case_record(folder)
    geometry = inspect_surface_case(folder, manifest) if surface_case_matches(manifest, row) else {}
    has_poscar = bool(geometry)
    same_revision = has_poscar and (not finished or metadata.stat().st_mtime <= finished)
    idle = not (generating or str(folder) in active or row.get('job_id') or row.get('status') == 'submitted' or
                surface_case_has_calculation(folder, manifest, receipt))
    eligible = same_revision and idle and row.get('status') in {'created', 'dry_run', 'skipped_existing'}
    return {'index':index, 'workdir':str(folder), 'has_poscar':has_poscar, 'submit_ready':eligible,
            'removable':eligible, 'removed':removed, 'missing':missing_vasp_input_files(folder) if has_poscar else [],
            'needs_retry':row.get('status') in {'created', 'skipped_existing'} and not has_poscar and not removed and idle,
            'receipt':{key:receipt[key] for key in ('status', 'job_id', 'reason', 'missing') if key in receipt},
            'protected':not idle, 'recycle_path':str(archive) if removed else None,
            'geometry':geometry}


def surface_review(root, task, remove=None):
    state, result, output = _run(root, task)
    active, generating = _in_flight(root)
    rows = result.get('rows') or []
    if remove is not None:
        if type(remove) is not int or not 0 <= remove < len(rows):
            raise ValueError('请选择本批生成的算例。')
        row = _entry(root, task, output, rows[remove], remove, active, generating, state.get('finished'))
        if not row['removable']:
            raise ValueError('只能移除本次结果中已核实且尚未提交或计算的结构。若算例已更新，请打开最新生成结果。')
        target = files.path_for(root, Path(root) / '.surfacekit-web' / 'surface-trash' / task / str(remove), allow_private=True)
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            raise ValueError('该算例已有回收记录。')
        Path(row['workdir']).rename(target)
    return {'output_root':str(output), 'rows':[_entry(root, task, output, row, index, active, generating, state.get('finished'))
            for index, row in enumerate(rows)]}


def surface_case_view(root, task, record):
    _, result, output = _run(root, task)
    rows = result['rows']
    if type(record) is not int or not 0 <= record < len(rows):
        raise ValueError('请选择已生成的 slab。')
    folder = _case(output, rows[record])
    snapshot = files.structure(folder, 'POSCAR')
    return {'structure':{**snapshot, 'pbc':[True, True, False]}}
