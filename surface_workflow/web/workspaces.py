"""Material project creation and compact summaries for the web workbench."""
from __future__ import annotations

import base64
import hashlib
import json
import re
import tempfile
from pathlib import Path

from surface_workflow.config import DEFAULT_CONFIG_TEXT, update_config_values
from surface_workflow.project import CONFIGURED_ROOTS, Project

from . import files


def material_formula(data: bytes) -> str:
    from pymatgen.io.vasp.inputs import Poscar

    poscar = Poscar.from_str(data.decode('utf-8-sig'), read_velocities=False)
    if not poscar.true_names or not len(poscar.structure):
        raise ValueError('POSCAR 需要包含有效的元素名称和原子坐标。')
    return poscar.structure.composition.reduced_formula


def create_material(root, name, data_base64, sha256, source):
    data = base64.b64decode(data_base64, validate=True)
    if len(data) > files.EDITOR_MAX_BYTES or hashlib.sha256(data).hexdigest() != sha256:
        raise ValueError('源结构已改变或文件过大，请重新选择 POSCAR。')
    formula = material_formula(data)
    name = name.strip() or formula
    if not re.fullmatch(r'[\w][\w. -]{0,79}', name) or name.endswith('.'):
        raise ValueError('材料目录名可使用字母、数字、汉字、空格、点、下划线或连字符。')

    parent = files.path_for(root, 'materials')
    parent.mkdir(exist_ok=True)
    destination = parent / name
    if destination.exists() or destination.is_symlink():
        raise ValueError('这个材料目录已存在。请打开已有工作空间，或为另一种结构使用不同名称。')
    original = Project(root)
    source_config = original.root / 'workflow.toml'
    updates = {('directories', field): directory for directory, field in CONFIGURED_ROOTS.items()}
    updates.update({
        ('project', 'name'): name,
        ('directories', 'material_library'): str(original.material_library_root),
        ('directories', 'mp_library'): str(original.mp_library_root),
    })
    for field in ('potcar_root', 'potcar_pbe_root', 'potcar_lda_root'):
        updates['paths', field] = str(original.resolve_configured_path(getattr(original.config, field)))

    with tempfile.TemporaryDirectory(prefix='.material-', dir=parent) as directory:
        staged = Path(directory)
        config = staged / 'workflow.toml'
        config.write_bytes(source_config.read_bytes() if source_config.is_file() else DEFAULT_CONFIG_TEXT.encode('utf-8'))
        update_config_values(config, updates)
        material = Project(staged)
        for key, field in CONFIGURED_ROOTS.items():
            if str(getattr(material.config, field)) != key:
                raise ValueError('无法为材料隔离工作目录，请检查原项目 workflow.toml 的目录配置。')
        material.ensure_layout()
        poscar = material.path('inputs', 'bulk', 'POSCAR')
        poscar.parent.mkdir()
        poscar.write_bytes(data)
        for group in ('bulk', 'surface', 'adsorption'):
            material.path('generated', group).mkdir()
        (staged / 'material_info.json').write_text(json.dumps(
            {'formula': formula, 'source': source, 'source_sha256': sha256, 'poscar': 'inputs/bulk/POSCAR'},
            ensure_ascii=False, indent=2), encoding='utf-8')
        # A complete, nonempty workspace wins a concurrent creation of the same name.
        staged.rename(destination)
    return {'name': name, 'formula': formula, 'root': str(destination), 'poscar': 'inputs/bulk/POSCAR'}


def _download_history(root):
    task_root = Path(root).resolve() / '.surfacekit-web' / 'tasks'
    if not task_root.is_dir() or task_root.resolve() != task_root:
        return []
    rows = []
    for folder in sorted(task_root.iterdir(), key=lambda p: p.stat().st_mtime, reverse=True):
        if not folder.is_dir() or folder.is_symlink():
            continue
        try:
            state = json.loads((folder / 'status.json').read_text(encoding='utf-8'))
            if state['status'] != 'succeeded' or state['operation'] != 'mp_download':
                continue
            result = json.loads((folder / 'result.json').read_text(encoding='utf-8'))
            if result.get('output_dir'):
                rows.append({**{k: state.get(k) for k in ('id', 'created', 'finished')},
                             'result': {k: result.get(k) for k in ('output_dir', 'elements')}})
        except (OSError, ValueError, KeyError):
            continue
    return sorted(rows, key=lambda row: row['finished'] or row['created'], reverse=True)[:5]


def recent_mp(root, projects):
    rows = []
    partial = False
    for project in projects:
        try:
            rows.extend(dict(row, project_id=project['id'], project_name=project['name'])
                        for row in _download_history(project['root']))
        except OSError:
            partial = True
    return {'records': sorted(rows, key=lambda row: row['finished'] or row['created'], reverse=True)[:5],
            'partial': partial}


def recent_bulk(root):
    from surface_workflow.workflows.bulk import _bulk_scan_system_summary, is_scan_dir

    base = Project(root).path('generated', 'bulk')
    if not base.is_dir():
        return []
    folders = [folder for folder in base.iterdir() if folder.is_dir() and not folder.is_symlink()]
    candidates = [base] if any(is_scan_dir(folder) for folder in folders) else folders
    rows = []
    for folder in candidates:
        report = folder / 'bulk_analysis.json'
        children = [p for p in folder.iterdir() if p.is_dir() and is_scan_dir(p)]
        if not report.is_file() and not children:
            continue
        activity = [folder.stat().st_mtime]
        for path in [report, *(p / 'OUTCAR' for p in children)]:
            if path.is_file():
                activity.append(path.stat().st_mtime)
        rows.append((max(activity), folder))
    return [dict(_bulk_scan_system_summary(folder), updated=updated) for updated, folder in
            sorted(rows, key=lambda row: (row[0], row[1].name), reverse=True)[:6]]


def saved_bulk_eos(root, path):
    base = Project(root).path('generated', 'bulk')
    folder = files.path_for(base, path)
    report = files.path_for(folder, 'bulk_analysis.json')
    if not report.is_file():
        raise ValueError('这个扫描目录尚无 EOS/扫描分析结果。')
    analysis = json.loads(report.read_text(encoding='utf-8'))
    return {'scan_root': str(folder), 'analyses': [analysis]}
