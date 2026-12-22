"""Research tree operations execute on the computer holding the project files."""

from __future__ import annotations

from contextlib import contextmanager
from pathlib import Path
from typing import Literal
import hashlib
import json
import os
import re
import tempfile
import time
import uuid

from pydantic import BaseModel, ConfigDict, Field, model_validator
from . import files
from .research_parameters import Key, Settings, demo_structure, recommend, snapshot_settings


class ResearchRequest(BaseModel):
    model_config = ConfigDict(extra='forbid', str_strip_whitespace=True)
    action: Literal[
        'list', 'create', 'edit', 'branch', 'apply', 'restore', 'parameters', 'annotate', 'inspect'
    ]
    target: str | None = Field(default=None, pattern='^[0-9a-f]{32}$')
    expected: int | None = Field(default=None, ge=1)
    name: str | None = Field(default=None, min_length=1, max_length=100)
    note: str | None = Field(default=None, max_length=3000)
    favorite: bool | None = None
    status: Literal['active', 'archived', 'trash'] | None = None
    source: str | None = Field(default=None, max_length=2048)
    library: Literal['project', 'mp', 'inputs', 'archive', 'imported', 'slabs'] = 'project'
    sample: Literal['cu', 'cup2', 'slab', 'ag111', 'pag111', 'ag_bulk', 'p4'] | None = None
    version: int | None = Field(default=None, ge=1)
    title: str | None = Field(default=None, max_length=90)
    memo: str | None = Field(default=None, max_length=1500)
    settings: Settings | None = None
    unlocked: list[Key] = Field(default_factory=list, max_length=6)
    digest: str | None = Field(default=None, pattern='^[0-9a-f]{64}$')


def _inside(root, relative):
    path = root / relative
    if path.resolve() != path:
        raise ValueError('研究目录包含符号链接，请使用实际目录。')
    return path


@contextmanager
def _exclusive(directory):
    """Guard the read/check/replace transaction across independent SSH invocations."""
    lock = _inside(directory, 'index.lock')
    with lock.open('a+b') as handle:
        if os.name == 'nt':
            import msvcrt

            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl

            fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def _read(index):
    if not index.exists():
        return {}
    value = json.loads(index.read_text(encoding='utf-8'))
    if value.get('format') != 1 or not isinstance(value.get('records'), dict):
        raise ValueError('研究索引格式不匹配，未写入数据。')
    return value['records']


def _commit(index, records):
    with tempfile.NamedTemporaryFile(mode='w', encoding='utf8', dir=index.parent, delete=False) as tmp:
        try:
            json.dump(dict(format=1, records=records), tmp, ensure_ascii=False, allow_nan=False)
            tmp.flush()
            os.fsync(tmp.fileno())
            tmp.close()
            os.replace(tmp.name, index)
        finally:
            tmp.close()
            Path(tmp.name).unlink(missing_ok=True)


def _sample(key):
    if key == 'p4':
        from .research_cluster import demo

        return demo()
    if key in ('ag111', 'pag111', 'ag_bulk'):
        return demo_structure(key)
    sample = json.loads((Path(__file__).parents[1] / 'data/studio_samples.json').read_text())[key]
    symbols = list(dict.fromkeys(sample['elements']))

    def row(values):
        return ' '.join(map(str, values))

    return (
        '\n'.join(
            [
                f'SurfaceKit example {key}',
                '1.0',
                *map(row, sample['cell']),
                row(symbols),
                row(sample['elements'].count(el) for el in symbols),
                'Cartesian',
                *map(row, sample['positions']),
                '',
            ]
        )
        + '\n'
    ).encode()


class DraftTransfer(BaseModel):
    model_config = ConfigDict(extra='forbid', str_strip_whitespace=True)
    offline_task: str = Field(pattern='^[0-9a-f]{32}$')
    target: str | None = Field(default=None, pattern='^[0-9a-f]{32}$')
    project_name: str | None = Field(default=None, min_length=1, max_length=100)
    version: int = Field(ge=1)
    expected: int | None = Field(default=None, ge=1)
    name: str = Field(min_length=1, max_length=100)
    note: str = Field(default='', max_length=3000)

    @model_validator(mode='after')
    def destination(self):
        if bool(self.target) == bool(self.project_name) or bool(self.target) != bool(self.expected):
            raise ValueError('请选择现有课题或新建课题。')
        return self


def read_draft(root, body):
    root = Path(root).resolve()
    records = _read(_inside(root, '.surfacekit-web/research/index.json'))
    item = records.get(body.offline_task)
    if not item or item['status'] != 'active' or body.version > len(item['versions']):
        raise ValueError('未找到该离线版本，请重新选择。')
    version = item['versions'][body.version - 1]
    pattern = rf'SurfaceKit/{body.offline_task}/v{body.version:04d}-[a-f0-9]{{10}}/POSCAR'
    if not re.fullmatch(pattern, version['path']):
        raise ValueError('离线版本路径与任务不符。')
    _inside(root, version['path'])
    data = files.editor_read(root, version['path'])
    if data['sha256'] != version['digest']:
        raise ValueError('离线结构已在外部修改，请重新核对。')
    data['settings'] = Settings.model_validate(version.get('settings') or {}).model_dump()
    data['template'] = version.get('template')
    data['model_kind'] = version.get('model_kind')
    data['cluster_settings'] = version.get('cluster_settings')
    data['pattern_settings'] = version.get('pattern_settings')
    return data


def _thumbnail(doc):
    # Bounded orthographic projection for project cards. Keep the raw structure on its host.
    atoms = list(doc.records.values())
    if not atoms:
        return []
    points = []
    n = min(len(atoms), 72)
    for i in range(n):
        atom = atoms[round(i * (len(atoms) - 1) / max(1, n - 1))]
        x, y, z = atom.pos
        points.append(
            (
                0.87 * x - 0.5 * y,
                -0.25 * x - 0.435 * y - 0.866 * z,
                0.433 * x + 0.75 * y - 0.5 * z,
                doc.symbol(atom),
            )
        )
    xs, ys, *_ = zip(*points)
    cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
    scale = min(74 / max(1, max(xs) - min(xs)), 46 / max(1, max(ys) - min(ys)))
    return [
        [round(44 + (x - cx) * scale), round(30 + (y - cy) * scale), el]
        for x, y, _, el in sorted(points, key=lambda p: -p[2])
    ]


def _potcar(v):
    if 'potcar' not in v and v.get('source') and not v.get('origin'):
        return Path(v['source']).with_name('POTCAR').as_posix()
    return v.get('potcar')


def _snapshot(
    root,
    record,
    *,
    source=None,
    sample=None,
    digest=None,
    origin=None,
    edited=None,
    previous=None,
    event='import',
    request=None,
    operations=None,
    library='project',
):
    from .editor_backend.poscar import PoscarDocument

    if (source and sample) or (not source and not sample and edited is None):
        raise ValueError('请选择一个结构文件或一个示例。')
    if not source and edited is not None:
        data = edited
    elif sample:
        data = _sample(sample)
    else:
        base = root
        if library != 'project':
            from .mp_sources import paths_on_host

            _, mp, inputs, generated, archive = paths_on_host(root)
            base = {
                'mp': mp,
                'inputs': inputs / 'bulk',
                'imported': inputs / 'bulk' / 'from_mp',
                'archive': archive,
                'slabs': generated / 'surface',
            }[library]
        path = files.path_for(base, source)
        if not path.is_file() or not (
            re.match(r'^(POSCAR|CONTCAR)', path.name, re.I) or path.suffix.lower() == '.vasp'
        ):
            raise ValueError('请从工作目录选择 POSCAR 或 CONTCAR 文件。')
        source = path.relative_to(root).as_posix() if library == 'project' else str(path)
        with path.open('rb') as handle:
            data = handle.read(files.EDITOR_MAX_BYTES + 1)
        if len(data) > files.EDITOR_MAX_BYTES:
            raise ValueError('结构文件上限为 16 MiB。')
    actual = hashlib.sha256(data).hexdigest()
    if digest and digest != actual:
        raise ValueError('结构文件已在外部修改，原版本未被替换。请核对后重新选择结构。')
    if edited is not None:
        if len(edited) > files.EDITOR_MAX_BYTES:
            raise ValueError('结构文件上限为 16 MiB。')
        data = edited
        actual = hashlib.sha256(data).hexdigest()
    doc = PoscarDocument(data, 'POSCAR')
    groups = {atom.group for atom in doc.records.values()}
    symbols = [g['symbol'] for g in doc.groups if g['id'] in groups]
    potcar = _potcar(previous or {})
    if event == 'import' and source and library == 'project':
        potcar = Path(source).with_name('POTCAR').as_posix()
    template = (
        sample if sample in ('ag111', 'pag111', 'ag_bulk', 'p4') else (previous or {}).get('template')
    )
    if event in (
        'branch',
        'restore',
        'result',
        'cell',
        'eos',
        'reference',
        'surface_point',
        'adsorption_point',
        'pattern_settings',
        'recovery',
    ) and previous.get('settings'):
        # Reproducing a selected version must not silently refresh its historical ENMAX.
        settings, guidance, changes = previous['settings'], previous.get('guidance'), []
    else:
        guidance = recommend(root, symbols, potcar)
        if (
            event == 'parameters'
            and request.settings.auto
            and request.settings.values.encut != guidance['suggested']
        ):
            raise ValueError('赝势建议已变化，请重新读取 POTCAR 并核对。')
        settings, changes = snapshot_settings(
            previous,
            request.settings if request else None,
            request.unlocked if request else [],
            guidance,
            template,
        )
    number = len(record['versions']) + 1
    folder = _inside(root, f'SurfaceKit/{record["id"]}/v{number:04d}-{uuid.uuid4().hex[:10]}')
    folder.mkdir(mode=0o700, parents=True, exist_ok=False)
    destination = folder / 'POSCAR'
    with destination.open('xb') as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    counts = {g['id']: 0 for g in doc.groups}
    for atom in doc.records.values():
        counts[atom.group] += 1
    composition = ''.join(
        g['symbol'] + (str(counts[g['id']]) if counts[g['id']] != 1 else '')
        for g in doc.groups
        if counts[g['id']]
    )
    record['thumbnail'] = _thumbnail(doc)
    record['versions'].append(
        dict(
            number=number,
            path=destination.relative_to(root).as_posix(),
            source=source,
            sample=sample,
            digest=actual,
            origin=origin,
            event=event,
            settings=settings,
            guidance=guidance,
            changes=changes,
            potcar=potcar,
            symbols=symbols,
            template=template,
            pattern_settings=(previous or {}).get('pattern_settings'),
            cluster_settings=(previous or {}).get('cluster_settings'),
            model_kind=(previous or {}).get('model_kind')
            or (
                'cluster'
                if sample == 'p4'
                else (
                    'adsorption'
                    if sample == 'pag111'
                    else 'surface'
                    if sample in ('ag111', 'slab')
                    else None
                )
            ),
            reference=(previous or {}).get('reference'),
            surface_point=(
                (previous or {}).get('surface_point') if (previous or {}).get('digest') == actual else None
            ),
            title=(request.title or '') if request else '',
            memo=(request.memo or '') if request else '',
            operations=operations or [],
            formula=composition,
            atoms=len(doc.records),
            created=time.time_ns() // 1000000,
        )
    )


def _change(root, records, req, edited, draft, operations):
    target = records.get(req.target)
    if req.target and not target:
        raise ValueError('找不到研究节点，请刷新。')
    if target and req.action != 'apply' and req.expected != target['revision']:
        raise ValueError('研究记录已在其他窗口更新，请刷新后重试。')
    if req.action not in ('create',) and not target:
        raise ValueError('请指定研究节点。')
    if target and req.action != 'edit' and target['status'] != 'active':
        raise ValueError('请先恢复该研究节点。')

    previous = None
    if req.action in ('branch', 'restore', 'parameters', 'annotate'):
        versions = target['versions']
        n = req.version or len(versions)
        if not 1 <= n <= len(versions):
            raise ValueError('请选择有效结构版本。')
        previous = versions[n - 1]
        if req.action == 'parameters' and (n != len(versions) or req.settings is None):
            raise ValueError('请在当前版本上设置参数。')

    now = time.time_ns() // 1000000
    if req.action in ('create', 'branch'):
        if not req.name:
            raise ValueError('请填写名称。')
        record = dict(
            id=uuid.uuid4().hex,
            name=req.name,
            parent=req.target,
            note=req.note or '',
            favorite=False,
            status='active',
            created=now,
            revision=0,
            versions=[],
        )
        if previous:
            _snapshot(
                root,
                record,
                source=previous['path'],
                digest=previous['digest'],
                origin=dict(id=target['id'], version=previous['number']),
                previous=previous,
                event='branch',
            )
        elif target:
            if target['parent']:
                raise ValueError('新任务需要选择顶层课题。')
            _snapshot(
                root,
                record,
                source=req.source,
                library=req.library,
                sample=req.sample,
                edited=edited,
                origin=draft['origin'] if draft else None,
                previous=draft,
                event='transfer' if draft else 'sample' if req.sample else 'import',
            )
        elif req.source or req.sample:
            raise ValueError('请在课题内创建任务。')
        records[record['id']] = record
    else:
        record = target
        if req.action == 'edit':
            for field in ('name', 'note', 'favorite', 'status'):
                if getattr(req, field) is not None:
                    record[field] = getattr(req, field)
        elif req.action == 'annotate':
            if req.title is not None:
                previous['title'] = req.title
            if req.memo is not None:
                previous['memo'] = req.memo
        elif previous:
            _snapshot(
                root,
                record,
                source=previous['path'],
                digest=previous['digest'],
                origin=dict(id=record['id'], version=previous['number']),
                previous=previous,
                event=req.action,
                request=req if req.action == 'parameters' else None,
            )
        elif req.action == 'apply':
            if not record['versions'] or not req.digest or edited is None:
                raise ValueError('请确认编辑后的结构文件。')
            if (
                record['versions'][-1]['path'] != req.source
                or record['versions'][-1]['digest'] != req.digest
            ):
                raise ValueError('研究记录已在其他窗口更新，请保留草稿并重新打开任务。')
            _snapshot(
                root,
                record,
                source=req.source,
                digest=req.digest,
                edited=edited,
                origin=dict(id=req.target, version=len(record['versions'])),
                previous=record['versions'][-1],
                event='structure',
                operations=operations,
            )
    record.update(revision=record['revision'] + 1, updated=now)
    return record['id']


def research(root, request, edited=None, draft=None, operations=None, *, new_project=None):
    root = Path(root).resolve()
    if not root.is_dir():
        raise ValueError('工作目录不存在。')
    req = ResearchRequest.model_validate(request)
    directory = _inside(root, '.surfacekit-web/research')
    index = _inside(directory, 'index.json')
    changed = None
    if req.action == 'inspect':
        record = _read(index).get(req.target)
        if not record or not record['versions'] or record['revision'] != req.expected:
            raise ValueError('研究记录已在其他窗口更新，请刷新。')
        v = record['versions'][-1]
        path = files.path_for(root, v['path'])
        if not path.is_file() or path.stat().st_size > files.EDITOR_MAX_BYTES:
            raise ValueError('请核对结构文件。')
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != v['digest']:
            raise ValueError('结构文件已在外部修改。')
        from .editor_backend.poscar import PoscarDocument

        doc = PoscarDocument(raw, 'POSCAR')
        groups = {atom.group for atom in doc.records.values()}
        elements = [g['symbol'] for g in doc.groups if g['id'] in groups]
        potcar = _potcar(v)
        return dict(guidance=recommend(root, elements, potcar), symbols=elements)
    if req.action == 'list':
        records = _read(index)
    else:
        directory.mkdir(mode=0o700, parents=True, exist_ok=True)
        with _exclusive(directory):
            records = _read(index)
            if new_project:
                if not draft or req.action != 'create' or req.target:
                    raise ValueError('请核对转入目标。')
                parent = _change(
                    root, records, ResearchRequest(action='create', name=new_project), None, None, None
                )
                req = req.model_copy(update=dict(target=parent, expected=1))
            changed = _change(root, records, req, edited, draft, operations)
            _commit(index, records)
    return dict(records=list(records.values()), changed=changed, root=str(root), study_schema=2)
