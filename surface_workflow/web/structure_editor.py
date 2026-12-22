"""Project-bound, gateway-local ASE editing; complete bytes cross the SSH bridge."""
from __future__ import annotations

import asyncio
import base64
from collections import OrderedDict
import hashlib
from io import StringIO
import json
from pathlib import PurePosixPath

import numpy as np
from ase.geometry import find_mic

from .editor_backend.model import EditorSession
from .editor_backend.poscar import PoscarDocument
from .editor_backend.preview import read_preview, snapshot_preview
from .bulk_sources import preview_location
from .remote import BridgeUnavailableError
from .mp_download_files import DownloadBatches, read_source, save_project_copy
from .sftp_browser import ListingUnavailable, editor_snapshot


class EditorConflict(ValueError):
    pass


def history_entry(entry):
    label = entry['label']
    if len(entry['after']) == 1:
        uid, atom = next(iter(entry['after'].items()))
        if atom and entry['before'].get(uid) is None:
            position = ', '.join(f'{x:.4f}' for x in atom['pos'])
            return f'{label} · XYZ ({position}) Å'
    return label


class StructureEditors:
    def __init__(self, store, executor, directory_sessions=None):
        self.store, self.executor = store, executor
        self.directory_sessions = directory_sessions
        self.sessions = OrderedDict()
        self.downloads = DownloadBatches()
        self.lock = asyncio.Lock()

    def view_key(self, project, path):
        return project['id'] + ':' + hashlib.sha256(path.encode()).hexdigest()

    def response(self, session, message=None):
        try:
            scene = session.scene()
        except ValueError as exc:
            session.bond_options = {**session.bond_options, 'show': False, 'repeat': 1, 'overrides': {}}
            scene = session.scene()
            message = '几何连键已关闭：' + str(exc)
        reason = session.readonly_reason or (
            '未支持的MD扩展数据，仅可查看和原样下载' if session.doc.tail_kind == 'unsupported' else '')
        return {'state': session.state(), 'scene': scene, 'message': message,
                'source': session.source, 'project_id': session.project_id,
                'editable': not reason, 'reason': reason,
                'has_lattice': session.has_lattice, 'original_available': session.doc.original is not None,
                'view': session.view}

    def opened(self, session, compact):
        if compact:
            return {'state': {'session': session.id, 'revision': session.revision}}
        return self.response(session)

    def existing(self, project, path, location, source=None, data=None):
        return next((session for session in self.sessions.values()
                     if session.project_id == project['id'] and session.source == path
                     and session.location == location and session.mp_source == source
                     and (data is None or hashlib.sha256(data).hexdigest() == session.source_sha256)), None)

    def new_session(self, project, path, doc, *, location, digest=None, source=None, reason=''):
        readonly = bool(reason or doc.tail_kind == 'unsupported')
        peers = [s for s in self.sessions.values() if s.readonly == readonly
                 and (s.location == 'desk') == (location == 'desk')]
        if location == 'desk' and len(peers) >= 8:
            raise ValueError('请先关闭一个独立结构工作台，再打开新结构。')
        if location != 'desk' and len(peers) >= 4:
            discard = next((s.id for s in peers if s.revision == s.saved_revision and not s.gateway_lock.locked()), None)
            if discard is None:
                raise ValueError('结构预览正在加载，请稍后重试。' if readonly else
                                 '已有4个未保存的编辑草稿，请先另存或关闭一个草稿')
            del self.sessions[discard]
        session = EditorSession(doc)
        session.project_id, session.source, session.source_sha256 = project['id'], path, digest
        session.location, session.readonly_reason, session.readonly = location, reason, readonly
        session.has_lattice = getattr(doc, 'has_lattice', True)
        if hasattr(doc, 'pbc'):
            session.pbc = doc.pbc
        session.mp_source, session.saved_revision = source, session.revision
        session.gateway_lock = asyncio.Lock()
        session.view_key = self.view_key(project, path if location == 'project' else location + ':' + path)
        saved = next((v for v in self.store.list('structure_editor_view')
                      if v['id'] == session.view_key), {})
        session.view = saved.get('view', {})
        # Keep explicit per-file preferences. The generic geometry API also serves
        # non-editor visualizations which retain their own framing defaults.
        session.bond_options['frameOrigin'] = 'input'
        session.bond_options.update(saved.get('options', {}))
        if not session.has_lattice:
            session.bond_options.update(repeat=[1, 1, 1], periodicMode='editing')
        if len(doc.records) > 3000:
            session.bond_options['show'] = False
        self.sessions[session.id] = session
        return session

    async def open_desk(self, project, raw, digest):
        if hashlib.sha256(raw).hexdigest() != digest:
            raise EditorConflict('结构与预览不一致，请重新预览。')
        doc = await asyncio.to_thread(PoscarDocument, raw, 'POSCAR')
        if doc.tail_kind == 'unsupported':
            raise ValueError('暂不支持编辑这种 MD 扩展数据，请使用标准 POSCAR。')
        async with self.lock:
            session = self.new_session(project, 'POSCAR', doc, location='desk', digest=digest)
            return self.opened(session, True)

    async def _snapshot(self, project, location, path):
        if self.directory_sessions is not None and project.get('server_id'):
            try:
                return await editor_snapshot(project, self.directory_sessions, location, path)
            except ListingUnavailable:
                pass
        origin = await preview_location(project, self.executor, location)
        raw = await self.executor.call(origin, 'editor_read', path=path)
        data = base64.b64decode(raw['data_base64'], validate=True)
        if hashlib.sha256(data).hexdigest() != raw['sha256']:
            raise EditorConflict('完整原始文件校验失败，请重新打开')
        return data

    async def open(self, project, path, mp=None, compact=False, location='project', mp_project=None, expected_digest=None):
        # Each file has one active draft; reopening never silently loses edits.
        if mp and location != 'project':
            raise ValueError('请选择一个结构来源。')
        source, data = self.downloads.source(mp_project or project, mp) if mp else (None, None)
        path = f"MP/{mp['task']}/{mp['group']}/{mp['name']}" if mp else str(PurePosixPath(path.replace('\\', '/')))
        async with self.lock:
            session = self.existing(project, path, location, source, data)
            if session and not session.readonly and not expected_digest:
                async with session.gateway_lock:
                    self.sessions.move_to_end(session.id)
                    return await asyncio.to_thread(self.opened, session, compact)
            if source and data is None:
                data = await read_source(project, self.executor, source)
            elif not source:
                data = await self._snapshot(project, location, path)
            digest = hashlib.sha256(data).hexdigest()
            if expected_digest and digest != expected_digest:
                raise EditorConflict('结构与保存时的校验值不同，请检查服务器上的 POSCAR。')
            filename = PurePosixPath(path).name
            other_format = PurePosixPath(path).suffix.lower() in ('.cif', '.xyz', '.extxyz')
            reason = ('显示服务器来源结构。' if location != 'project' else
                      '当前文件格式支持结构查看。' if other_format else '')
            if session and session.source_sha256 == digest:
                async with session.gateway_lock:
                    self.sessions.move_to_end(session.id)
                    return await asyncio.to_thread(self.opened, session, compact)
            try:
                loader = read_preview if other_format else PoscarDocument
                doc = await asyncio.to_thread(loader, data, filename)
            except (ValueError, IndexError, OverflowError, OSError) as exc:
                doc = None
                if not source and not other_format:
                    try:
                        origin = await preview_location(project, self.executor, location)
                        snapshot = await self.executor.call(origin, 'structure', path=path)
                        doc = await asyncio.to_thread(snapshot_preview, snapshot, filename, original=data)
                        reason = str(exc)
                    except (ValueError, OSError):
                        pass
                if doc is None:
                    return {'editable': False, 'reason': str(exc), 'source': path,
                            'original_base64': base64.b64encode(data).decode()}
            session = self.new_session(project, path, doc, location=location, digest=digest, source=source, reason=reason)
            return await asyncio.to_thread(self.opened, session, compact)

    async def open_snapshot(self, project, key, snapshot, label, compact=False):
        async with self.lock:
            session = self.existing(project, key, 'analysis')
            if session:
                async with session.gateway_lock:
                    self.sessions.move_to_end(session.id)
                    return await asyncio.to_thread(self.opened, session, compact)
            document = await asyncio.to_thread(snapshot_preview, snapshot, label)
            reason = ('分析时保存的晶胞快照。' if document.records else '本次分析未保存原子坐标，显示晶胞轮廓。')
            session = self.new_session(project, key, document, location='analysis', reason=reason)
            session.bond_options.setdefault('periodicMode', 'all')
            return await asyncio.to_thread(self.opened, session, compact)

    async def crystal(self, session, action, payload):
        from .editor_backend.crystal import analyze_cells, brillouin_zone

        basis = payload.get('basis', 'input')
        if basis not in ('input', 'primitive', 'conventional', 'surface'):
            raise ValueError('未知布里渊区晶胞选项')
        if not session.has_lattice or not session.doc.records:
            raise ValueError('晶胞分析需要有效晶格和原子坐标。')
        derived = basis in ('primitive', 'conventional')
        if action in ('cell-preview', 'cell-export') and not derived:
            raise ValueError('请选择原胞或常规胞')
        async with session.gateway_lock:
            if payload.get('revision') != session.revision:
                raise EditorConflict('结构修订已变化，请重新查看晶胞信息')
            cell = session.doc.cell.copy()
            if action == 'crystal' or derived:
                cached = getattr(session, 'crystal_analysis', None)
                if cached is None or cached[0] != session.revision:
                    atoms = session.doc.ase_atoms([True, True, True])
                    task = asyncio.create_task(asyncio.to_thread(analyze_cells, atoms))
                    cached = session.crystal_analysis = session.revision, task
            if action == 'cell-preview':
                options = payload.get('options', {})
                if not isinstance(options, dict):
                    raise ValueError('晶胞显示选项无效')
                preview_options = {**session.bond_options, **options, 'overrides': {}}
        # Analyze a snapshot without blocking selection or editing on this draft.
        if action == 'crystal' or derived:
            info, structures = await asyncio.shield(cached[1])
            if action == 'crystal':
                return info
            atoms = structures.get(basis)
            if atoms is None:
                raise ValueError('无法可靠识别' + ('原胞' if basis == 'primitive' else '惯用晶胞'))
            if action == 'cell-preview':
                from .editor_backend.display_geometry import display_scene

                scene = await asyncio.to_thread(display_scene, atoms.copy(),
                    [f'cell-{i}' for i in range(len(atoms))], preview_options, [True]*3, basis)
                return {'scene': scene}
            if action == 'cell-export':
                from ase.io.vasp import write_vasp

                buffer = StringIO()
                await asyncio.to_thread(write_vasp, buffer, atoms, direct=True)
                return {'base64': base64.b64encode(buffer.getvalue().encode('utf-8')).decode('ascii')}
            cell = atoms.cell
        zone = await asyncio.to_thread(brillouin_zone, cell, 2 if basis == 'surface' else 3)
        if derived:
            zone['folding_factor'] = info['conventional_multiplicity'] if basis == 'conventional' else 1
        return zone

    async def handle(self, project, action, payload):
        session = self.sessions.get(payload.get('session'))
        if not session or session.project_id != project['id']:
            raise ValueError('编辑草稿不存在或不属于当前项目，请重新打开')
        if action in ('crystal', 'brillouin', 'cell-preview', 'cell-export'):
            return await self.crystal(session, action, payload)
        async with session.gateway_lock:
            if payload.get('revision') != session.revision:
                raise EditorConflict('结构修订已变化，草稿保留，请刷新编辑状态后重试')
            if session.readonly_reason and action in ('operate', 'passivate-preview', 'export', 'export-preview', 'save'):
                raise ValueError('当前结构为只读预览。')
            if action == 'save' and session.location == 'desk':
                raise ValueError('独立结构请存入个人材料库或创建新任务。')
            if action == 'original':
                if session.doc.original is None:
                    raise ValueError('该分析快照没有可下载的原文件。')
                return {'base64': base64.b64encode(session.doc.original).decode(), 'filename': session.doc.filename}
            if action == 'close':
                del self.sessions[session.id]
                return {'closed': True}
            if action == 'state':
                return await asyncio.to_thread(self.response, session)
            if action == 'select':
                return {'ids': await asyncio.to_thread(session.select, payload.get('params', {}))}
            if action == 'operate':
                if session.doc.tail_kind == 'unsupported':
                    raise ValueError('未支持的MD扩展数据，只能查看和原样下载')
                message = await asyncio.to_thread(session.operate, payload.get('action'), payload.get('params', {}),
                                                  payload.get('ids', []), session.revision)
                return await asyncio.to_thread(self.response, session, message)
            if action == 'passivate-preview':
                if session.doc.tail_kind == 'unsupported':
                    raise ValueError('未支持的MD扩展数据，不能生成编辑候选')
                return {'preview': await asyncio.to_thread(session.passivation_preview, payload.get('params', {}),
                                                            payload.get('ids', []), session.revision)}
            if action == 'check':
                return {'check': await asyncio.to_thread(session.validate_distances, payload.get('minimum', .65))}
            if action == 'add-position':
                return await asyncio.to_thread(session.surface_add_position, payload.get('element', ''), payload.get('ids'))
            if action == 'angle':
                return {'angle': await asyncio.to_thread(session.measure_angle, payload.get('ids'))}
            if action == 'pair':
                ids = session.selected(payload.get('ids'))
                if len(ids) != 2:
                    raise ValueError('请选择两个原子')
                delta = np.array(session.doc.records[ids[1]].pos) - session.doc.records[ids[0]].pos
                mic, distance = find_mic(delta, session.doc.cell, session.pbc)
                shift = np.rint((mic-delta) @ np.linalg.inv(session.doc.cell)).astype(int).tolist()
                return {'distance': float(distance), 'shift': shift, 'ids': ids}
            if action == 'view':
                view = payload.get('view', {})
                if not isinstance(view, dict) or len(json.dumps(view)) > 16000:
                    raise ValueError('显示设置无效或过大')
                session.view = view
                if session.location != 'desk':
                    self.store.put('structure_editor_view', {'options': session.bond_options, 'view': view},
                                   id=session.view_key)
                return {'saved': True}
            if action == 'scene':
                options, pbc = session.bond_options, session.pbc
                try:
                    updates, periodic = payload.get('options'), payload.get('pbc')
                    if not session.has_lattice:
                        updates = {**(updates or options), 'repeat': [1, 1, 1], 'periodicMode': 'editing'}
                        periodic = [False] * 3
                    scene = await asyncio.to_thread(session.scene, updates, periodic)
                except Exception:
                    session.bond_options, session.pbc = options, pbc
                    raise
                session.view = {**session.view, **payload.get('view', {})}
                if len(json.dumps(session.view)) > 16000:
                    raise ValueError('显示设置过大')
                if session.location != 'desk':
                    self.store.put('structure_editor_view', {'options': session.bond_options, 'view': session.view},
                                   id=session.view_key)
                return {'scene': scene, 'revision': session.revision, 'pbc': session.pbc}
            if action in ('export', 'export-preview', 'save'):
                compact_groups = payload.get('drop_empty_groups') is True
                data, report = session.doc.export(drop_empty_groups=compact_groups)
                groups = session.doc.groups
                original_order = [g['label'] for g in groups if g.get('original')]
                if compact_groups:
                    occupied = {record.group for record in session.doc.records.values()}
                    groups = [group for group in groups if group['id'] in occupied]
                warnings = []
                if 0 in report['counts']: warnings.append('含零计数组，部分VASP工具不兼容；请核对POTCAR')
                if len(set(report['speciesOrder'])) != len(report['speciesOrder']): warnings.append('含重复元素分组，需按组核对POTCAR')
                if any(g['label'] != g['symbol'] for g in groups): warnings.append('含特殊元素标签，POTCAR选择需人工核对')
                report['compatibility'] = {'warnings': warnings, 'standard_groups': not warnings,
                    'potcar_order': report['speciesOrder'], 'potcar_reassembly_required': report['speciesOrder'] != original_order,
                    'poscar_copy': '现有VASP准备流程按原字节复制；POTCAR须与最终分组逐组匹配'}
                if action == 'export':
                    return {'base64': base64.b64encode(data).decode(), 'report': report}
                if action == 'export-preview':
                    text, diff = data.decode('utf-8-sig'), session.doc.diff(data)
                    return {'text': text[:350000], 'diff': diff[:350000], 'report': report,
                            'truncated': len(text) > 350000 or len(diff) > 350000}
                try:
                    if payload.get('research_id'):
                        result = await self.executor.call(project, 'research_save', target=payload['research_id'],
                            source=session.source, digest=session.source_sha256, data_base64=base64.b64encode(data).decode(),
                            operations=[history_entry(entry) for entry in session.undo_stack])
                    elif session.mp_source:
                        result = await save_project_copy(project, self.executor, session.mp_source, session.source_sha256,
                                                         payload['target'], data)
                    else:
                        result = await self.executor.call(project, 'editor_save', source=session.source,
                            source_sha256=session.source_sha256, target=payload['target'], data_base64=base64.b64encode(data).decode())
                    session.saved_revision = session.revision
                except BridgeUnavailableError:
                    raise
                except ValueError as exc:
                    raise EditorConflict(str(exc)) from exc
                mapping = {r['uid']: 'a'+str(r['outputAtom']).zfill(7) for r in report['lineMap']}
                options = dict(session.bond_options)
                options['overrides'] = {key: {**r, 'ids': [mapping[uid] for uid in r['ids']]}
                    for key,r in options.get('overrides',{}).items() if all(uid in mapping for uid in r['ids'])}
                self.store.put('structure_editor_view', {'options': options, 'view': session.view},
                               id=self.view_key(project, result['path']))
                return {**result, 'report': report, 'line_map': report['lineMap'], 'selected_ids': payload.get('ids', [])}
            raise ValueError('未知结构编辑操作')
