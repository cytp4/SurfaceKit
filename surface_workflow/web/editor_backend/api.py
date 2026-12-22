import base64
import collections
import secrets
import threading
import ase
from .model import EditorSession, sample_document, vector
from .poscar import PoscarDocument, Record

class EditorAPI:
    def __init__(self):
        self.token = secrets.token_urlsafe(24)
        self.sessions = collections.OrderedDict()
        self.lock = threading.RLock()

    def register(self, session):
        with self.lock:
            self.sessions[session.id] = session
            while len(self.sessions) > 4:
                self.sessions.popitem(last=False)
        return session

    def response(self, session, message=None):
        try:
            scene = session.scene()
        except ValueError as exc:
            session.bond_options = {**session.bond_options, 'show': False}
            scene = session.scene()
            message = (message or '结构已载入。') + ' 连键暂时关闭：' + str(exc)
        return {'state': session.state(), 'scene': scene, 'message': message}

    def handle(self, path, payload):
        if path == '/api/sample':
            session = self.register(EditorSession(sample_document(payload.get('kind', 'cu111'), payload.get('size', 4))))
            return self.response(session, '已载入 ASE 生成的表面示例；底层原子带固定标记。')
        if path == '/api/import':
            raw = base64.b64decode(payload.get('base64', ''), validate=True)
            if len(raw) > 20 * 1024 * 1024:
                raise ValueError('POSCAR 文件上限为 20 MB。')
            session = self.register(EditorSession(PoscarDocument(raw, str(payload.get('filename', 'POSCAR'))[:160])))
            return self.response(session, '已保留原文件文本；未进行居中、包裹坐标或晶胞标准化。')
        with self.lock:
            session = self.sessions.get(payload.get('session'))
            if not session:
                raise ValueError('本机编辑会话不存在或已过期，请重新导入文件。')
            self.sessions.move_to_end(session.id)
        with session.lock:
            if path == '/api/scene':
                previous_options, previous_pbc = session.bond_options, session.pbc
                try:
                    scene = session.scene(payload.get('options'), payload.get('pbc'))
                except Exception:
                    session.bond_options, session.pbc = previous_options, previous_pbc
                    raise
                return {'scene': scene, 'revision': session.revision, 'pbc': session.pbc}
            if path == '/api/select':
                return {'ids': session.select(payload.get('params', {}))}
            if path == '/api/operate':
                message = session.operate(payload.get('action'), payload.get('params', {}), payload.get('ids', []), payload.get('revision'))
                return self.response(session, message)
            if path == '/api/passivate-preview':
                return {'preview': session.passivation_preview(payload.get('params', {}), payload.get('ids', []), payload.get('revision'))}
            if path == '/api/check':
                return {'check': session.validate_distances(payload.get('minimum', .65))}
            if path in ('/api/export-preview', '/api/export'):
                session.check_revision(payload.get('revision'))
                data, report = session.doc.export()
                if path == '/api/export':
                    return {'base64': base64.b64encode(data).decode(), 'filename': 'POSCAR', 'report': report}
                text, diff = data.decode('utf-8-sig'), session.doc.diff(data)
                return {'text': text[:350000], 'diff': diff[:350000], 'truncated': len(text) > 350000 or len(diff) > 350000, 'report': report}
            if path == '/api/project':
                return {'project': {'format': 'atom-atelier-editor-v1', 'original': base64.b64encode(session.doc.original).decode(), 'filename': session.doc.filename, 'groups': session.doc.groups, 'records': [r.snapshot() for r in session.doc.ordered()], 'pbc': session.pbc}}
            raise ValueError('未知本机编辑接口。')

    def restore_project(self, project):
        if project.get('format') != 'atom-atelier-editor-v1':
            raise ValueError('不是本编辑器的工程文件。')
        doc = PoscarDocument(base64.b64decode(project['original'], validate=True), str(project.get('filename', 'POSCAR')))
        groups = project.get('groups', [])
        if not isinstance(groups, list) or any(g.get('symbol') not in ase.data.atomic_numbers for g in groups):
            raise ValueError('工程文件的元素分组无效。')
        original_groups = {g['id']: g for g in doc.groups}
        if any(gid not in {g['id'] for g in groups} or next(g for g in groups if g['id'] == gid) != group for gid, group in original_groups.items()):
            raise ValueError('工程文件改变了原始元素分组定义。')
        records = [Record(**r) for r in project.get('records', [])]
        if not 1 <= len(records) <= 100000 or len({r.uid for r in records}) != len(records):
            raise ValueError('工程文件的原子数量或 ID 无效。')
        for r in records:
            r.pos = vector(r.pos).tolist()
            if r.group not in {g['id'] for g in groups}:
                raise ValueError('工程文件包含无效元素组。')
            if doc.selective and (not isinstance(r.flags, list) or len(r.flags) != 3 or any(type(f) is not bool for f in r.flags)):
                raise ValueError('工程固定标记无效。')
        doc.groups, doc.records = groups, {r.uid: r for r in records}
        doc.next_order = max(r.order for r in records) + 1
        doc.export()
        session = EditorSession(doc)
        session.pbc = project.get('pbc', [True, True, False])
        if len(session.pbc) != 3 or any(type(f) is not bool for f in session.pbc):
            raise ValueError('工程周期边界无效。')
        self.register(session)
        return self.response(session, '已恢复工程结构及原始 POSCAR 文本。')
