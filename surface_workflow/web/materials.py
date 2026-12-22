"""Read inputs on the project host. Personal entries and tasks own distinct POSCAR copies."""

from __future__ import annotations

import base64
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import re
import time
from typing import Literal
import uuid

from pydantic import BaseModel, ConfigDict, Field

from ..project import Project
from ..workflows import mp
from . import files, research_bulk, desk_models
from .research import ResearchRequest, _change, _commit, _exclusive, _inside, _read, _sample
from .research_parameters import demo_settings, recommend, snapshot_settings

ID = '^[a-f0-9]{32}$'
MP_ID = r'^mp-[0-9]{1,14}$'
MAX = files.EDITOR_MAX_BYTES
SAMPLES = {
    'ag_bulk': ('Ag 体相 · FCC', None),
    'ag111': ('Ag(111) 清洁表面', 'surface'),
    'pag111': ('P / Ag(111) 吸附', 'adsorption'),
    'p4': ('P₄ 自由团簇', 'cluster'),
}


class Source(BaseModel):
    model_config = ConfigDict(extra='forbid')
    kind: Literal['sample', 'personal', 'version', 'file', 'upload', 'mp']
    id: str | None = Field(default=None, pattern=ID)
    version: int | None = Field(default=None, ge=1)
    sample: Literal['ag_bulk', 'ag111', 'pag111', 'p4'] | None = None
    library: Literal['project', 'mp', 'inputs', 'imported', 'archive', 'slabs'] = 'project'
    path: str = Field(default='', max_length=2048)
    data: str = Field(default='', max_length=4 * ((MAX + 2) // 3))
    plan: desk_models.DeskPlan | None = None
    mp_id: str | None = Field(default=None, pattern=MP_ID)


class MaterialRequest(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False, str_strip_whitespace=True)
    action: Literal['catalog', 'search', 'preview', 'save', 'create', 'favorite', 'editor_copy']
    site_query: desk_models.SiteQuery | None = None
    edited: str | None = Field(default=None, max_length=4 * ((MAX + 2) // 3))
    base_digest: str | None = Field(default=None, pattern='^[a-f0-9]{64}$')
    source: Source | None = None
    digest: str | None = Field(default=None, pattern='^[a-f0-9]{64}$')
    target: str | None = Field(default=None, pattern=ID)
    expected: int | None = Field(default=None, ge=1)
    name: str = Field(default='', max_length=100)
    note: str = Field(default='', max_length=1000)
    project_name: str = Field(default='', max_length=100)
    favorite: bool | None = Field(default=None, strict=True)
    query: str = Field(default='', max_length=80)
    mode: Literal['system', 'formula', 'id'] = 'system'
    energy: float = Field(default=0.2, ge=0, le=0.5)
    sites: int = Field(default=200, ge=1, le=200)


def _mp_docs(root, **filters):
    files.path_for(root, 'workflow.toml')
    key, _ = mp.get_mp_api_key(Project(root))
    if not key:
        raise ValueError('此工作目录还未配置 Materials Project 密钥。请先在「MP 密钥」中设置。')
    try:
        from mp_api.client import MPRester

        with MPRester(key) as client:
            return client.materials.summary.search(**filters)
    except ImportError:
        raise ValueError('运行环境缺少可用的 mp-api，请检查当前工作区的安装。') from None
    except Exception:
        # Client diagnostics can contain authenticated URLs. Never relay them to the browser.
        raise ValueError('Materials Project 查询失败，请检查当前工作区的网络、密钥和检索条件。') from None


def _search(root, req):
    from pymatgen.core import Composition, Element

    if req.mode == 'id':
        if not re.fullmatch(MP_ID, req.query):
            raise ValueError('请输入材料编号，例如 mp-124。')
        filters = dict(material_ids=[req.query])
    else:
        filters = dict(energy_above_hull=(0.0, req.energy), num_sites=(1, req.sites))
        if req.mode == 'formula':
            try:
                if not re.fullmatch('[A-Za-z0-9().]+', req.query) or not Composition(
                    req.query, strict=True
                ):
                    raise ValueError
            except Exception:
                raise ValueError('请输入有效化学式。') from None
            filters.update(formula=req.query)
        else:
            try:
                elements = mp.parse_elements(re.sub('[-–—，]', ' ', req.query))
                if not all(Element.is_valid_symbol(e) for e in elements):
                    raise ValueError
            except ValueError:
                raise ValueError('请用空格或短横线分隔元素，例如 Ag 或 Ag-P。') from None
            filters.update(chemsys='-'.join(sorted(elements)))
    docs = _mp_docs(
        root,
        **filters,
        fields=['material_id', 'formula_pretty', 'energy_above_hull', 'nsites'],
        num_chunks=1,
        chunk_size=50,
    )
    results = []
    for doc in docs[:50]:
        mid = str(doc.material_id)
        if not re.fullmatch(MP_ID, mid):
            continue
        hull = doc.energy_above_hull
        results.append(
            dict(
                id=mid,
                formula=doc.formula_pretty,
                atoms=doc.nsites,
                hull=hull if hull is not None and math.isfinite(hull) else None,
            )
        )
    return dict(results=results, limited=len(docs) >= 50)


def _encode(cell):
    from pymatgen.core import Element

    if not cell.is_ordered:
        raise ValueError('结构含部分占位或混合占位，请先确定有序构型。')
    if not len(cell) or not all(Element.is_valid_symbol(site.specie.symbol) for site in cell):
        raise ValueError('请核对结构中的元素。')
    # Group sites before generating the species blocks of a new POSCAR.
    cell = cell.copy()
    cell.remove_oxidation_states()
    return research_bulk.encode_cell(cell.get_sorted_structure(key=lambda s: s.specie.symbol))


def _convert(raw, filename):
    if not 0 < len(raw) <= MAX:
        raise ValueError('请选择非空且不超过 16 MiB 的结构。')
    if filename.lower().endswith('.cif'):
        from pymatgen.io.cif import CifParser

        try:
            text = raw.decode('utf-8-sig')
            if len(re.findall(r'(?im)^\s*data_', text)) != 1:
                raise ValueError
            cells = CifParser.from_str(text).parse_structures(primitive=False, on_error='raise')
            if len(cells) != 1:
                raise ValueError
        except Exception:
            raise ValueError('CIF 解析失败，请提供仅含一份有序结构的 UTF-8 文件。') from None
        return _encode(cells[0])
    if not re.match(r'^(POSCAR|CONTCAR)', filename, re.I) and not filename.lower().endswith('.vasp'):
        raise ValueError('只支持 POSCAR、CONTCAR、.vasp 和 .cif。')
    return raw


def _read_saved(root, path, digest):
    file = _inside(root, path)
    if not file.is_file() or not 0 < file.stat().st_size <= MAX:
        raise ValueError('已保存的结构文件缺失或超出上限。')
    raw = file.read_bytes()
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError('原结构已在外部修改，请重新核对。')
    return raw


def _read_file(root, src):
    base = root
    if src.library != 'project':
        from .mp_sources import paths_on_host

        _, download, inputs, generated, archive = paths_on_host(root)
        base = {
            'mp': download,
            'inputs': inputs / 'bulk',
            'imported': inputs / 'bulk' / 'from_mp',
            'archive': archive,
            'slabs': generated / 'surface',
        }[src.library]
    p = files.path_for(base, src.path)
    if not p.is_file() or not 0 < p.stat().st_size <= MAX:
        raise ValueError('请选择有效结构文件，文件上限为 16 MiB。')
    return p, p.read_bytes()


def _source(root, src, records, store, entries):
    previous = {}
    if src.kind == 'personal':
        row = entries.get(src.id)
        if not row:
            raise ValueError('个人材料已不可用，请刷新。')
        raw = _read_saved(store, src.id + '/POSCAR', row['digest'])
        return raw, dict(row['snapshot']), {**row['trace'], 'entry': src.id, 'entry_name': row['name']}
    if src.kind == 'version':
        task = records.get(src.id)
        if not task or task['status'] == 'trash' or not src.version or src.version > len(task['versions']):
            raise ValueError('找不到所选研究版本。')
        v = task['versions'][src.version - 1]
        if not re.fullmatch(rf'SurfaceKit/{src.id}/v{src.version:04d}-[0-9a-f]{{10}}/POSCAR', v['path']):
            raise ValueError('版本结构路径与记录不匹配。')
        raw = _read_saved(root, v['path'], v['digest'])
        previous = {
            k: v.get(k)
            for k in (
                'settings',
                'guidance',
                'potcar',
                'template',
                'model_kind',
                'cluster_settings',
                'pattern_settings',
                'reference',
                'surface_point',
            )
        }
        previous.update(digest=v['digest'], origin=dict(id=src.id, version=src.version))
        trace = dict(
            label=task['name'] + f' · V{src.version}',
            task=src.id,
            version=src.version,
            path=v['path'],
            sample=v.get('template'),
            run=(v.get('calculation') or {}).get('run'),
        )
        if (v.get('material') or {}).get('desk_model'):
            trace['desk_model'] = v['material']['desk_model']
    elif src.kind == 'sample' and src.sample:
        label, model = SAMPLES[src.sample]
        raw = _sample(src.sample)
        previous.update(
            template=src.sample, model_kind=model, settings=demo_settings(src.sample).model_dump()
        )
        trace = dict(label='示例 · ' + label, sample=src.sample)
    elif src.kind == 'mp' and src.mp_id:
        docs = _mp_docs(
            root,
            material_ids=[src.mp_id],
            fields=['material_id', 'structure', 'formula_pretty'],
            num_chunks=1,
            chunk_size=1,
        )
        if not docs or str(docs[0].material_id) != src.mp_id:
            raise ValueError('未找到对应的 Materials Project 结构。')
        raw = _encode(docs[0].structure)
        trace = dict(label='Materials Project · ' + src.mp_id, mp_id=src.mp_id)
    elif src.kind in ('file', 'upload'):
        if src.kind == 'file':
            file, data = _read_file(root, src)
            filename = file.name
            trace = dict(label=filename, path=str(file), library=src.library)
            if src.library == 'project' and file.suffix.lower() != '.cif':
                previous['potcar'] = file.with_name('POTCAR').relative_to(root).as_posix()
        else:
            filename = Path(src.path).name
            data = base64.b64decode(src.data, validate=True)
            trace = dict(label='本机文件 · ' + filename)
        raw = _convert(data, filename)
        trace.update(
            input_digest=hashlib.sha256(data).hexdigest(), converted=filename.lower().endswith('.cif')
        )
    else:
        raise ValueError('请选择材料来源。')
    return raw, previous, trace


def _read_structure(raw):
    try:
        doc, cell = research_bulk.read_cell(raw)
    except Exception:
        raise ValueError('无法读取结构，请核对元素、原子数、晶格和坐标。') from None
    if (
        not len(cell)
        or not math.isfinite(cell.volume)
        or cell.volume < 1e-9
        or not all(math.isfinite(x) for site in cell for x in site.coords)
    ):
        raise ValueError('晶胞或坐标无效。')
    return doc, cell


def _describe(doc, cell):
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    group = None
    if len(cell) <= 1000:
        try:
            symmetry = SpacegroupAnalyzer(cell, symprec=0.01)
            group = f'{symmetry.get_space_group_symbol()} · {symmetry.get_space_group_number()}'
        except (ValueError, RuntimeError, TypeError):
            pass
    counts = Counter(doc.symbol(a) for a in doc.ordered())
    formula = ''.join(s + (str(n) if n > 1 else '') for s, n in counts.items())
    sites = [[doc.symbol(a), *map(float, a.pos), not all(a.flags or (True,) * 3)] for a in doc.ordered()]
    return dict(
        formula=formula,
        atoms=len(cell),
        counts=dict(counts),
        fixed=sum(s[-1] for s in sites),
        lattice=list(cell.lattice.abc),
        angles=list(cell.lattice.angles),
        volume=float(cell.volume),
        group=group,
        scene=dict(cell=cell.lattice.matrix.tolist(), sites=sites[:2000]),
    )


def _summary(entries):
    return sorted(
        [
            {
                k: r[k]
                for k in (
                    'name',
                    'note',
                    'formula',
                    'atoms',
                    'created',
                    'favorite',
                    'id',
                    'trace',
                    'digest',
                )
            }
            for r in entries.values()
        ],
        key=lambda r: (not r['favorite'], -r['created']),
    )


def materials(root, request):
    req = MaterialRequest.model_validate(request)
    root = Path(root).resolve()
    if not root.is_dir():
        raise ValueError('工作目录不存在。')
    if req.action == 'search':
        return _search(root, req)
    directory = _inside(root, '.surfacekit-web/research')
    index = _inside(directory, 'index.json')
    # A project may be shared between different Unix accounts.
    store = _inside(directory, 'materials/' + str(os.getuid() if hasattr(os, 'getuid') else 'local'))
    catalog = _inside(store, 'index.json')
    records = _read(index)
    entries = _read(catalog)
    if req.action == 'catalog':
        projects = [
            dict(id=r['id'], name=r['name'], revision=r['revision'])
            for r in records.values()
            if not r['parent'] and r['status'] == 'active'
        ]
        versions = [
            dict(
                id=t['id'],
                name=t['name'],
                version=v['number'],
                formula=v['formula'],
                title=v.get('title'),
                created=v['created'],
            )
            for t in records.values()
            if t['status'] != 'trash'
            for v in t['versions']
        ]
        return dict(
            projects=projects,
            versions=sorted(versions, key=lambda r: -r['created']),
            entries=_summary(entries),
        )
    src = req.source
    if not src:
        raise ValueError('请选择材料。')
    if req.action == 'favorite':
        if src.kind != 'personal' or req.favorite is None:
            raise ValueError('请选择个人材料和收藏状态。')
        if not store.is_dir():
            raise ValueError('个人材料不存在。')
        with _exclusive(store):
            entries = _read(catalog)
            if src.id not in entries:
                raise ValueError('个人材料不存在。')
            entries[src.id]['favorite'] = req.favorite
            _commit(catalog, entries)
        return dict(entries=_summary(entries))
    raw, previous, trace = _source(root, src, records, store, entries)
    if not 0 < len(raw) <= MAX:
        raise ValueError('生成的结构超出上限。')
    if src.plan:
        raw, previous, trace = desk_models.derive(raw, src.plan, previous, trace)
    digest = hashlib.sha256(raw).hexdigest()
    if req.site_query:
        if req.action != 'preview' or req.edited is not None or req.base_digest != digest:
            raise ValueError('请重新预览清洁表面后再识别位点。')
        if previous.get('model_kind') in ('adsorption', 'cluster'):
            raise ValueError('请选用清洁表面。')
        info, _ = desk_models.candidates(raw, req.site_query)
        return dict(rows=info['rows'], element=info['element'])
    if req.action == 'editor_copy':
        if digest != req.base_digest:
            raise ValueError('结构已变化，请重新预览后再编辑。')
        return dict(data=base64.b64encode(raw).decode())
    if req.edited is not None:
        if req.base_digest != digest or (src.kind == 'upload' and not src.plan):
            raise ValueError('编辑来源已改变，请导出当前 POSCAR 后重新核对原结构。')
        raw = base64.b64decode(req.edited, validate=True)
        if not 0 < len(raw) <= MAX:
            raise ValueError('请选择有效的编辑结构，文件上限为 16 MiB。')
        # A geometry change invalidates computed energies and reference assignments.
        previous = {k: previous[k] for k in ('settings', 'potcar', 'template', 'model_kind', 'origin')
                    if previous.get(k) is not None}
        trace = {**trace, 'edited_from': digest}
        trace.pop('run', None)
        digest = hashlib.sha256(raw).hexdigest()
    doc, cell = _read_structure(raw)
    # Preserve separate POSCAR groups even when two groups use the same element.
    used = {a.group for a in doc.records.values()}
    symbols = [g['symbol'] for g in doc.groups if g['id'] in used]
    guide = recommend(root, symbols, previous.get('potcar'))
    settings, _ = snapshot_settings(previous, None, [], guide)
    inputs = [src.kind, trace, digest, previous, settings, guide]
    binding = hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()
    if req.action == 'preview':
        info = _describe(doc, cell)
        return dict(
            **info,
            geometry=desk_models.describe_geometry(cell, previous.get('model_kind'), trace, digest),
            digest=binding,
            structure=digest,
            trace=trace,
            settings=settings,
            saved=previous.get('settings'),
            suggested=guide['suggested'],
            message=guide['message'],
        )
    if req.digest != binding:
        raise ValueError('结构、来源、参数或赝势已变化，请关闭弹窗并刷新预览。')
    if not req.name:
        raise ValueError('请填写名称。')
    if req.action == 'save':
        if src.kind == 'personal' and req.edited is None and not src.plan:
            raise ValueError('该材料已在个人库中。')
        info = _describe(doc, cell)
        if not previous.get('settings'):
            previous['settings'] = settings
        store.mkdir(mode=0o700, parents=True, exist_ok=True)
        with _exclusive(store):
            entries = _read(catalog)
            for row in entries.values():
                if row['name'] == req.name:
                    raise ValueError('个人库已有同名材料，请更换名称。')
            ident = uuid.uuid4().hex
            target = _inside(store, ident)
            target.mkdir(mode=0o700)
            (target / 'POSCAR').write_bytes(raw)
            entries[ident] = dict(
                id=ident,
                name=req.name,
                note=req.note,
                created=time.time_ns() // 1000000,
                favorite=True,
                digest=digest,
                trace=trace,
                snapshot=previous,
                formula=info['formula'],
                atoms=info['atoms'],
            )
            _commit(catalog, entries)
        return dict(changed=ident, entries=_summary(entries))
    if bool(req.target) == bool(req.project_name):
        raise ValueError('请选择已有课题或填写新课题名称。')
    directory.mkdir(mode=0o700, parents=True, exist_ok=True)
    with _exclusive(directory):
        records = _read(index)
        target, expected = req.target, req.expected
        if req.project_name:
            target = _change(
                root, records, ResearchRequest(action='create', name=req.project_name), None, None, None
            )
            expected = 1
        previous.setdefault('origin', None)
        rid = _change(
            root,
            records,
            ResearchRequest(
                action='create', name=req.name, target=target, expected=expected, note=req.note
            ),
            raw,
            previous,
            None,
        )
        version = records[rid]['versions'][0]
        version.update(event='material', material=trace)
        _commit(index, records)
    return dict(changed=rid, project=target)
