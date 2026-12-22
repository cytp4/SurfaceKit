"""Validate the roles of already inspected Studio static calculations. No file writes."""

from __future__ import annotations

from typing import Literal
from pydantic import BaseModel, ConfigDict, Field

from ..workflows.adsorption_phase import phase_lines
from . import research_models as models, research_runs as runs


class PhaseInput(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False, str_strip_whitespace=True)
    element: str = Field(pattern=r'^[A-Z][a-z]?$')
    lower: float = Field(ge=-100, le=0)
    upper: float = Field(ge=-100, le=0)
    faces: Literal[1, 2] = 1
    manual_mu: float | None = Field(default=None, ge=-1e5, le=1e5)
    source: str = Field(default='', max_length=180)


def catalog(rows):
    entries = []
    for r in rows:
        if r['profile'] == runs.PROFILES['bulk_static'] and r['scan'] == 'single':
            entries.append(dict(r, role='bulk'))
        elif r['profile'] == runs.PROFILES['adsorption_static'] and r['scan'] == 'single':
            entries.append(dict(r, role='candidate'))
        elif r['profile'] == runs.PROFILES['surface_static'] and (
            r['scan'] == 'single' or r['kind'] in ('sites', 'patterns')
        ):
            entries.append(dict(r, role='surface' if r['scan'] == 'single' else 'candidate'))
    return entries


def phase_inputs(row, record, cell, doc):
    """Extract only comparison data, keeping POTCAR itself on its host."""
    bulk = record['profile'] == 'bulk_static'
    if record.get('analysis_only') or not (
        (bulk or record['profile'] in ('surface_static', 'adsorption_static'))
        and (
            record['scan'] == 'single'
            or (not bulk and (record.get('spec') or {}).get('kind') in ('sites', 'patterns'))
        )
    ):
        raise ValueError('仅接受独立静态能量或吸附位点、构型的静态单点。')
    if not bulk:
        models.check_slab(cell)
    pots = {}
    for p in record['guide']['rows']:
        symbol = p['element']
        if not p['verified'] or pots.setdefault(symbol, p['sha256']) != p['sha256']:
            raise ValueError('无法核对每个元素的赝势。')
    if set(pots) != set(row['criteria']['元素组成']):
        raise ValueError('赝势与元素不匹配。')
    row['phase_input'] = dict(
        role='bulk'
        if bulk
        else 'surface'
        if record['profile'] == 'surface_static' and record['scan'] == 'single'
        else 'candidate',
        pots=pots,
        area=models.area(cell),
        symbols=[doc.symbol(a) for a in doc.ordered()],
    )


def _check_settings(base, other, bulk=False):
    a, b = base['criteria'], other['criteria']
    if a['计算环境'] != b['计算环境']:
        raise ValueError('计算环境不同。')
    if not bulk:
        for key in ('晶胞', 'KPOINTS'):
            if a[key] != b[key]:
                raise ValueError(f'{key} 与清洁表面不一致。')
    keys = set(a['INCAR']) | set(b['INCAR'])
    if bulk:
        # Bulk and slab profiles use different integration and output settings.
        keys -= {
            'ISIF',
            'LDIPOL',
            'IDIPOL',
            'DIPOL',
            'LCHARG',
            'LWAVE',
            'NCORE',
            'NPAR',
            'KPAR',
            'LORBIT',
            'EDIFFG',
            'ALGO',
        }
        numeric = {'ISMEAR', 'SIGMA', 'LREAL', 'PREC', 'EDIFF'}
        different = sorted(k for k in numeric if a['INCAR'].get(k) != b['INCAR'].get(k))
        if different:
            warning = '体相参考的' + '、'.join(different) + '与表面不同，请核对能量收敛和可比性。'
            other['warning'] = ' · '.join(filter(None, [other.get('warning'), warning]))
        keys -= numeric
    diff = sorted(k for k in keys if a['INCAR'].get(k) != b['INCAR'].get(k))
    if diff:
        raise ValueError('INCAR 与清洁表面不同，需核对 ' + '、'.join(diff))


def _substrate(row, element):
    return [
        (s, flags)
        for s, flags in zip(row['phase_input']['symbols'], row['criteria']['固定自由度'])
        if s != element
    ]


def calculate(rows, spec):
    from ase.data import atomic_numbers

    if not spec or spec.element not in atomic_numbers or not atomic_numbers[spec.element]:
        raise ValueError('请指定有效的吸附元素。')
    el = spec.element
    auto = spec.manual_mu is None
    if len(rows) < (3 if auto else 2):
        raise ValueError('请指定清洁表面、元素参考能和至少一个吸附构型。')
    for r in rows:
        if r.get('reason') or r.get('energy') is None:
            raise ValueError(f'{r["task"]} {r.get("label") or ""} · {r.get("reason") or "缺少能量"}')
        incar = r['criteria']['INCAR']
        if 'NELECT' in incar or 'ENCUT' not in incar or incar.get('NSW') != '0':
            raise ValueError(f'{r["task"]} · 请使用含 ENCUT 且未指定 NELECT 的中性静态计算。')
    clean = rows[0]
    base = clean['phase_input']
    if base['role'] != 'surface' or el in clean['criteria']['元素组成']:
        raise ValueError(f'请指定不含 {el} 的独立清洁表面静态能量。')
    reference = None
    if auto:
        reference = rows[1]
        if reference['phase_input']['role'] != 'bulk' or set(reference['criteria']['元素组成']) != {el}:
            raise ValueError(f'请选择纯 {el} 的体相静态能量。')
        _check_settings(clean, reference, bulk=True)
        mu0 = reference['energy'] / reference['atoms']
        source = reference['task'] + ' · V' + str(reference['version'])
        potential = reference['phase_input']['pots'][el]
    else:
        if not spec.source:
            raise ValueError('请注明手动参考能的来源。')
        mu0, source, potential = spec.manual_mu, spec.source, None
    selected = [clean, *rows[2 if auto else 1 :]]
    counts = [0]
    for r in selected[1:]:
        info = r['phase_input']
        comp = r['criteria']['元素组成']
        try:
            if (
                info['role'] == 'bulk'
                or not comp.get(el)
                or {k: v for k, v in comp.items() if k != el} != clean['criteria']['元素组成']
            ):
                raise ValueError(f'相对清洁表面只能增加 {el} 原子。')
            _check_settings(clean, r)
            if _substrate(clean, el) != _substrate(r, el):
                raise ValueError('基底元素顺序或固定自由度不同。')
            potential = potential or info['pots'][el]
            if info['pots'] != {**base['pots'], el: potential}:
                raise ValueError(
                    '各元素赝势摘要不一致，请核对赝势库和分组，合并文件无法逐元素匹配时请用分元素赝势库。'
                )
        except ValueError as exc:
            raise ValueError(f'{r["task"]} {r.get("label") or ""} · {exc}') from None
        counts.append(comp[el])
    result = phase_lines(
        [r['energy'] for r in selected], counts, base['area'], spec.faces, mu0, spec.lower, spec.upper
    )
    for r in rows:
        r['potentials'] = r.pop('phase_input')['pots']
        r.pop('criteria')
    return dict(kind='phase', element=el, source=source, reference=reference, rows=selected, **result)


class PhaseContext(BaseModel):
    model_config = ConfigDict(extra='forbid')
    task: str = Field(pattern=r'^[0-9a-f]{32}$')
    version: int = Field(ge=1)
    run: str | None = Field(default=None, pattern=r'^[0-9a-f]{32}$')


def _version(records, task, number):
    node = records.get(task)
    if (
        not node
        or node['status'] == 'trash'
        or not isinstance(number, int)
        or not 1 <= number <= len(node['versions'])
    ):
        return None
    return node['versions'][number - 1]


def _clean_run(records, task, number):
    """Follow the saved adsorption lineage only. Never infer a reference by formula."""
    seen = set()
    while (task, number) not in seen:
        seen.add((task, number))
        v = _version(records, task, number)
        if not v:
            break
        if v.get('model_kind') != 'adsorption':
            point = v.get('surface_point') or {}
            if point.get('structure') == v['digest']:
                return point.get('path')
            break
        origin = v.get('origin') or {}
        if origin.get('offline') or not origin.get('id'):
            break
        task, number = origin['id'], origin['version']
    return None


def preset(rows, records, context):
    """Suggest keys only. Actual analysis always re-opens and validates every input."""
    from ase.formula import Formula

    task, number = context.task, context.version
    current = _version(records, task, number)
    if not current:
        raise ValueError('来源版本不存在，请从任务重新打开。')

    def available(row):
        return row['state'] in ('output', 'ended')

    usable = [r for r in rows if available(r)]
    origin = _clean_run(records, task, number)
    focused = [
        r
        for r in rows
        if r['key']['task'] == task and r['version'] == number and r['key']['run'] == context.run
    ]
    if context.run:
        if not focused:
            return dict(message='指定的静态记录不可用，请重新选择。')
        if focused[0]['role'] == 'surface':
            origin = focused[0]['path']
    clean = next((r for r in usable if r['role'] == 'surface' and r['path'] == origin), None)
    if not clean:
        return dict(
            message='未找到匹配的清洁表面静态结果。请在清洁表面保存静态能量后从该版本建模，或手动选择。'
        )
    saved = {
        c['path']
        for node in records.values()
        if node['status'] != 'trash'
        for v in node['versions']
        if (c := v.get('calculation')) and v.get('event') in ('adsorption_point', 'reference')
    }
    candidates = []
    elements = set()
    base = Formula(clean['formula']).count()
    explicit = bool(focused and focused[0]['role'] == 'candidate')
    for row in usable:
        if row['role'] != 'candidate':
            continue
        key = row['key']
        if explicit:
            if row not in focused:
                continue
        elif row['path'] not in saved or _clean_run(records, key['task'], row['version']) != origin:
            continue
        comp = Formula(row['formula']).count()
        extra = comp.keys() - base.keys()
        if len(extra) != 1 or any(comp.get(k) != n for k, n in base.items()):
            continue
        elements.update(extra)
        candidates.append(key['token'])
    result = dict(clean=clean['key']['token'], candidates=[], bulk='', element='')
    if not candidates:
        return dict(
            result, message='已带入清洁表面。尚无关联的可用吸附静态结果，请先计算并保存，或手动选择。'
        )
    if len(elements) != 1 or len(candidates) > 22:
        return dict(result, message='已带入清洁表面。关联结果含多种吸附元素或超过 22 项，请手动选取。')
    el = elements.pop()
    refs = [
        r
        for r in usable
        if r['role'] == 'bulk'
        and r['project_id'] == clean['project_id']
        and r['path'] in saved
        and set(Formula(r['formula']).count()) == {el}
    ]
    result.update(candidates=candidates, element=el)
    if len(refs) == 1:
        result['bulk'] = refs[0]['key']['token']
    result['message'] = f'已按版本来源带入清洁表面与 {len(candidates)} 个 {el} 构型。' + (
        '已选同一课题中唯一保存的单质参考，请核对参考相。' if result['bulk'] else '请指定元素参考能。'
    )
    return result
