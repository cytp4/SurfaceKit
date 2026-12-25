"""Read-only comparisons of versioned Studio runs, on the project host."""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from . import job_center as jobs, research_bulk as bulk, research_models as models, research_runs as runs
from .research import _inside, _read
from . import phase_analysis as phase


class AnalysisRequest(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    action: Literal['catalog', 'compare', 'scan', 'phase_catalog', 'phase']
    phase_input: phase.PhaseInput | None = None
    context: phase.PhaseContext | None = None
    task_filter: str | None = Field(default=None, pattern=jobs.ID)
    selection: list[jobs.JobKey] = Field(default_factory=list, max_length=24)
    tolerance: float | None = Field(default=None, gt=0, le=1e6)


def _catalog(rows):
    fields = (
        'key',
        'project',
        'project_id',
        'task',
        'version',
        'formula',
        'created',
        'profile',
        'scan',
        'kind',
        'label',
        'points',
        'job_id',
        'state',
        'result_state',
        'scheduler',
        'path',
    )
    return [{k: r.get(k) for k in fields} for r in rows]


def _params(text):
    result = {}
    for line in text.splitlines():
        for pair in re.split('[!#]', line, 1)[0].split(';'):
            key, sep, value = pair.partition('=')
            if sep and key.strip().upper() != 'SYSTEM':
                result[key.strip().upper()] = ' '.join(value.split())
    return result


def _source(entry, key, case, folder, queue):
    _, record, task, version = entry
    jid = str(case.get('job_id') or '')
    texts = case['texts']
    params = _params(texts['INCAR'])
    mesh = case['point'] if record['scan'] == 'kpoints' else record['mesh']
    return dict(
        key=key.model_dump(),
        task=task['name'],
        version=version['number'],
        title=version.get('title'),
        label=case.get('title') or '',
        formula=case.get('formula', record['formula']),
        atoms=case.get('atoms', record['atoms']),
        job_id=jid,
        scheduler=queue.get((jid, str(folder))),
        path=record['path'] + ('/' + case['name'] if case.get('name') else ''),
        profile=runs.PROFILES[record['profile']] if jobs._relaxing(record) else '静态单点',
        encut=params.get('ENCUT'),
        mesh=mesh,
        incar=texts['INCAR'],
        kpoints=texts['KPOINTS'],
        structure=case['hashes']['POSCAR'],
        potcar=case['hashes']['POTCAR'],
        module=record['module'],
        fingerprint=record['fingerprint'],
        created=record['created'],
        volume=case.get('volume'),
        point=case.get('point'),
        energy=None,
        reason='',
        history=[],
        warning='',
    )


def _inspect(root, entry, case, folder, row, *, for_phase=False):
    _, r, _, v = entry
    if case['status'] == 'dry_run' or r['simulation_only']:
        raise ValueError('模拟算例不参与分析')
    if case['status'] not in ('submitted', 'prepared'):
        raise ValueError('提交状态待核对')
    if row['scheduler'] and row['scheduler'] != 'DONE':
        raise ValueError('LSF ' + row['scheduler'] + '，作业未正常结束')
    if not folder.is_dir():
        raise ValueError('计算目录缺失')
    runs._check_inputs(folder, case)
    runs._structure(root, v)
    if not any((folder / name).is_file() for name in ('OUTCAR', 'OSZICAR', 'vasprun.xml')):
        raise ValueError('暂无计算输出')
    tracked = [folder / name for name in runs.OUTPUTS]

    def stamp():
        return [(s.st_size, s.st_mtime_ns) if f.is_file() and (s := f.stat()) else None for f in tracked]

    before = stamp()
    report = runs._report(folder)
    row.update(
        energy_source=report.get('energy_source'), convergence_source=report.get('convergence_source')
    )
    if not report.get('converged'):
        raise ValueError('未确认收敛 · ' + str(report.get('convergence_source') or '缺少输出'))
    if not report.get('usable') or report.get('energy') is None or not math.isfinite(report['energy']):
        raise ValueError('缺少有效结构或 E₀')
    doc, cell = bulk.read_cell((folder / 'POSCAR').read_bytes())
    if len(cell) != row['atoms'] or report['composition'] != models.composition(cell):
        raise ValueError('输出原子数或元素组成与输入不一致')
    if jobs._relaxing(r):
        if report['structure_source'] != 'CONTCAR':
            raise ValueError('弛豫缺少完整 CONTCAR')
        _, final = bulk.read_cell((folder / 'CONTCAR').read_bytes())
        if cell.species != final.species:
            raise ValueError('输出元素顺序与输入不一致')
    elif not bulk.static_structure_matches(folder, report):
        raise ValueError('静态结果结构与输入不匹配')
    progress = jobs.progress(folder, len(cell), True)
    if before != stamp():
        raise ValueError('读取时输出发生变化，请刷新')
    if not row['scheduler']:
        row['warning'] = '未取得 LSF 结束状态，依据文件核验'
    criteria = {
        '元素组成': report['composition'],
        '计算类型': (r['profile'], bool(r.get('analysis_only'))),
        '赝势': row['potcar'],
        '计算环境': row['module'],
        '晶胞': cell.lattice.matrix.round(6).tolist(),
        '固定自由度': [list(a.flags or (True,) * 3) for a in doc.ordered()],
        'KPOINTS': [' '.join(s.split()) for s in row['kpoints'].splitlines()[1:] if s.strip()],
        'INCAR': _params(row['incar']),
    }
    if r['profile'] == 'surface_static' and r['scan'] == 'single' and not r.get('analysis_only'):
        surface = models.surface_energy(cell, report['energy'], r.get('bulk'), row['incar'], r['guide'])
        row.update(
            gamma=surface.get('gamma'),
            reference=surface.get('bulk_run'),
            surface_note=surface.get('reason') or surface.get('warning'),
        )
    row.update(
        energy=report['energy'],
        history=progress['energies'],
        force=progress['force'],
        result_structure=runs.digest(folder / report['structure_source']),
        criteria=criteria,
    )
    if for_phase:
        phase.phase_inputs(row, r, cell, doc)


def _compare(rows):
    first = next((r for r in rows if r['energy'] is not None), None)
    if first:
        for row in rows:
            if row['energy'] is None:
                continue
            diff = []
            for field, base in first['criteria'].items():
                actual = row['criteria'][field]
                if actual != base:
                    if field == 'INCAR':
                        diff.extend(
                            sorted(k for k in base.keys() | actual.keys() if base.get(k) != actual.get(k))
                        )
                    else:
                        diff.append(field)
            if diff:
                row['reason'] = '与首个有效算例的' + '、'.join(diff) + '不一致'
    valid = [row for row in rows if not row['reason']]
    if valid:
        best = min(row['energy'] for row in valid)
        for row in valid:
            row['relative'] = row['energy'] - best
    for row in rows:
        row.pop('criteria', None)
    return dict(kind='compare', rows=rows)


def _scan(r, rows, tolerance):
    kind = (r.get('spec') or {}).get('kind') or r['scan']
    if kind not in ('encut', 'kpoints', 'layers', 'vacuum', 'sites', 'patterns', 'eos'):
        raise ValueError('请选择完整扫描记录。')
    pairs = [(row['point'], row['energy']) for row in rows]
    for row in rows:
        row.pop('criteria', None)
    result = dict(kind=kind, rows=rows, notes=list(r.get('warnings', [])))
    if kind == 'eos':
        result['fit'] = bulk.fit_eos(r, [e for _, e in pairs])
        return result
    limit = tolerance or r.get('tolerance') or 10
    if kind in ('encut', 'kpoints'):
        checks = runs.convergence(pairs, r['atoms'], limit)
    else:
        checks = models.analyze_series(r, pairs, limit)
    for row, check in zip(rows, checks['rows']):
        row.update(check)
    if kind in ('sites', 'patterns'):
        if r.get('clean') and r.get('chemical') is not None:
            result['adsorption'] = dict(
                clean=r['clean']['energy'],
                path=r['clean']['path'],
                chemical=r['chemical'],
                source=r['chemical_source'],
            )
        if not checks['complete']:
            result['notes'].append('存在不可用构型，暂不计算整组相对能与吸附能。')
    else:
        result.update(
            tolerance=limit,
            complete=checks['complete'],
            converged=checks['converged'],
            recommended=checks['recommended'],
            default_tolerance=r.get('tolerance') or 10,
        )
        if kind == 'layers':
            if not r.get('bulk'):
                result['notes'].append('缺少匹配的体相参考，无法判断表面能收敛。')
            else:
                result['bulk'] = dict(run=r['bulk']['run'], per_atom=r['bulk']['per_atom'])
    return result


def analyze(root, request):
    req = AnalysisRequest.model_validate(request)
    if root is None:
        from .analysis_samples import examples

        return examples(req)
    root = Path(root).resolve()
    if req.action in ('catalog', 'phase_catalog'):
        result = jobs.job_center(root, dict(action='overview', task_filter=req.task_filter))
        rows = _catalog(result['rows'])
        if req.action == 'phase_catalog':
            rows = phase.catalog(rows)
            if req.context:
                records = _read(_inside(root, '.surfacekit-web/research/index.json'))
                return dict(
                    rows=rows,
                    warning=result['warning'],
                    errors=result['errors'],
                    preset=phase.preset(rows, records, req.context),
                )
        return dict(rows=rows, warning=result['warning'], errors=result['errors'])
    keys = req.selection
    if not keys or len({(k.task, k.run, k.index) for k in keys}) != len(keys):
        raise ValueError('请选择不重复的算例。')
    records = _read(_inside(root, '.surfacekit-web/research/index.json'))
    entries = {}
    selected = []
    for key in keys:
        if key.task not in records:
            raise ValueError('任务已移除，请刷新。')
        ident = (key.task, key.run)
        if ident not in entries:
            entries[ident] = jobs._load(root, records, *ident)
        entry = entries[ident]
        record = entry[1]
        case, folder = jobs._point(root, record, key.index)
        if key.token != jobs._token(record, case, key.index):
            raise ValueError('计算记录已变化，请刷新。')
        if (
            req.action == 'compare'
            and record['scan'] != 'single'
            and (record.get('spec') or {}).get('kind') not in ('sites', 'patterns')
        ):
            raise ValueError('请在扫描分析中选择参数扫描。')
        selected.append((entry, key, case, folder))
    if req.action == 'scan':
        if len(entries) != 1 or [k.index for k in keys] != list(range(len(record.get('cases', [])))):
            raise ValueError('必须按原顺序选择完整扫描。')
    queue, warning = jobs._queue() if any(c.get('job_id') for _, _, c, _ in selected) else ({}, '')
    rows = []
    for entry, key, case, folder in selected:
        row = _source(entry, key, case, folder, queue)
        try:
            _inspect(root, entry, case, folder, row, for_phase=req.action == 'phase')
        except (ValueError, OSError, IndexError, KeyError, TypeError, ArithmeticError, RuntimeError) as exc:
            row.update(energy=None, reason=str(exc)[:200] or '无法核验结果')
        rows.append(row)
    if req.action == 'phase':
        return dict(**phase.calculate(rows, req.phase_input), warning=warning)
    result = _compare(rows) if req.action == 'compare' else _scan(record, rows, req.tolerance)
    return dict(**result, warning=warning)
