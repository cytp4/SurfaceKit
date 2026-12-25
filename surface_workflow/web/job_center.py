"""Project-host job inventory. Paths and scheduler IDs are resolved only from saved run records."""

from __future__ import annotations

import getpass
from contextlib import nullcontext
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import tempfile
import time
from typing import Literal
import uuid

from pydantic import BaseModel, ConfigDict, Field

from ..project import Project
from ..workflows import jobs
from . import files, research_runs as runs
from .editor_backend.poscar import PoscarDocument
from .research import _commit, _exclusive, _inside, _read, _snapshot
from .tasks import atomic

ID = r'^[a-f0-9]{32}$'
FLOAT = r'[+-]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][+-]?\d+)?'
ACTIVE = {
    'RUN': 'running',
    'PEND': 'pending',
    'WAIT': 'pending',
    'PSUSP': 'suspended',
    'USUSP': 'suspended',
    'SSUSP': 'suspended',
}
# ZBRENT is also the normal VASP line-search routine. Only associate an
# error with it on the same line. Keep standalone markers in short crash logs.
ZBRENT_ERROR = re.compile(
    r'\bZBRENT\b[^\r\n]*\b(?:FATAL|ERROR|FAILED|FAILURE|ABORT(?:ED|ING)?)\b'
)
ERRORS = [
    ('ZBRENT', '离子步线搜索失败。检查结构和离子步长，核对电子收敛。'),
    ('BRMIX', '电荷混合异常。检查初始磁矩和电子迭代设置。'),
    ('EDDDAV', '电子本征值求解异常。检查原子间距及电子算法。'),
    ('ZHEGV', '矩阵求解失败。检查原子是否重叠及电子迭代设置。'),
    ('VERY BAD NEWS', 'VASP 报告严重错误。请核对输入文件与错误附近的输出。'),
    ('SEGMENTATION FAULT', '进程异常退出。检查内存与并行配置。'),
    ('OUT OF MEMORY', '内存不足。请核对内存需求与并行资源。'),
    ('TERM_RUNLIMIT', '达到队列运行时间限制。请检查运行时限与续算结构。'),
    ('TERM_MEMLIMIT', '作业超出内存限制。请调整内存或并行资源。'),
    ('NO SPACE LEFT ON DEVICE', '存储空间不足。请检查计算目录配额。'),
    ('MPI_ABORT', 'MPI 进程中止。请查看中止之前的错误信息。'),
]


class JobKey(BaseModel):
    model_config = ConfigDict(extra='forbid')
    task: str = Field(pattern=ID)
    run: str = Field(pattern=ID)
    index: int = Field(ge=0, le=99)
    token: str = Field(pattern=r'^[a-f0-9]{64}$')


class JobRequest(BaseModel):
    model_config = ConfigDict(extra='forbid')
    task_filter: str | None = Field(default=None, pattern=ID)
    action: Literal['overview', 'detail', 'cancel', 'retry', 'continue']
    selection: list[JobKey] = Field(default_factory=list, max_length=24)
    approved: bool = Field(default=False, strict=True)
    checkpoint: str | None = Field(default=None, pattern=r'^[a-f0-9]{64}$')


def _tail(folder, name, size):
    path = _inside(folder, name)
    if not path.is_file():
        return ''
    with path.open('rb') as handle:
        handle.seek(max(0, path.stat().st_size - size))
        return handle.read(size).decode('utf8', errors='replace')


def _number(value):
    x = float(value.replace('D', 'E').replace('d', 'e'))
    return x if math.isfinite(x) else None


def progress(folder, atoms, details=False):
    osz = _tail(folder, 'OSZICAR', 256 * 1024 if details else 16384)
    out = _tail(folder, 'OUTCAR', 1024 * 1024 if details else 24576)
    log = _tail(folder, 'cal.out', 16384 if details else 4096)
    xml = _tail(folder, 'vasprun.xml', 1024)
    energies = []
    for match in re.finditer(r'(?m)^\s*(\d+)\s+F\s*=.*?\bE0\s*=\s*(' + FLOAT + ')', osz):
        val = _number(match[2])
        if val is not None:
            energies.append([int(match[1]), val])
    electronic = re.findall(r'(?m)^\s*(?:DAV|RMM|CG|DMP|DIA|RMM-DIIS)\s*:\s*(\d+)\s+', osz)
    e0 = re.findall(r'\bE0\s*=\s*(' + FLOAT + ')', osz) or re.findall(
        r'energy\(sigma->0\)\s*=\s*(' + FLOAT + ')', out
    )
    text = (out + '\n' + log).upper()
    finished = 'GENERAL TIMING AND ACCOUNTING' in text or '</modeling>' in xml
    accuracy = 'REACHED REQUIRED ACCURACY' in text
    issues = []
    for code, advice in ERRORS:
        if code not in text:
            continue
        if code == 'ZBRENT' and not ZBRENT_ERROR.search(text):
            if finished or accuracy or not re.search(r'(?m)^[ \t]*ZBRENT[ \t\r]*$', text):
                continue
        issues.append(dict(code=code, advice=advice))
    if 'ELECTRONIC SELF-CONSISTENCY WAS NOT ACHIEVED' in text:
        issues.append(dict(code='SCF', advice='电子自洽未达到要求，请检查电子步数和收敛设置。'))
    result = dict(
        ionic=energies[-1][0] if energies else None,
        electronic=int(electronic[-1]) if electronic else None,
        energy=_number(e0[-1]) if e0 else None,
        issues=issues,
        accuracy=accuracy,
        finished=finished,
        incomplete_xml=bool(xml.strip() and '</modeling>' not in xml),
        output=bool(osz or out or log or xml),
    )
    if details:
        max_force = None
        for block in reversed(out.split('TOTAL-FORCE (eV/Angst)')[1:]):
            values = []
            for line in block.splitlines()[1:]:
                fields = line.split()
                if not fields or line.strip().startswith('---'):
                    if values:
                        break
                    continue
                if len(fields) != 6 or not all(re.fullmatch(FLOAT, x) for x in fields):
                    break
                vec = [_number(x) for x in fields[3:]]
                if None in vec:
                    break
                values.append(math.hypot(*vec))
            if len(values) == atoms and values and math.isfinite(max(values)):
                max_force = max(values)
                break
        result.update(
            force=max_force,
            energies=energies[-80:],
            logs={k: v[-6000:] for k, v in [('OSZICAR', osz), ('OUTCAR', out), ('cal.out', log)] if v},
        )
    return result


def _queue():
    """Long output supplies owner and working directory, including wrapped path lines."""
    user = getpass.getuser()
    if not re.fullmatch('[A-Za-z0-9_][A-Za-z0-9_.@-]*', user):
        return {}, '无法识别当前账号。'
    reply = jobs._run_lsf_command(['bjobs', '-a', '-l', '-u', user], timeout=10)
    text = reply['output']
    if reply['status'] != 'ok':
        if 'No unfinished job found' in text or 'No job found' in text:
            return {}, ''
        return {}, '未能查询 LSF，以下保留提交记录和文件进度。请检查服务器环境。'
    mapped = {}
    for part in re.split(r'(?m)^[ \t]*(?=Job\s+<)', text):
        match = re.match(r'Job\s+<([1-9][0-9]*)>', part)
        if not match:
            continue
        clean = re.sub(r'\r?\n[ \t]{8,}', '', part)
        header = clean.split('\n', 1)[0]
        owner = re.findall(r'\bUser\s*<([^>]+)>', header)
        status = re.findall(r'\bStatus\s*<([A-Z]+)>', header)
        cwd = re.search(r'Submitted from host\s*<[^>]+>[^\n;]*?\bCWD\s*<([^>\n]+)>', clean)
        if owner != [user] or len(status) != 1 or not cwd:
            continue
        path = cwd[1]
        if path.startswith('$HOME/'):
            path = str(Path.home() / path[6:])
        elif path.startswith('~/'):
            path = str(Path.home() / path[2:])
        if not path.startswith('/'):
            continue
        mapped[(match[1], path)] = status[0]
    return mapped, (
        'LSF 返回格式无法核验账号与目录，请在服务器资源页查看原始作业。'
        if text.strip() and not mapped
        else ''
    )


def _load(root, records, target, run):
    if not re.fullmatch(ID, target) or not re.fullmatch(ID, run):
        raise ValueError('记录编号无效。')
    meta = _inside(root, f'.surfacekit-web/research/runs/{target}/{run}.json')
    if not meta.is_file():
        raise ValueError('作业记录已移除。')
    r = json.loads(meta.read_text(encoding='utf8'))
    item = records[target]
    if not 1 <= r['version'] <= len(item['versions']):
        raise ValueError('研究版本不存在。')
    v = item['versions'][r['version'] - 1]
    path = f'SurfaceKit/{target}/calculations/{run}'
    if (
        r['path'] != path
        or r['target'] != target
        or r['run'] != run
        or r['structure'] != v['digest']
        or r['scan'] not in ('single', 'encut', 'kpoints', 'models', 'eos')
        or r['profile'] not in runs.PROFILES
    ):
        raise ValueError('计算记录与版本不匹配。')
    return meta, r, item, v


def _point(root, r, i):
    points = r.get('cases', [r])
    if i >= len(points):
        raise ValueError('测试点不存在。')
    case = points[i]
    name = f'point-{i + 1:02d}' if 'cases' in r else ''
    if case.get('name', '') != name:
        raise ValueError('测试点编号不匹配。')
    return case, _inside(root, r['path'] + ('/' + name if name else ''))


def _token(r, case, i):
    return runs.signature(
        [
            r['target'],
            r['run'],
            r['version'],
            r['fingerprint'],
            i,
            case.get('hashes'),
            case.get('job_id'),
            case.get('status'),
            case.get('stop'),
        ]
    )


def _classify(case, scheduler, metrics, missing):
    if missing:
        return 'missing'
    if case['status'] == 'dry_run':
        return 'simulation'
    if scheduler in ACTIVE:
        return (
            'stopping'
            if case.get('stop', {}).get('status') in ('requested', 'unknown')
            else ACTIVE[scheduler]
        )
    if scheduler == 'EXIT':
        return 'failed'
    if case['status'] in ('submitting', 'uncertain'):
        return 'unknown'
    if metrics['issues']:
        return 'alert'
    if scheduler == 'DONE':
        return 'ended'
    if case['status'] == 'prepared' and not metrics['output']:
        return 'ready'
    if metrics['finished'] or metrics['accuracy']:
        return 'output'
    return 'unknown'


def calculation_result(row, *, legacy=False):
    """Describe VASP evidence separately from the state used by job controls."""
    state = row['state']
    scheduler = row.get('scheduler')
    if state in ('simulation', 'ready', 'running', 'pending', 'suspended', 'stopping'):
        return None, ''
    if scheduler == 'EXIT' or state == 'failed':
        return 'failed', 'LSF 报告作业异常退出，请查看作业日志。'
    if state == 'missing':
        return 'unverified', '计算目录缺失，无法检查输出。'
    if row.get('receipt') in ('uncertain', 'submitting'):
        return 'unverified', '提交回执尚未确认，请先核对调度记录。'

    codes = {issue['code'] for issue in row.get('issues', [])}
    # Earlier bridges flagged ordinary line searches as errors. A short
    # summary cannot tell whether the original ZBRENT message was fatal.
    if legacy and 'ZBRENT' in codes:
        logs = '\n'.join(row.get('logs', {}).values()).upper()
        if not ZBRENT_ERROR.search(logs):
            codes.remove('ZBRENT')
    errors = codes - {'NSW', 'SCF'}
    if errors:
        return 'failed', '输出中存在错误记录（' + '、'.join(sorted(errors)) + '）。'
    if row.get('incomplete_xml'):
        return 'unverified', 'vasprun.xml 不完整，请核对输出文件。'
    if 'SCF' in codes:
        return 'unconverged', 'VASP 报告电子自洽未收敛。'
    limit = row.get('nsw')
    if 'NSW' in codes or (
        row.get('finished') and limit and limit > 0 and not row.get('accuracy')
        and (row.get('ionic') or 0) >= limit
    ):
        return 'unconverged', '已用完离子步数，未发现达到弛豫精度的标记。'
    if state == 'alert':
        return 'unverified', '告警摘要缺少明确的报错信息，请核对 OUTCAR 和 cal.out。'
    if not row.get('finished'):
        return 'unverified', '缺少 VASP 正常结束标记，请核对输出文件。'
    energy = row.get('energy')
    if energy is None or not math.isfinite(energy):
        return 'unverified', '未读到有效的最终能量。'
    if limit == 0:
        return 'completed', '静态计算正常结束，已读到最终能量。'
    if limit is None or limit < 0:
        return 'unverified', '无法确认计算的离子步设置。'
    if row.get('accuracy'):
        return 'converged', 'VASP 已报告达到弛豫精度，计算正常结束。'
    return 'unverified', '弛豫结束前未发现达到精度的标记，也未达到离子步上限。'


def _receipt_matches(folder, jid):
    try:
        receipt = json.loads(_inside(folder, 'submit_info.json').read_text(encoding='utf8'))
        return (
            isinstance(receipt, dict)
            and receipt.get('status') == 'submitted'
            and str(receipt.get('job_id')) == jid
            and receipt.get('workdir') == str(folder)
        )
    except (ValueError, OSError):
        return False


def _live_config(root):
    try:
        files.path_for(root, 'workflow.toml')
        return not Project(root).config.dry_run
    except (ValueError, OSError, KeyError, TypeError):
        return False


def _describe(root, records, entry, i, queue, live, details=False):
    meta, r, item, v = entry
    case, folder = _point(root, r, i)
    key = dict(task=item['id'], run=r['run'], index=i, token=_token(r, case, i))
    jid = str(case.get('job_id') or '')
    stat = queue.get((jid, str(folder))) if case['status'] == 'submitted' else None
    parent = item
    seen = set()
    while parent.get('parent') in records and parent['id'] not in seen:
        seen.add(parent['id'])
        parent = records[parent['parent']]
    metrics = progress(folder, case.get('atoms', r['atoms']), details)
    texts = case.get('texts') or r['texts']
    limit = re.search(r'(?im)^\s*NSW\s*=\s*([0-9]+)\b', texts['INCAR'])
    nsw = int(limit[1]) if limit else None
    if (
        _relaxing(r)
        and nsw
        and (metrics['ionic'] or 0) >= nsw
        and (stat in ('DONE', 'EXIT') or metrics['finished'])
        and not metrics['accuracy']
    ):
        metrics['issues'].append(
            dict(code='NSW', advice='已达到离子步上限，输出尾部未发现精度达标标记。请核对力和收敛情况。')
        )
    state = _classify(case, stat, metrics, not folder.is_dir())
    profile = runs.PROFILES[r['profile']]
    if r.get('analysis_only'):
        profile = '独立静态重算'
    elif r['scan'] in ('encut', 'kpoints', 'eos'):
        profile = '静态单点'
    label = case.get('title', '')
    if not label and 'cases' in r:
        point = case.get('point')
        label = {
            'encut': str(point) + ' eV',
            'eos': '× ' + str(point),
            'kpoints': ' × '.join(map(str, point)) if isinstance(point, list) else '',
        }.get(r['scan'], '')
    row = dict(
        key=key,
        project=parent['name'],
        project_id=parent['id'],
        task=item['name'],
        version=v['number'],
        title=v.get('title'),
        formula=case.get('formula', r['formula']),
        created=r['created'],
        profile=profile,
        nsw=nsw,
        scan=r['scan'],
        kind=(r.get('spec') or {}).get('kind'),
        label=label,
        points=len(r.get('cases', [r])),
        queue=r['resources']['queue'],
        nodes=r['resources'].get('nodes'),
        cores=r['resources']['total_cores'],
        job_id=jid,
        state=state,
        scheduler=stat,
        receipt=case['status'],
        applied=r.get('applied'),
        stop=case.get('stop'),
        path=folder.relative_to(root).as_posix(),
        can_cancel=bool(
            live
            and stat in ACTIVE
            and re.fullmatch('[1-9][0-9]*', jid)
            and not case.get('stop')
            and not r['simulation_only']
            and _receipt_matches(folder, jid)
        ),
        **metrics,
    )
    row['result_state'], row['result_reason'] = calculation_result(row)
    if details:
        row.update(
            reason=case.get('reason', ''),
            origin=r.get('recovery'),
            incar=texts['INCAR'],
            kpoints=texts['KPOINTS'],
            module=r['module'],
            fingerprint=r['fingerprint'],
            structure=case['hashes']['POSCAR'],
            checkpoint=None,
            can_retry=False,
        )
        if state in ('failed', 'ended', 'alert', 'output') and item['status'] == 'active':
            row['can_retry'] = True
            if _relaxing(r) and (folder / 'CONTCAR').is_file():
                try:
                    row['checkpoint'] = hashlib.sha256(_continuation(folder)).hexdigest()
                except (ValueError, OSError):
                    row['checkpoint_error'] = 'CONTCAR 与输入不匹配或内容不完整，无法续算。'
    return row


def _relaxing(r):
    return (
        (r['scan'] == 'single' or r['scan'] == 'models' and r['profile'] == 'adsorption_relax')
        and r['profile'].endswith(('relax', 'isif2', 'isif3'))
        and not r.get('analysis_only')
    )


def _continuation(folder):
    path = _inside(folder, 'CONTCAR')
    if not path.is_file() or not 0 < path.stat().st_size <= files.EDITOR_MAX_BYTES:
        raise ValueError('没有可用的 CONTCAR。')
    raw = path.read_bytes()

    def signature(data):
        doc = PoscarDocument(data, 'POSCAR')
        return [(doc.symbol(a), tuple(a.flags or [True] * 3)) for a in doc.ordered()]

    if signature(raw) != signature(_inside(folder, 'POSCAR').read_bytes()):
        raise ValueError('CONTCAR 的元素、顺序或固定自由度与输入不符。')
    return raw


def _recover(root, index, records, entry, key, request, row):
    """Fork one verified point. The new directory starts prepared and never submits here."""
    _, r, task, v = entry
    case, folder = _point(root, r, key.index)
    runs._check_inputs(folder, case)
    runs._structure(root, v)
    continuing = request.action == 'continue'
    if (
        not row['can_retry']
        or continuing
        and (not row['checkpoint'] or request.checkpoint != row['checkpoint'])
    ):
        raise ValueError('作业状态或续算结构已变化，请刷新核对。')
    raw = _continuation(folder) if continuing else (folder / 'POSCAR').read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != (request.checkpoint if continuing else case['hashes']['POSCAR']):
        raise ValueError('输入已变化，请重新核对。')
    target = uuid.uuid4().hex
    child = dict(
        id=target,
        parent=task['id'],
        name=task['name'][:65]
        + ' · '
        + ('续算' if continuing else '重算')
        + ' '
        + (case.get('name') or r['run'][:6]),
        status='active',
        favorite=False,
        note='',
        revision=1,
        versions=[],
    )
    origin = dict(id=task['id'], version=v['number'])
    trace = dict(
        **origin,
        run=r['run'],
        case=case.get('name'),
        job_id=row['job_id'],
        path=row['path'],
        file='CONTCAR' if continuing else 'POSCAR',
        digest=digest,
    )
    run = uuid.uuid4().hex
    relative = f'SurfaceKit/{target}/calculations/{run}'
    work = _inside(root, relative)
    work.parent.mkdir(parents=True)
    texts = case['texts']
    with tempfile.TemporaryDirectory(dir=work.parent) as tmp:
        tmp = Path(tmp)
        for name in runs.INPUTS:
            if name == 'POSCAR':
                (tmp / name).write_bytes(raw)
            else:
                shutil.copyfile(_inside(folder, name), tmp / name)
                if runs.digest(tmp / name) != case['hashes'][name]:
                    raise ValueError('原始输入已变化。')
        hashes = {name: runs.digest(tmp / name) for name in runs.INPUTS}
        _snapshot(root, child, edited=raw, previous=v, origin=origin, event='recovery')
        new = child['versions'][0]
        settings = runs.settings_for(r).model_dump()
        if settings['auto']:
            settings['values']['encut'] = r['guide']['suggested']
        mesh = r['mesh']
        if r['scan'] == 'encut':
            settings['auto'] = False
            settings['values']['encut'] = case['point']
        elif r['scan'] == 'kpoints':
            mesh = case['point']
        if r['scan'] == 'models':
            new['model_kind'] = 'adsorption' if r['spec']['kind'] in ('sites', 'patterns') else 'surface'
        if r['scan'] == 'models' and r['spec']['kind'] == 'patterns':
            new['pattern_settings'] = dict(spec=r['spec'], source_digest=v['digest'])
        new.update(settings=settings, guidance=r['guide'], recovery=trace, title=child['name'])
        child.update(created=new['created'], updated=new['created'])
        fresh = {
            k: r[k]
            for k in ('profile', 'resources', 'module', 'guide', 'axis', 'spacing', 'simulation_only')
        }
        fresh.update(
            run=run,
            version=1,
            target=target,
            formula=new['formula'],
            atoms=new['atoms'],
            structure=digest,
            created=new['created'],
            path=relative,
            hashes=hashes,
            texts=texts,
            mesh=mesh,
            settings=settings,
            scan='single',
            status='prepared',
            warnings=['独立重建输入，未复制输出、WAVECAR 或 CHGCAR。请检查参数后再提交。'],
            blockers=[],
            recovery=trace,
            poscar=raw.decode('utf-8-sig', errors='replace')[:4096],
            analysis_only=bool(r.get('analysis_only') or r['scan'] != 'single' and not _relaxing(r)),
        )
        if r.get('bulk') and not fresh['analysis_only']:
            fresh['bulk'] = r['bulk']
        if fresh['analysis_only']:
            fresh['warnings'].append('此算例来自批量静态点，结果独立保留，不会补写原扫描或作为参考能。')
        fresh['fingerprint'] = runs.signature(fresh)
        tmp.rename(work)
    directory = _inside(index.parent, 'runs/' + target)
    directory.mkdir()
    atomic(directory / (run + '.json'), fresh)
    records[target] = child
    _commit(index, records)
    return dict(task=target, run=run)


def job_center(root, request):
    req = JobRequest.model_validate(request)
    root = Path(root).resolve()
    directory = _inside(root, '.surfacekit-web/research')
    index = _inside(directory, 'index.json')
    if req.action == 'overview':
        records = _read(index)
        entries = []
        errors = []
        for task in records:
            if req.task_filter and task != req.task_filter:
                continue
            if not re.fullmatch(ID, task):
                continue
            try:
                folder = _inside(directory, 'runs/' + task)
                for f in folder.glob('*.json'):
                    if not re.fullmatch(ID, f.stem):
                        continue
                    try:
                        entries.append(_load(root, records, task, f.stem))
                    except (ValueError, KeyError, IndexError, TypeError, OSError):
                        errors.append(task[:8] + '/' + f.stem[:8])
            except (ValueError, OSError):
                errors.append(task[:8])
        queue, warning = (
            _queue()
            if any(c.get('job_id') for _, r, _, _ in entries for c in r.get('cases', [r]))
            else ({}, '')
        )
        rows = []
        live = bool(queue) and _live_config(root)
        for entry in entries:
            r = entry[1]
            for i in range(len(r.get('cases', [r]))):
                try:
                    rows.append(_describe(root, records, entry, i, queue, live))
                except (ValueError, KeyError, TypeError, OSError):
                    errors.append(r['run'][:8] + '/' + str(i + 1))
        return dict(
            rows=sorted(rows, key=lambda x: -x['created']), warning=warning, errors=errors, root=str(root)
        )
    if not req.selection or (req.action != 'cancel' and len(req.selection) != 1):
        raise ValueError('请明确选择算例。')
    if req.action != 'detail' and not req.approved:
        raise ValueError('需要明确确认操作。')
    if len({(k.task, k.run, k.index) for k in req.selection}) != len(req.selection):
        raise ValueError('请勿重复选择。')
    if not index.is_file():
        raise ValueError('没有研究记录。')
    with nullcontext() if req.action == 'detail' else _exclusive(directory):
        records = _read(index)
        selected = []
        for key in req.selection:
            if key.task not in records:
                raise ValueError('研究任务已移除。')
            entry = _load(root, records, key.task, key.run)
            case, folder = _point(root, entry[1], key.index)
            if key.token != _token(entry[1], case, key.index):
                raise ValueError('记录已变化，请刷新后核对。')
            selected.append((entry, key, case, folder))
        queue, warning = _queue() if any(c.get('job_id') for _, _, c, _ in selected) else ({}, '')
        live = bool(queue) and _live_config(root)
        if req.action != 'cancel':
            entry, key, _, _ = selected[0]
            row = _describe(root, records, entry, key.index, queue, live, details=True)
            if req.action == 'detail':
                return dict(row=row, warning=warning)
            return _recover(root, index, records, entry, key, req, row)
        if len({c.get('job_id') for _, _, c, _ in selected}) != len(selected):
            raise ValueError('作业号重复，请核对作业。')
        for entry, key, case, folder in selected:
            row = _describe(root, records, entry, key.index, queue, live)
            if not row['can_cancel']:
                raise ValueError('无法核验账号、作业状态、提交回执、配置或工作目录，已停止操作。')
        results = []
        for (meta, r, _, _), key, case, folder in selected:
            # Always reload before writing, because several points can share one run file.
            record = json.loads(meta.read_text())
            point, _ = _point(root, record, key.index)
            if key.token != _token(record, point, key.index):
                raise ValueError('作业已变化。')
            point['stop'] = dict(status='unknown', at=time.time_ns() // 1_000_000)
            atomic(meta, record)
            result = jobs.kill_lsf_jobs([str(point['job_id'])])[0]
            if result['status'] == 'killed':
                point['stop']['status'] = 'requested'
            elif result['status'] != 'timeout':
                point['stop']['status'] = 'failed'
            atomic(meta, record)
            results.append(dict(job_id=point['job_id'], status=point['stop']['status']))
        return dict(results=results)
