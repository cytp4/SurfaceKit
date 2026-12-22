"""Version-bound VASP inputs, LSF receipts and explicit result import on the project host."""

from __future__ import annotations

from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import tempfile
import time
from typing import Literal, Annotated

from pydantic import BaseModel, ConfigDict, Field

from .. import vasp
from ..project import Project
from ..scheduler import lsf_queue_layout, resolve_lsf_resources
from . import files, research_bulk, research_models as models
from .editor_backend.poscar import PoscarDocument
from .research import _inside, _read, _exclusive, _commit, _snapshot, _potcar
from .research_parameters import recommend, settings_for
from .tasks import atomic

PROFILES = {
    'bulk_relax_isif2': '体相弛豫 · 固定晶胞',
    'bulk_relax_isif3': '体相弛豫 · 晶胞与原子',
    'bulk_static': '体相静态能量',
    'surface_relax': '表面弛豫',
    'surface_static': '表面静态能量',
    'adsorption_static': '吸附静态能量',
    'adsorption_relax': '吸附结构弛豫',
    'cluster_relax': '团簇弛豫',
}
INPUTS = ('POSCAR', 'INCAR', 'KPOINTS', 'POTCAR', 'vasp.lsf')
OUTPUTS = ('OUTCAR', 'CONTCAR', 'OSZICAR', 'vasprun.xml', 'cal.out')
ID = '^[a-f0-9]{32}$'
SHA = '^[a-f0-9]{64}$'


class RunRequest(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)
    action: Literal[
        'options',
        'preview',
        'prepare',
        'simulate',
        'submit',
        'inspect',
        'apply',
        'cell_info',
        'cell_save',
        'model_preview',
        'pattern_info',
        'pattern_pool',
        'pattern_save',
        'model_save',
        'case_branch',
    ]
    target: str = Field(pattern=ID)
    version: int = Field(ge=1)
    scan: Literal['single', 'encut', 'kpoints', 'eos', 'models'] = 'single'
    spec: models.ModelSpec | None = None
    model_digest: str | None = Field(default=None, pattern=SHA)
    choices: list[Annotated[int, Field(ge=0)]] = Field(default_factory=list, max_length=24)
    branches: bool = False
    chemical: float | None = None
    chemical_source: str = Field(default='', max_length=180)
    symprec: float = Field(default=0.01, gt=0, le=1)
    basis: Literal['primitive', 'conventional'] | None = None
    scales: list[Annotated[float, Field(gt=0)]] = Field(default_factory=list, max_length=24)
    cutoffs: list[Annotated[int, Field(gt=0)]] = Field(default_factory=list, max_length=24)
    meshes: list[
        tuple[Annotated[int, Field(gt=0)], Annotated[int, Field(gt=0)], Annotated[int, Field(gt=0)]]
    ] = Field(default_factory=list, max_length=24)
    tolerance: float | None = Field(default=None, gt=0)
    profile: str | None = Field(default=None, max_length=80)
    queue: str | None = Field(default=None, max_length=80)
    nodes: float | None = Field(default=None, ge=0.5)
    cores: int | None = Field(default=None, ge=1)
    fingerprint: str | None = Field(default=None, pattern=SHA)
    run: str | None = Field(default=None, pattern=ID)
    approved: bool = Field(default=False, strict=True)
    expected: int | None = Field(default=None, ge=1)
    result_digest: str | None = Field(default=None, pattern=SHA)


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def signature(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def _structure(root, v):
    path = files.path_for(root, v['path'])
    if not path.is_file() or path.stat().st_size > files.EDITOR_MAX_BYTES:
        raise ValueError('当前版本的 POSCAR 不可用。')
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != v['digest']:
        raise ValueError('版本结构已被外部修改，请核对后重新导入。')
    doc = PoscarDocument(raw, 'POSCAR')
    groups = {a.group for a in doc.records.values()}
    symbols = [g['symbol'] for g in doc.groups]
    if (
        len(groups) != len(symbols)
        or len(set(symbols)) != len(symbols)
        or any(g['label'] != g['symbol'] for g in doc.groups)
    ):
        raise ValueError('含空分组、重复元素或特殊标签。请先在结构编辑器核对元素分组和赝势顺序。')
    return raw, symbols


def _base_profile(profile):
    if profile in ('surface_static', 'adsorption_static'):
        return 'surface_relax'
    return 'bulk_relax_isif2' if profile == 'bulk_relax_isif3' else profile


def _model_package(root, cfg, v, req, directory, materialize):
    if (
        req.profile not in ('surface_static', 'adsorption_relax')
        or not req.spec
        or req.spec.kind not in ('layers', 'vacuum', 'sites', 'patterns')
    ):
        raise ValueError('请选择层数、真空或吸附位点静态扫描。')
    raw, _ = _structure(root, v)
    selected = models.select(*models.generate(raw, req.spec), req)
    kind = req.spec.kind
    if req.profile == 'adsorption_relax' and (
        kind not in ('sites', 'patterns') or req.chemical is not None
    ):
        raise ValueError('批量弛豫仅用于吸附构型，请移除静态参考能。')
    if kind == 'patterns' and req.chemical is not None:
        raise ValueError('多原子构型仅比较相同组成的相对能量。')
    if kind in ('sites', 'patterns') and any(
        row['composition'] != selected[0][0]['composition'] for row, _ in selected
    ):
        raise ValueError('批量比较必须选择相同元素和原子数的构型。')
    if kind not in ('sites', 'patterns') and len(selected) < 3:
        raise ValueError('收敛检查至少需要三个测试点。')
    result = None
    for i, (row, encoded) in enumerate(selected, 1):
        name = f'point-{i:02d}'
        folder = directory / name
        folder.mkdir()
        single = req.model_copy(update=dict(scan='single'))
        cell = models.read_cell(encoded)[1]
        symbols = list(models.composition(cell))
        version = {**v, 'formula': row['formula'], 'atoms': row['atoms']}
        if kind in ('sites', 'patterns'):
            # Re-evaluate automatic ENCUT for the new element, retain manual locks.
            settings = settings_for(v)
            if settings.auto:
                settings.values.encut = None
            version.update(settings=settings.model_dump(), guidance=None)
        part = _package(root, cfg, version, single, folder, materialize, generated=(encoded, symbols))
        if result is None:
            result = dict(**part)
            result.update(
                scan='models',
                spec=req.spec.model_dump(),
                cases=[],
                model_digest=req.model_digest,
                tolerance=req.tolerance or 10,
                formula=v['formula'],
                atoms=v['atoms'],
            )
            if kind == 'layers':
                ref = models.bulk_reference(v)
                if not ref:
                    result['warnings'].append(
                        '层数扫描缺少可核验的体相参考能，只能比较原始能量，无法判定表面能收敛。'
                    )
                else:
                    result['bulk'] = ref
            elif kind == 'sites' and req.chemical is not None:
                clean = v.get('surface_point')
                if (
                    v.get('model_kind') == 'adsorption'
                    or not clean
                    or clean['structure'] != v['digest']
                    or not req.chemical_source.strip()
                ):
                    raise ValueError(
                        '绝对吸附能需要从已保存静态能量的清洁表面出发，并填写吸附原子参考能来源。'
                    )
                if clean['mesh'] != part['mesh'] or clean['incar'] != part['texts']['INCAR']:
                    raise ValueError('吸附与清洁表面 INCAR 或 K 点网格不同，请统一参数后再比较。')
                if not set(clean['potcar']).issubset({r['sha256'] for r in part['guide']['rows']}):
                    raise ValueError('无法核验衬底赝势一致性，请使用相同的逐元素赝势库。')
                result.update(
                    clean=clean, chemical=req.chemical, chemical_source=req.chemical_source.strip()
                )
        if any(part[k] != result[k] for k in ('mesh', 'guide', 'resources', 'texts')):
            raise ValueError('扫描输入不可比，请检查表面元素、赝势和 K 点网格。')
        if kind == 'layers' and result.get('bulk'):
            check = models.surface_energy(cell, 0, result['bulk'], part['texts']['INCAR'], part['guide'])
            if i == 1 and check.get('warning'):
                result['warnings'].append(check['warning'])
            if result['cases'] and any(row[k] != result['cases'][0][k] for k in ('top', 'bottom')):
                check['reason'] = '上下表面组成随层数变化，无法判定同一终止面的收敛。'
            if 'reason' in check:
                result['warnings'].append(check['reason'])
                result.pop('bulk')
        if (
            kind == 'layers'
            and result['cases']
            and not math.isclose(row['area'], result['cases'][0]['area'], rel_tol=1e-6)
        ):
            raise ValueError('各层数的表面面积不一致，请调整终止面。')
        result['cases'].append(
            dict(**row, name=name, status='prepared', poscar=part['poscar'], texts=part['texts'])
        )
    result.pop('fingerprint')
    result['fingerprint'] = signature(result)
    return result


def _package(root, cfg, v, req, directory, materialize, generated=None):
    if req.scan == 'models':
        return _model_package(root, cfg, v, req, directory, materialize)
    if req.scan == 'eos' and req.profile != 'bulk_static':
        raise ValueError('晶格扫描使用体相静态能量配置。')
    profile = _base_profile(req.profile)
    if profile not in PROFILES or profile not in cfg.vasp_profiles:
        raise ValueError('请选择可用的计算类型。')
    if req.queue not in cfg.queue_cores or cfg.queue_cores[req.queue] <= 0:
        raise ValueError('请选择已配置的 LSF 队列。')
    resources = resolve_lsf_resources(cfg, req.queue, req.nodes, cores=req.cores)
    raw, symbols = generated or _structure(root, v)
    poscar = directory / 'POSCAR'
    poscar.write_bytes(raw)
    sources = []
    guide = recommend(root, symbols, _potcar(v), paths=sources)
    settings = settings_for(v)
    extra = {k.upper(): val for k, val in settings.values.model_dump(exclude_none=True).items()}
    spacing = extra.pop('KSPACING', None)
    blockers = []
    warnings = []
    if v.get('template') or v.get('sample'):
        warnings.append('此版本源自演示结构，正式计算前请核对几何和收敛参数。')
    if guide['rows']:
        if guide['message']:
            warnings.append(guide['message'])
        if any(not r['verified'] for r in guide['rows']):
            blockers.append('POTCAR 中缺少可核验的元素标识，请使用完整的赝势文件。')
        saved = (v.get('guidance') or {}).get('rows', [])
        if saved and [r['sha256'] for r in saved] != [r['sha256'] for r in guide['rows']]:
            blockers.append('赝势与保存时不同，请在计算参数中重新读取并另存版本。')
    else:
        blockers.append(guide['message'])
    if v.get('reference') and req.profile != 'surface_static':
        ref = v['reference']
        if ref['structure'] != v['digest'] or ref['potcar'] != [r['sha256'] for r in guide['rows']]:
            warnings.append('继承的体相参考能来自其他结构或赝势，仅作来源记录。请核对能量可比性。')
    if settings.auto:
        if settings.values.encut and guide['suggested'] and settings.values.encut != guide['suggested']:
            blockers.append('自动 ENCUT 已变化，请先重新保存参数版本。')
        extra['ENCUT'] = guide['suggested']
    if extra.get('ENCUT') and guide['suggested'] and extra['ENCUT'] < guide['suggested']:
        warnings.append('固定的 ENCUT 低于当前建议值，已保留设置。请核对截断能。')
    if not extra.get('ENCUT'):
        blockers.append('缺少可用的 ENCUT，当前仅可查看不完整输入。')
    if req.profile in ('bulk_static', 'surface_static', 'adsorption_static') or req.scan != 'single':
        extra.update(NSW=0, IBRION=-1)
    elif req.profile == 'bulk_relax_isif3':
        extra.update(ISIF=3)
        warnings.append('ISIF = 3 会同时改变晶胞和原子位置，请先核对截断能、应力收敛和约束。')
    if req.scan in ('encut', 'kpoints'):
        if ('encut' if req.scan == 'encut' else 'kspacing') in settings.locks:
            blockers.append('扫描变量已锁定，请在独立分支中解锁并保存参数。')
    mode = vasp.infer_kpoints_mode(profile, cfg)
    if spacing is not None and mode in ('gamma', 'manual'):
        message = '当前配置使用固定 K 点，KSPACING 不参与生成。'
        (blockers if 'kspacing' in settings.locks else warnings).append(message)
    if cfg.scheduler_type.lower() != 'lsf':
        blockers.append('当前版本只支持 LSF 调度。')
    if cfg.dry_run:
        warnings.append('服务器配置为模拟模式。如需正式提交，请先在经典版配置中关闭 dry_run。')
    try:
        mesh = vasp.resolve_kmesh_for_poscar(poscar, cfg, profile, kspacing_override=spacing)
    except ValueError as exc:
        raise ValueError('KPOINTS 生成失败，请核对真空方向和计算类型。' + str(exc)) from exc
    if profile in ('surface_relax', 'adsorption_relax') and mode not in ('surface', 'manual', 'gamma'):
        raise ValueError('表面和吸附任务必须使用适合真空层的 K 点配置。')
    if profile == 'cluster_relax':
        if v.get('model_kind') in ('surface', 'adsorption'):
            blockers.append('该版本含衬底，请选择表面或吸附结构弛豫。')
        if mode != 'gamma' or tuple(mesh['kmesh']) != (1, 1, 1):
            blockers.append('自由团簇需要单 Γ 点，请核对团簇计算配置。')
        warnings.append('请核对各方向的真空、初始键长和自旋设置。几何初猜并不代表稳定结构。')
    if v.get('model_kind') == 'cluster' and profile != 'cluster_relax':
        blockers.append('该版本是自由团簇，请使用团簇弛豫配置。')
    if profile.startswith('bulk'):
        try:
            axis = vasp.analyze_vacuum_axis(poscar)['vacuum_axis_name']
        except ValueError:
            pass
        else:
            issues = blockers if req.profile == 'bulk_relax_isif3' or req.scan == 'eos' else warnings
            issues.append(f'检测到 {axis} 方向可能存在真空层，请确认是否应选择表面或吸附计算。')
    incar = vasp.incar_values_for_profile(cfg, profile, extra)
    if (
        req.profile in ('adsorption_relax', 'surface_relax', 'cluster_relax')
        and req.scan == 'single'
        and (int(incar.get('NSW', 0)) <= 0 or int(incar.get('IBRION', -1)) < 0)
    ):
        blockers.append('请在项目配置中启用离子弛豫。')
    if profile == 'bulk_relax_isif2' and req.scan == 'single':
        if int(incar.get('NSW', 0)) <= 0 or int(incar.get('IBRION', -1)) < 0:
            blockers.append('项目配置未启用离子弛豫，请检查 NSW、IBRION。')
        if req.profile == profile and int(incar.get('ISIF', 2)) != 2:
            blockers.append('固定晶胞弛豫要求项目配置 ISIF = 2。')
    if profile in ('surface_relax', 'adsorption_relax', 'cluster_relax') and int(
        incar.get('ISIF', 2)
    ) not in (0, 1, 2):
        raise ValueError('当前弛豫配置会改变晶胞，请核对 ISIF。')
    if extra.get('ENCUT'):
        vasp.prepare_vasp_package(
            directory,
            poscar,
            cfg,
            profile=profile,
            queue=req.queue,
            nodes=req.nodes,
            cores=req.cores,
            kspacing=spacing,
            incar_extra=extra,
            prepare_potcar=False,
        )
    else:
        # Incomplete preview only. Never invent a cutoff or publish an incomplete run.
        (directory / 'INCAR').write_text(
            ''.join(
                f'{k} = {vasp.format_incar_value(val)}\n' if val is not None else '# ENCUT 待读取\n'
                for k, val in incar.items()
            ),
            encoding='utf-8',
        )
        vasp.write_kpoints(directory, cfg, poscar, profile=profile, kspacing=spacing)
        vasp.write_lsf_script(directory, cfg, queue=req.queue, nodes=req.nodes, cores=req.cores)
    if materialize and not blockers:
        with (directory / 'POTCAR').open('xb') as out:
            for i, path in enumerate(sources):
                audit = hashlib.sha256()
                with path.open('rb') as f:
                    for chunk in iter(lambda: f.read(1024 * 1024), b''):
                        out.write(chunk)
                        audit.update(chunk)
                if audit.hexdigest() != guide['rows'][i]['sha256']:
                    raise ValueError('组装过程中 POTCAR 已变化。')
    texts = {
        name: (directory / name).read_text(encoding='utf8') for name in ('INCAR', 'KPOINTS', 'vasp.lsf')
    }
    result = dict(
        target=req.target,
        version=v['number'],
        formula=v['formula'],
        atoms=v['atoms'],
        structure=v['digest'],
        profile=req.profile,
        resources=asdict(resources),
        module=cfg.vasp_module,
        settings=settings.model_dump(),
        guide=guide,
        texts=texts,
        mesh=list(mesh['kmesh']),
        axis=mesh.get('vacuum_axis_name'),
        spacing=mesh['kspacing'],
        blockers=blockers,
        warnings=warnings,
        simulation_only=cfg.dry_run,
    )
    if req.profile == 'adsorption_static':
        models.check_slab(models.read_cell(raw)[1])
        if v.get('model_kind') != 'adsorption':
            warnings.append('请确认输入含吸附物。结果仅作为吸附构型静态能量，不能用作清洁表面参考。')
    if req.profile == 'surface_static' and generated is None:
        cell = models.read_cell(raw)[1]
        models.check_slab(cell)
        if v.get('model_kind') == 'adsorption':
            raise ValueError('当前版本含吸附物，请选择吸附前的清洁表面版本。')
        result['bulk'] = models.bulk_reference(v)
        check = models.surface_energy(cell, 0, result['bulk'], texts['INCAR'], guide)
        if 'reason' in check or 'warning' in check:
            warnings.append(check.get('warning') or check['reason'])
    result['scan'] = req.scan
    result['poscar'] = raw.decode('utf-8-sig', errors='replace')[:4096]
    if req.scan == 'eos':
        base, fixed = research_bulk.scan_plan(raw, req.scales, mesh)
        result.update(mesh=fixed, base_volume=float(base.volume), base_lengths=list(base.lattice.abc))
        points = req.scales
    elif req.scan != 'single':
        result['tolerance'] = req.tolerance or getattr(settings.thresholds, req.scan)
        points = req.cutoffs if req.scan == 'encut' else req.meshes
        if len(points) < 3:
            raise ValueError('至少设置三个有序测试点，以比较两次连续变化。')
        if req.scan == 'encut':
            if points != sorted(set(points)):
                raise ValueError('请按升序输入不重复的 ENCUT。')
            if guide['suggested'] and points[0] < guide['suggested']:
                warnings.append('扫描起点低于建议截断能，请核对候选范围。')
        else:
            for a, b in zip(points, points[1:]):
                if a == b or any(x > y for x, y in zip(a, b)):
                    raise ValueError('K 点网格应逐步加密，各方向均不能减小。')
            if profile == 'cluster_relax':
                raise ValueError('团簇配置使用单 Γ 点，请选择其他计算类型。')
            if profile in ('surface_relax', 'adsorption_relax'):
                axis = mesh.get('vacuum_axis')
                if axis is None:
                    axis = vasp.analyze_vacuum_axis(poscar)['vacuum_axis']
                if any(point[axis] != 1 for point in points):
                    raise ValueError('真空方向 ' + 'abc'[axis] + ' 的 K 点数必须为 1。')
    if req.scan != 'single':
        result['cases'] = []
        for i, point in enumerate(points):
            name = f'point-{i + 1:02d}'
            case = directory / name
            case.mkdir()
            for file in INPUTS:
                if (directory / file).exists():
                    shutil.copyfile(directory / file, case / file)
            attrs = {}
            if req.scan == 'eos':
                cell = research_bulk.scaled(base, point)
                encoded = research_bulk.encode_cell(cell)
                (case / 'POSCAR').write_bytes(encoded)
                attrs = dict(
                    poscar=encoded.decode()[:4096],
                    volume=float(cell.volume),
                    lengths=list(cell.lattice.abc),
                    structure=hashlib.sha256(encoded).hexdigest(),
                )
                vasp.write_fixed_kpoints(case, fixed, title='SurfaceKit EOS · fixed mesh')
                vasp.write_lsf_script(case, cfg, queue=req.queue, nodes=req.nodes, cores=req.cores)
            elif req.scan == 'encut':
                vasp.write_incar(
                    case, cfg, extra={**extra, 'ENCUT': point}, profile=profile, poscar_path=poscar
                )
            else:
                vasp.write_fixed_kpoints(case, point, title='SurfaceKit KPOINTS convergence')
                vasp.write_lsf_script(case, cfg, queue=req.queue, nodes=req.nodes, cores=req.cores)
            result['cases'].append(
                dict(
                    **attrs,
                    name=name,
                    point=list(point) if isinstance(point, tuple) else point,
                    status='prepared',
                    texts={key: (case / key).read_text(encoding='utf-8') for key in texts},
                )
            )
        # Keep only the individual cases in the published directory.
        for file in INPUTS:
            (directory / file).unlink(missing_ok=True)
        result['texts'] = result['cases'][0]['texts']
    result['fingerprint'] = signature(result)
    return result


def _present(record):
    return {
        k: record.get(k)
        for k in (
            'run',
            'version',
            'profile',
            'status',
            'job_id',
            'created',
            'path',
            'fingerprint',
            'applied',
            'analysis_only',
            'scan',
            'spec',
        )
    }


def _check_inputs(work, record):
    for name in INPUTS:
        f = _inside(work, name)
        if not f.is_file() or digest(f) != record['hashes'][name]:
            raise ValueError(name + ' 自准备后已被修改或移除。请另建算例，不要覆盖原目录。')
    for name in (*OUTPUTS, 'submit_info.json'):
        _inside(work, name)


def _submission(project, work, record, meta, req, group=None):
    def store():
        atomic(meta, group or record)

    from ..workflows.jobs import submit_vasp_workdir

    live = req.action == 'submit'
    if live and not req.approved:
        raise ValueError('正式提交需要单独确认。')
    if req.fingerprint != record['fingerprint']:
        raise ValueError('请先核对该算例的输入摘要。')
    if record['status'] not in ('prepared', 'dry_run'):
        raise ValueError('此算例已有提交记录或待核对的请求，请勿重复提交。')
    if live and (project.config.dry_run or record['simulation_only']):
        raise ValueError('当前为模拟配置，请在服务器配置中关闭 dry_run，再重新准备。')
    if any((work / name).exists() for name in OUTPUTS):
        raise ValueError('目录已有计算输出，无法重复提交。')
    receipt = work / 'submit_info.json'
    if receipt.exists() and json.loads(receipt.read_text()).get('status') != 'dry_run':
        raise ValueError('已有提交回执，请核对作业状态。')
    resources = record['resources']
    queue = resources['queue']
    direct = lsf_queue_layout(queue, resources['cores_per_node']) == 'cores'
    kwargs = dict(
        queue=queue,
        nodes=None if direct else resources['nodes'],
        cores=resources['total_cores'] if direct else None,
    )
    if asdict(resolve_lsf_resources(project.config, **kwargs)) != resources:
        raise ValueError('队列配置已变化，请重新预览。')
    limit = project.config.run_limit_minutes
    limits = re.findall(r'^#BSUB -W (.+)$', (work / 'vasp.lsf').read_text(), re.MULTILINE)
    if limits != ([] if limit is None else [str(limit)]):
        raise ValueError('运行时限已变化，请重新预览并生成输入。')
    if live:
        # Reserve before bsub. A broken SSH connection must never trigger an automatic retry.
        record['status'] = 'submitting'
        store()
    try:
        outcome = submit_vasp_workdir(project, work, refresh_lsf=False, dry_run=not live, **kwargs)
    except (RuntimeError, OSError) as exc:
        if live:
            record['status'] = 'uncertain'
            store()
        raise ValueError('提交未得到正常回执，请先在作业管理中核对。' + str(exc)[:400]) from exc
    record.update(
        status=outcome['status'], job_id=outcome.get('job_id', ''), reason=outcome.get('reason', '')
    )
    if live and record['status'] == 'submitted' and not record.get('job_id'):
        record.update(status='uncertain', reason='未读到作业号，请先在作业管理中核对。')
    store()


def _report(work):
    from ..workflows.results import inspect_vasp_result

    # The classic reader tolerates truncated XML for monitoring progress. Don't
    # promote a partial ionic step to a completed result while VASP is writing.
    xml = work / 'vasprun.xml'
    if xml.is_file():
        with xml.open('rb') as stream:
            stream.seek(max(0, xml.stat().st_size - 4096))
            if b'</modeling>' not in stream.read():
                return dict(
                    converged=False,
                    usable=False,
                    energy=None,
                    energy_source=None,
                    convergence_source='vasprun.xml 尚不完整',
                    structure_source=None,
                )
    return inspect_vasp_result(work)


def _result(work, record):
    from ..workflows.jobs import _run_lsf_command

    result = dict(converged=False, can_apply=False, energy=None, queue_state=None)
    if re.fullmatch(r'\d+', record.get('job_id') or ''):
        query = _run_lsf_command(['bjobs', '-noheader', '-o', 'stat', record['job_id']], timeout=6)
        if query['status'] == 'ok':
            result['queue_state'] = query['output'].strip()
    result['has_output'] = any((work / name).is_file() for name in OUTPUTS)
    if not result['has_output']:
        return result
    report = _report(work)
    result.update(
        {
            k: report[k]
            for k in ('energy', 'energy_source', 'converged', 'convergence_source', 'structure_source')
        }
    )
    if result['energy'] is not None and not math.isfinite(result['energy']):
        result.update(energy=None, converged=False)
        return result
    if record.get('analysis_only'):
        return result
    path = work / 'CONTCAR'
    if record['profile'] in ('bulk_static', 'surface_static', 'adsorption_static'):
        if (
            report['usable']
            and report['converged']
            and not research_bulk.static_structure_matches(work, report)
        ):
            raise ValueError('静态输出与输入结构不符，请核对算例，不能引用为参考能。')
        if (
            report['usable']
            and report['converged']
            and report['atom_count'] == record['atoms']
            and result['queue_state'] in (None, '', 'DONE')
            and record['hashes']['POSCAR'] == record['structure']
            and 'NSW = 0' in record['texts']['INCAR'].splitlines()
        ):
            result['result_digest'] = signature(
                [
                    record['fingerprint'],
                    result['energy'],
                    result['energy_source'],
                    result['convergence_source'],
                ]
            )
            result['can_apply'] = not record.get('applied')
            if record['profile'] == 'surface_static':
                cell = models.read_cell((work / 'POSCAR').read_bytes())[1]
                result['surface'] = models.surface_energy(
                    cell, result['energy'], record.get('bulk'), record['texts']['INCAR'], record['guide']
                )
            elif record['profile'] == 'bulk_static':
                result['reference'] = result['energy'] / record['atoms']
        return result
    if not report['converged'] or report['structure_source'] != 'CONTCAR' or not report['usable']:
        return result
    if not math.isfinite(report['energy']) or path.stat().st_size > files.EDITOR_MAX_BYTES:
        return result
    if result['queue_state'] and result['queue_state'] != 'DONE':
        return result
    source = PoscarDocument((work / 'POSCAR').read_bytes(), 'POSCAR')
    raw = path.read_bytes()
    target = PoscarDocument(raw, 'CONTCAR')

    def species(doc):
        return [doc.symbol(a) for a in doc.ordered()]

    if species(source) != species(target):
        raise ValueError('CONTCAR 的原子数或元素顺序与输入版本不符。')
    result['structure_digest'] = hashlib.sha256(raw).hexdigest()
    result['result_digest'] = signature(
        [
            record['fingerprint'],
            result['structure_digest'],
            result['energy'],
            result['energy_source'],
            result['convergence_source'],
        ]
    )
    result['can_apply'] = not record.get('applied')
    return result


def convergence(points, atoms, tolerance):
    # Never bridge a missing calculation or compare different energy definitions.
    previous = None
    streak = 0
    rows = []
    for point, energy in points:
        if energy is not None and not math.isfinite(energy):
            energy = None
        delta = None if energy is None or previous is None else abs(energy - previous) * 1000 / atoms
        passed = delta is not None and (delta <= tolerance or math.isclose(delta, tolerance, rel_tol=1e-10))
        streak = streak + 1 if passed else 0
        rows.append(
            dict(point=point, energy=energy, delta=delta, passed=passed if delta is not None else None)
        )
        previous = energy
    complete = all(row['energy'] is not None for row in rows)
    return dict(
        rows=rows,
        tolerance=tolerance,
        complete=complete,
        converged=complete and streak >= 2,
        streak=streak,
        recommended=rows[-1 - streak]['point'] if complete and streak >= 2 else None,
    )


def _series(project, work, record, meta, req):
    cases = record['cases']
    eos = record['scan'] == 'eos'
    if req.action == 'apply' and not eos:
        raise ValueError('收敛检查只比较静态能量，不回写结构。')
    for i, case in enumerate(cases, 1):
        if case['name'] != f'point-{i:02d}':
            raise ValueError('测试目录与算例记录不符。')
        _check_inputs(_inside(work, case['name']), case)
    if req.action in ('inspect', 'apply'):
        energies = []
        reports = []
        for case in cases:
            folder = work / case['name']
            if record['scan'] == 'models' and record['profile'] == 'adsorption_relax':
                report = _result(
                    folder, {**case, 'profile': record['profile'], 'fingerprint': record['fingerprint']}
                )
                energies.append((case['point'], report['energy'] if report['can_apply'] else None))
                reports.append(report if report['has_output'] else {})
                continue
            report = _report(folder) if any((folder / k).is_file() for k in OUTPUTS) else {}
            ok = (
                report.get('converged')
                and report.get('usable')
                and report.get('atom_count') == case.get('atoms', record['atoms'])
                and report.get('energy') is not None
                and math.isfinite(report['energy'])
                and (
                    (not eos and record['scan'] != 'models')
                    or research_bulk.static_structure_matches(folder, report)
                )
            )
            energies.append((case['point'], report.get('energy') if ok else None))
            reports.append(report)
        if record['scan'] == 'models':
            series = models.analyze_series(record, energies, req.tolerance or record['tolerance'])
        elif eos:
            values = [e for _, e in energies]
            fit = research_bulk.fit_eos(record, values)
            series = dict(rows=[dict(point=x, energy=e) for x, e in energies], fit=fit)
        else:
            series = convergence(energies, record['atoms'], req.tolerance or record['tolerance'])
        series['has_output'] = any(reports)
        for row, report in zip(series['rows'], reports):
            row.update(
                has_output=bool(report),
                energy_source=report.get('energy_source'),
                convergence_source=report.get('convergence_source'),
                result_digest=report.get('result_digest'),
            )
        if eos and 'v0' in fit:
            series['result_digest'] = signature(
                [record['fingerprint'], series['rows'], round(fit['scale'], 12)]
            )
        return dict(record=record, series=series)
    if req.action in ('simulate', 'submit'):
        if req.fingerprint != record['fingerprint'] or (req.action == 'submit' and not req.approved):
            raise ValueError('请确认本次扫描的输入与提交范围。')
        if any(c['status'] not in ('prepared', 'dry_run') for c in cases):
            raise ValueError('已有提交记录或未确定的回执，禁止重复提交整组。')
        if any((work / c['name'] / k).exists() for c in cases for k in OUTPUTS):
            raise ValueError('已有计算输出，不能重复提交整组。')
        for case in cases:
            for field in ('resources', 'fingerprint', 'simulation_only'):
                case[field] = record[field]
            try:
                _submission(project, work / case['name'], case, meta, req, record)
            finally:
                states = {c['status'] for c in cases}
                record['status'] = next(iter(states)) if len(states) == 1 else 'partial'
                atomic(meta, record)
            if case['status'] not in ('submitted', 'dry_run'):
                break
    return dict(record=record)


def _relaxed_branch(root, records, task, v, record, work, req):
    """Create a new task from exactly the inspected result, retaining the batch input provenance."""
    import uuid

    if (
        record['scan'] != 'models'
        or record['profile'] != 'adsorption_relax'
        or req.fingerprint != record['fingerprint']
        or len(req.choices) != 1
        or req.choices[0] >= len(record['cases'])
    ):
        raise ValueError('请在批量弛豫记录中选择一个已收敛的构型。')
    if req.expected != task['revision']:
        raise ValueError('研究记录已在其他窗口更新，请刷新。')
    idx = req.choices[0]
    case = record['cases'][idx]
    if case['name'] != f'point-{idx + 1:02d}':
        raise ValueError('构型编号不匹配。')
    folder = _inside(work, case['name'])
    _check_inputs(folder, case)
    result = _result(folder, {**case, 'profile': record['profile'], 'fingerprint': record['fingerprint']})
    if not result['can_apply'] or result['result_digest'] != req.result_digest:
        raise ValueError('弛豫结果尚未收敛或已变化，请刷新后重新核对。')
    _structure(root, v)
    path = folder.relative_to(root).as_posix()
    child = dict(
        id=uuid.uuid4().hex,
        parent=task['id'],
        name=case['title'] + ' · 弛豫',
        status='active',
        note='',
        favorite=False,
        revision=1,
        versions=[],
    )
    _snapshot(
        root,
        child,
        source=path + '/CONTCAR',
        digest=result['structure_digest'],
        previous=v,
        event='result',
        origin=dict(id=task['id'], version=v['number']),
    )
    new = child['versions'][0]
    new.update(
        title=child['name'],
        model_kind='adsorption',
        settings=settings_for(record).model_dump(),
        guidance=record['guide'],
        surface_point=None,
        pattern_settings=(
            dict(spec=record['spec'], source_digest=v['digest'])
            if record['spec']['kind'] == 'patterns'
            else None
        ),
        calculation=dict(
            run=req.run,
            job_id=case.get('job_id'),
            profile=record['profile'],
            path=path,
            energy=result['energy'],
            energy_source=result['energy_source'],
            convergence_source=result['convergence_source'],
            mesh=record['mesh'],
            incar=case['texts']['INCAR'],
            fingerprint=record['fingerprint'],
            result_digest=result['result_digest'],
            input_digest=case['hashes']['POSCAR'],
            case=case['name'],
        ),
    )
    if new['settings']['auto']:
        new['settings']['values']['encut'] = record['guide']['suggested']
    child.update(created=new['created'], updated=new['created'])
    records[child['id']] = child
    return child


def _cluster_source(root, records, spec):
    if spec.kind != 'supported' or not spec.cluster or not spec.cluster.source:
        return None
    ref = spec.cluster.source
    task = records.get(ref.task)
    if not task or task['status'] != 'active' or ref.version > len(task['versions']):
        raise ValueError('团簇来源不可用，请重新选择。')
    v = task['versions'][ref.version - 1]
    if v.get('model_kind') != 'cluster' or v['digest'] != ref.digest:
        raise ValueError('团簇来源已变化，请重新选择并预览。')
    return _structure(root, v)[0]


def research_run(root, request):
    req = RunRequest.model_validate(request)
    root = Path(root).resolve()
    directory = _inside(root, '.surfacekit-web/research')
    index = _inside(directory, 'index.json')
    if not index.is_file():
        raise ValueError('未找到研究任务。')
    if req.action in ('model_preview', 'model_save', 'pattern_info', 'pattern_pool', 'pattern_save'):
        if not req.spec:
            raise ValueError('请先设置建模参数。')
        records = _read(index)
        task = records.get(req.target)
        if not task or task['status'] != 'active' or req.version > len(task['versions']):
            raise ValueError('该版本不可用，请刷新任务。')
        v = task['versions'][req.version - 1]
        raw, _ = _structure(root, v)
        if req.action in ('pattern_info', 'pattern_pool', 'pattern_save'):
            if req.spec.kind != 'patterns' or not req.spec.pattern:
                raise ValueError('缺少构型方案。')
            info = models.research_symmetry.inspect(
                raw, req.spec, req.action == 'pattern_pool' or bool(req.spec.pattern.allowed)
            )
            info['fingerprint'] = signature(
                [v['digest'], req.spec.model_dump(), info.get('operation_version')]
            )
            if req.action != 'pattern_save':
                return info
            if info['fingerprint'] != req.model_digest:
                raise ValueError('设置已变化，请重新分析。')
            with _exclusive(directory):
                records = _read(index)
                task = records.get(req.target)
                if not task or task['status'] != 'active' or task['revision'] != req.expected:
                    raise ValueError('研究记录已在其他窗口更新，请刷新。')
                _snapshot(
                    root,
                    task,
                    source=v['path'],
                    digest=v['digest'],
                    previous=v,
                    event='pattern_settings',
                    origin=dict(id=task['id'], version=v['number']),
                )
                new = task['versions'][-1]
                new.update(
                    title=(
                        '对称性方案 · ' + info['group']
                        if req.spec.pattern.mode == 'surface'
                        else '吸附方案'
                    ),
                    pattern_settings=dict(
                        spec=req.spec.model_dump(),
                        source_digest=v['digest'],
                        analysis={
                            k: info[k]
                            for k in (
                                'parent',
                                'group',
                                'orientation',
                                'origin',
                                'fraction',
                                'operations',
                                'operation_version',
                                'selected',
                                'residual',
                            )
                            if k in info
                        },
                    ),
                )
                task.update(revision=task['revision'] + 1, updated=new['created'])
                _commit(index, records)
                return dict(item=task)
        info, raws = models.generate(raw, req.spec, _cluster_source(root, records, req.spec))
        if req.action == 'model_preview':
            info['scenes'] = [models.scene(b) for b in raws]
            return info
        with _exclusive(directory):
            records = _read(index)
            task = records.get(req.target)
            if not task or task['status'] != 'active' or task['revision'] != req.expected:
                raise ValueError('研究记录已在其他窗口更新，请刷新。')
            _structure(root, v)
            _cluster_source(root, records, req.spec)
            saved = models.save_models(root, records, task, v, req, info, raws)
            _commit(index, records)
            return saved
    files.path_for(root, 'workflow.toml')
    project = Project(root)
    cfg = project.config
    meta_dir = _inside(directory, 'runs/' + req.target)
    with _exclusive(directory):
        records = _read(index)
        task = records.get(req.target)
        if not task or req.version > len(task['versions']):
            raise ValueError('研究版本不存在。')
        v = task['versions'][req.version - 1]
        if req.action == 'options':
            runs = []
            for file in meta_dir.glob('*.json'):
                if re.fullmatch('[a-f0-9]{32}', file.stem):
                    runs.append(_present(json.loads(_inside(meta_dir, file.name).read_text())))
            queues = [
                dict(name=name, capacity=n, layout=lsf_queue_layout(name, n))
                for name, n in cfg.queue_cores.items()
                if n > 0
            ]
            return dict(
                profiles={k: name for k, name in PROFILES.items() if _base_profile(k) in cfg.vasp_profiles},
                queues=queues,
                queue=cfg.default_queue,
                nodes=cfg.default_nodes,
                simulation_only=cfg.dry_run,
                runs=sorted(runs, key=lambda r: -r['created']),
            )
        if task['status'] != 'active' and req.action != 'inspect':
            raise ValueError('请先恢复当前研究任务。')
        if req.action in ('cell_info', 'cell_save'):
            raw, _ = _structure(root, v)
            info, converted = research_bulk.analyze(raw, req.symprec)
            if req.action == 'cell_info':
                return info
            if task['revision'] != req.expected:
                raise ValueError('研究记录已在其他窗口更新，请刷新。')
            if info['blocked']:
                raise ValueError(info['blocked'])
            if not req.basis or req.fingerprint != info['cells'][req.basis]['digest']:
                raise ValueError('晶胞或对称性容差已变化，请重新分析。')
            _snapshot(
                root,
                task,
                edited=converted[req.basis],
                previous=v,
                event='cell',
                origin=dict(id=req.target, version=req.version),
            )
            new = task['versions'][-1]
            new.update(
                title='标准原胞' if req.basis == 'primitive' else '常规晶胞',
                cell_info=dict(
                    basis=req.basis,
                    symprec=req.symprec,
                    group=info['space_group_symbol'],
                    source_digest=v['digest'],
                ),
            )
            task.update(revision=task['revision'] + 1, updated=new['created'])
            _commit(index, records)
            return dict(item=task)
        if req.action == 'preview':
            with tempfile.TemporaryDirectory() as tmp:
                return _package(root, cfg, v, req, Path(tmp), False)
        if not req.run:
            raise ValueError('缺少算例编号。')
        relative = f'SurfaceKit/{req.target}/calculations/{req.run}'
        work = _inside(root, relative)
        meta = _inside(meta_dir, req.run + '.json')
        if req.action == 'prepare' and not meta.exists():
            if work.exists():
                raise ValueError('目标目录已存在，请重新预览。')
            meta_dir.mkdir(parents=True, exist_ok=True)
            work.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=work.parent) as temp:
                tmp = Path(temp)
                record = _package(root, cfg, v, req, tmp, True)
                if record['blockers']:
                    raise ValueError(' '.join(record['blockers']))
                if req.fingerprint != record['fingerprint']:
                    raise ValueError('结构、赝势、配置或资源已变化，请重新预览。')
                record.update(
                    path=relative, run=req.run, status='prepared', created=time.time_ns() // 1000000
                )
                for case in record.get('cases', [record]):
                    folder = tmp / case['name'] if 'name' in case else tmp
                    case['hashes'] = {name: digest(folder / name) for name in INPUTS}
                tmp.rename(work)
                atomic(meta, record)
            return dict(record=record)
        if not meta.is_file():
            raise ValueError('未找到算例。')
        record = json.loads(meta.read_text())
        if (
            record['target'] != req.target
            or record['version'] != req.version
            or record['structure'] != v['digest']
            or record['run'] != req.run
        ):
            raise ValueError('该算例与所选研究版本不符。')
        if req.action == 'prepare' and req.fingerprint != record['fingerprint']:
            raise ValueError('该编号已用于其他输入，请重新预览。')
        if req.action == 'case_branch':
            child = _relaxed_branch(root, records, task, v, record, work, req)
            _commit(index, records)
            return dict(item=child)
        event = 'result'
        if record.get('cases'):
            response = _series(project, work, record, meta, req)
            if req.action != 'apply':
                return response
            series = response['series']
            fit = series['fit']
            event = 'eos'
            result = dict(
                can_apply=bool(series.get('result_digest')) and not record.get('applied'),
                result_digest=series.get('result_digest'),
                energy=fit.get('e0'),
                energy_source='Birch–Murnaghan 拟合值',
                convergence_source='逐点检查',
            )
        else:
            _check_inputs(work, record)
            if req.action in ('simulate', 'submit'):
                _submission(project, work, record, meta, req)
            if req.action not in ('inspect', 'apply'):
                return dict(record=record)
            result = _result(work, record)
            if req.action == 'inspect':
                return dict(record=record, result=result)
            if record['profile'] in ('bulk_static', 'surface_static'):
                event = 'reference' if record['profile'] == 'bulk_static' else 'surface_point'
            elif record['profile'] == 'adsorption_static':
                event = 'adsorption_point'
        if req.expected != task['revision']:
            raise ValueError('研究记录已在其他窗口更新，请刷新。')
        if not result['can_apply'] or req.result_digest != result['result_digest']:
            raise ValueError('结果尚不可用或已改变，请重新核对计算结果。')
        if any(item.get('calculation', {}).get('run') == req.run for item in task['versions']):
            raise ValueError('此结果已经写入版本历史。')
        if event == 'eos':
            raw, _ = _structure(root, v)
            _, base = research_bulk.read_cell(raw)
            payload = dict(edited=research_bulk.encode_cell(research_bulk.scaled(base, fit['scale'])))
        elif event in ('reference', 'surface_point', 'adsorption_point'):
            payload = dict(edited=_structure(root, v)[0])
        else:
            payload = dict(source=relative + '/CONTCAR', digest=result['structure_digest'])
        _snapshot(
            root, task, **payload, previous=v, event=event, origin=dict(id=req.target, version=req.version)
        )
        new = task['versions'][-1]
        new['guidance'] = record['guide']
        new['settings'] = settings_for(record).model_dump()
        if new['settings']['auto']:
            new['settings']['values']['encut'] = record['guide']['suggested']
        new['title'] = PROFILES[record['profile']] + ' · CONTCAR'
        new['calculation'] = dict(
            run=req.run,
            job_id=record.get('job_id'),
            path=relative,
            profile=record['profile'],
            energy=result['energy'],
            energy_source=result['energy_source'],
            convergence_source=result['convergence_source'],
            fingerprint=record['fingerprint'],
            result_digest=result['result_digest'],
            mesh=record['mesh'],
            incar=record['texts']['INCAR'],
        )
        if event == 'eos':
            new['title'] = 'EOS 拟合晶胞 · 待静态验证'
            new['calculation']['fit'] = {k: x for k, x in fit.items() if k != 'curve'}
            new['calculation']['points'] = [
                dict(**row, volume=c['volume'], job_id=c.get('job_id'))
                for row, c in zip(series['rows'], record['cases'])
            ]
        elif event == 'adsorption_point':
            new.update(title='吸附静态能量', model_kind='adsorption', surface_point=None)
        elif event == 'surface_point':
            new['title'] = '表面静态能量'
            new['surface_point'] = dict(
                **result['surface'],
                structure=v['digest'],
                path=relative,
                run=req.run,
                energy=result['energy'],
                incar=record['texts']['INCAR'],
                mesh=record['mesh'],
                potcar=[r['sha256'] for r in record['guide']['rows']],
            )
        elif event == 'reference':
            new['title'] = '体相静态参考能'
            new['reference'] = dict(
                composition=models.composition(models.read_cell(payload['edited'])[1]),
                task=req.target,
                version=req.version,
                formula=v['formula'],
                atoms=v['atoms'],
                energy=result['energy'],
                per_atom=result['reference'],
                run=req.run,
                path=relative,
                structure=v['digest'],
                fingerprint=record['fingerprint'],
                mesh=record['mesh'],
                incar=record['texts']['INCAR'],
                potcar=[r['sha256'] for r in record['guide']['rows']],
            )
        task.update(revision=task['revision'] + 1, updated=new['created'])
        _commit(index, records)
        record['applied'] = new['number']
        atomic(meta, record)
        return dict(item=task, record=record)
