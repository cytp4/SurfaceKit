"""Synthetic, memory-only examples. No project files or scheduler access."""

from __future__ import annotations

import math
from .analysis_center import _catalog, _compare, _scan
from .research_runs import signature
from ..workflows.results import EV_A2_TO_J_M2


def examples(req):
    if req.action in ('phase_catalog', 'phase'):
        return phase_examples(req)
    rows = []
    batches = {}

    def add(n, kind, title, values, energies, formula='Ag16P', atoms=17, **extras):
        run = f'{n:032x}'
        task = f'{100 + n:032x}'
        scan = kind if kind in ('single', 'encut', 'kpoints', 'eos') else 'models'
        cases = []
        for i, (value, energy) in enumerate(zip(values, energies)):
            if kind == 'layers':
                atoms = 4 * value
                formula = f'Ag{atoms}'
            name = title if kind == 'single' else title + ' / ' + str(value)
            mesh = value if kind == 'kpoints' else [6, 6, 1] if atoms >= 16 else [7, 7, 7]
            encut = str(value) if kind == 'encut' else '450'
            volume = 68 * value**3 if kind == 'eos' else None
            key = dict(task=task, run=run, index=i, token=signature([task, run, i]))
            label = str(value) if kind in ('sites', 'patterns') else ''
            criteria = {'组成': formula, 'ENCUT': encut, '计算类型': '弛豫' if kind == 'single' else '静态'}
            row = dict(
                key=key,
                task=title,
                version=2 if n < 5 else 1,
                project='P–Ag 表面研究' if atoms >= 16 else 'Ag 体相',
                project_id='surface' if atoms >= 16 else 'bulk',
                formula=formula,
                atoms=atoms,
                label=label,
                kind=kind if scan == 'models' else None,
                scan=scan,
                points=len(values),
                path='示例 / ' + name,
                profile='吸附结构弛豫' if kind == 'single' else '静态单点',
                point=value,
                volume=volume,
                state='ended',
                result_state='converged' if kind == 'single' else 'completed',
                reason='',
                created=0,
                energy=energy,
                encut=encut,
                mesh=mesh,
                energy_source='演示数据',
                convergence_source='演示数据',
                module='示例环境',
                criteria=criteria,
                history=[
                    [j, energy + (0.8 + n * 0.18) * (math.exp(-j / 3) - math.exp(-18 / 3))]
                    for j in range(1, 19)
                ]
                if kind == 'single'
                else [],
                incar='ENCUT = ' + encut + '\nISPIN = 2',
                kpoints=' × '.join(map(str, mesh)),
            )
            rows.append(row)
            cases.append(dict(point=value, volume=volume, area=57.8, atoms=atoms))
        batches[run] = dict(
            scan=scan, spec=dict(kind=kind), cases=cases, atoms=atoms, tolerance=10, **extras
        )

    for n, (site, e) in enumerate(
        zip(('FCC 空心位', 'HCP 空心位', '桥位', '顶位'), (-52.38164, -52.34719, -52.28698, -52.16582)), 1
    ):
        add(n, 'single', 'P / Ag(111) · ' + site, [site], [e])
    add(
        5,
        'encut',
        'Ag 体相 · 截断能',
        [300, 350, 400, 450, 500, 550],
        [-11.121, -11.241, -11.317, -11.345, -11.348, -11.349],
        'Ag4',
        4,
    )
    add(
        6,
        'kpoints',
        'Ag 体相 · K 点网格',
        [[n, n, n] for n in (3, 5, 7, 9, 11)],
        [-11.12, -11.299, -11.343, -11.346, -11.348],
        'Ag4',
        4,
    )
    add(
        7,
        'sites',
        'P / Ag(111) · 位点初筛',
        ['FCC', 'HCP', 'Bridge', 'Top'],
        [-52.21, -52.19, -52.133, -51.94],
        clean=dict(energy=-46.1, path='示例 / 清洁 Ag(111)'),
        chemical=-4.8,
        chemical_source='示例 P 参考能',
    )
    add(
        8,
        'vacuum',
        'Ag(111) · 真空厚度',
        [10, 12, 14, 16, 18],
        [-46.0, -46.08, -46.095, -46.099, -46.1],
        'Ag16',
        16,
    )
    layers = [4, 5, 6, 7, 8]
    add(
        10,
        'layers',
        'Ag(111) · 层数',
        layers,
        [
            -2.8 * 4 * n + gamma * 2 * 57.8 / EV_A2_TO_J_M2
            for n, gamma in zip(layers, [1.12, 1.05, 1.03, 1.023, 1.021])
        ],
        bulk=dict(run='示例 Ag 体相', per_atom=-2.8),
    )
    scales = [0.94, 0.96, 0.98, 1, 1.02, 1.04, 1.06]
    add(
        9,
        'eos',
        'Ag 体相 · 晶格扫描',
        scales,
        [-11.35 + 22 * (s**3 - 1.012) ** 2 for s in scales],
        'Ag4',
        4,
        base_volume=68,
        base_lengths=[4.08] * 3,
    )
    if req.action == 'catalog':
        return dict(rows=_catalog(rows), warning='', errors=[], demo=True)
    chosen = [next((r for r in rows if r['key'] == k.model_dump()), None) for k in req.selection]
    if not chosen or None in chosen or len(set(k.token for k in req.selection)) != len(chosen):
        raise ValueError('请重新选择示例。')
    if req.action == 'compare':
        if any(r['scan'] != 'single' and r['kind'] != 'sites' for r in chosen):
            raise ValueError('参数扫描请使用扫描分析。')
        return dict(**_compare(chosen), demo=True)
    run = req.selection[0].run
    if chosen != [r for r in rows if r['key']['run'] == run]:
        raise ValueError('请选择完整的一组示例。')
    return dict(**_scan(batches[run], chosen, req.tolerance), demo=True)


def phase_examples(req):
    """Synthetic energies chosen to give three easy-to-check crossings."""
    from . import phase_analysis as phase

    rows = []
    for i, (label, n, e) in enumerate(
        [
            ('清洁 Ag(111)', 0, -46.1),
            ('P 单质参考', -1, -19.2),
            ('FCC 空心位', 1, -52.4),
            ('桥位', 1, -52.08),
            ('双原子构型', 2, -58.05),
            ('四原子构型', 4, -68.25),
        ]
    ):
        bulk = n == -1
        comp = {'P': 4} if bulk else {'Ag': 16, **({'P': n} if n else {})}
        symbols = [s for s, count in comp.items() for _ in range(count)]
        key = dict(task=f'{200 + i:032x}', run=f'{300 + i:032x}', index=0, token=signature(['phase', i]))
        rows.append(
            dict(
                key=key,
                project='P–Ag 示例',
                task=label,
                version=1,
                label='',
                scan='single',
                state='ended',
                result_state='completed',
                energy=e,
                atoms=len(symbols),
                profile='体相静态能量' if bulk else '表面静态能量',
                formula=''.join(k + (str(v) if v > 1 else '') for k, v in comp.items()),
                path='示例 / ' + label,
                energy_source='演示数据',
                convergence_source='演示数据',
                history=[],
                module='示例环境',
                encut='450',
                mesh=[7, 7, 7] if bulk else [6, 6, 1],
                incar='ENCUT = 450\nNSW = 0',
                kpoints='示例网格',
                criteria={
                    '元素组成': comp,
                    'INCAR': {'ENCUT': '450', 'NSW': '0'},
                    '计算环境': '示例',
                    '固定自由度': [[True] * 3 for _ in symbols],
                    '晶胞': '示例',
                    'KPOINTS': '示例',
                },
                phase_input=dict(
                    area=29.1,
                    role='bulk' if bulk else 'surface',
                    symbols=symbols,
                    pots={s: '示例 ' + s for s in comp},
                ),
            )
        )
    if req.action == 'phase_catalog':
        return dict(rows=phase.catalog(_catalog(rows)), demo=True, errors=[], warning='')
    chosen = [next((r for r in rows if r['key'] == k.model_dump()), None) for k in req.selection]
    if None in chosen or len({k.token for k in req.selection}) != len(chosen):
        raise ValueError('请重新选择不重复的示例。')
    return dict(**phase.calculate(chosen, req.phase_input), demo=True)
