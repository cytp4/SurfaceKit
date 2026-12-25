import type { JobStatus } from './jobStatus';
export type Key = { task: string; run: string; index: number; token: string };
export type Entry = JobStatus & {
  key: Key;
  project: string;
  project_id: string;
  task: string;
  formula: string;
  version: number;
  profile: string;
  scan: string;
  kind?: string;
  label: string;
  points: number;
  scheduler?: string | null;
  created: number;
  job_id: string;
  path: string;
};
export type Point = number | number[] | string;
export type Result = {
  key: Key;
  task: string;
  label?: string;
  title?: string;
  formula: string;
  version: number;
  profile: string;
  path: string;
  atoms: number;
  job_id?: string;
  energy: number | null;
  history: number[][];
  point?: Point;
  mesh: number[];
  encut?: string;
  structure?: string;
  result_structure?: string;
  potcar?: string;
  fingerprint?: string;
  incar: string;
  kpoints: string;
  module: string;
  reason?: string;
  warning?: string;
  energy_source?: string;
  convergence_source?: string;
  volume?: number;
  force?: number;
  relative?: number;
  adsorption?: number;
  gamma?: number;
  delta?: number;
  passed?: boolean;
  reference?: string;
  surface_note?: string;
};
export type Report = {
  kind: string;
  rows: Result[];
  demo?: boolean;
  warning?: string;
  notes?: string[];
  converged?: boolean;
  complete?: boolean;
  tolerance?: number;
  default_tolerance?: number;
  recommended?: Point;
  fit?: { message?: string; curve?: number[][]; v0?: number; e0?: number; b0?: number; rmse?: number };
  adsorption?: { clean: number; source: string; chemical: number; path: string };
  bulk?: { per_atom: number; run: string };
};
export const titles: Record<string, string> = {
  compare: '构型对比',
  encut: 'ENCUT 收敛',
  kpoints: 'KPOINTS 收敛',
  layers: '表面层数',
  vacuum: '真空厚度',
  eos: '晶格扫描与 EOS',
  sites: '吸附位点',
  patterns: '吸附构型',
};
export const point = (v?: Point) => (Array.isArray(v) ? v.join('×') : String(v ?? '—'));
export const fmt = (v?: number | null, d = 5) => (v == null ? '—' : v.toFixed(d));
export const valid = (r: Result): r is Result & { energy: number } => !r.reason && r.energy != null;
export const name = (r: Result, kind: string) =>
  kind === 'compare' ? (r.label ? r.task + ' · ' + r.label : r.task) : r.label || point(r.point);
export const unitOf = (kind: string) => (['layers', 'vacuum'].includes(kind) ? 'mJ/m²' : 'meV/atom');
export const recordUrl = (space: string, k: Key) =>
  '/?' + new URLSearchParams({ space, node: k.task, run: k.run, point: String(k.index) });
export const relative = (r: Result, ref: Result | undefined, atom: boolean) =>
  valid(r) && ref && valid(ref) ? ((r.energy - ref.energy) * 1000) / (atom ? r.atoms : 1) : undefined;
export const save = (data: string, filename: string, type: string) => {
  const link = document.createElement('a');
  link.href = URL.createObjectURL(new Blob([data], { type }));
  link.download = filename;
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 5000);
};
export function csv(report: Report, space: string, ref?: Result) {
  const header = [
    '数据来源',
    '工作目录',
    '分析',
    '任务',
    '版本',
    '构型 / 测试点',
    '化学式',
    '原子数',
    'E0 (eV)',
    'E0/atom (eV)',
    '相对能 (meV)',
    '相对能基准目录',
    '吸附能 (eV)',
    '双面平均表面能 (J/m²)',
    '体积 (Å³)',
    '相邻差 (' + unitOf(report.kind) + ')',
    '阈值 (' + unitOf(report.kind) + ')',
    '推荐点',
    '最大原子力 (eV/Å)',
    'ENCUT (eV)',
    'KPOINTS',
    'VASP',
    '能量来源',
    '收敛依据',
    '核验结果',
    '提示',
    '作业号',
    '原任务 ID',
    '算例 ID',
    '计算目录',
    '输入结构 SHA-256',
    '输出结构 SHA-256',
    'POTCAR SHA-256',
    '输入摘要',
    '参考态',
    'INCAR',
    'KPOINTS 文件',
    '相对能 (meV/atom)',
    '测试点原值',
    'EOS 平衡体积 (Å³)',
    'EOS 平衡能量 (eV)',
    'EOS 体模量 (GPa)',
    'EOS 拟合误差 (meV/atom)',
    '近期离子步与 E0 (eV)',
    '原始阈值',
    '扫描收敛',
    '计算类型',
  ];
  const lines = report.rows.map((r) => [
    report.demo ? '演示数据' : '服务器计算记录',
    space,
    titles[report.kind],
    r.task,
    r.version,
    name(r, report.kind),
    r.formula,
    r.atoms,
    r.energy,
    r.energy == null ? '' : r.energy / r.atoms,
    relative(r, ref, false),
    ref?.path,
    r.adsorption,
    r.gamma,
    r.volume,
    r.delta,
    report.tolerance,
    report.recommended == null ? '' : point(report.recommended),
    r.force,
    r.encut,
    point(r.mesh),
    r.module,
    r.energy_source,
    r.convergence_source,
    r.reason || '通过',
    [r.warning, r.surface_note, report.warning, ...(report.notes || [])].filter(Boolean).join(' · '),
    r.job_id,
    r.key.task,
    r.key.run,
    r.path,
    r.structure,
    r.result_structure,
    r.potcar,
    r.fingerprint,
    JSON.stringify(report.adsorption || report.bulk || r.reference),
    r.incar,
    r.kpoints,
    relative(r, ref, true),
    r.point == null ? '' : point(r.point),
    report.fit?.v0,
    report.fit?.e0,
    report.fit?.b0,
    report.fit?.rmse,
    r.history.length ? JSON.stringify(r.history) : '',
    report.default_tolerance,
    report.converged == null ? '' : report.converged ? '是' : '否',
    r.profile,
  ]);
  return csvRows([header, ...lines]);
}

export function csvRows(rows: unknown[][]) {
  function field(x: unknown) {
    let v = String(x ?? '');
    if (typeof x === 'string' && /^\s*[=+@-]/.test(v)) v = "'" + v;
    return '"' + v.replaceAll('"', '""') + '"';
  }
  return '\uFEFF' + rows.map((row) => row.map(field).join(',')).join('\r\n');
}
