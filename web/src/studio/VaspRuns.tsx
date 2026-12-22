import { useEffect, useRef, useState } from 'react';
import { Alert, App, Modal, Spin } from 'antd';
import {
  CloudServerOutlined,
  ExperimentOutlined,
  ReloadOutlined,
  HistoryOutlined,
  PlusOutlined,
  CheckCircleOutlined,
} from '@ant-design/icons';
import { api } from '../api';
import { analysisLink } from './StudyFlow';
import type { Entry } from './analysisData';
import type { Item } from './Research';
import { defaults, Threshold } from './Threshold';
import './runs.css';
import { tools, type Batch, type Tool } from './SurfaceLab';
import { EosChart, type BulkStart, type Fit } from './Bulk';

const scans = {
  models: '批量构型计算',
  single: '单次计算',
  encut: 'ENCUT 收敛',
  kpoints: 'KPOINTS 收敛',
  eos: '晶格扫描与 EOS',
};
type Scan = keyof typeof scans;
type Point = number | number[];
type Summary = {
  analysis_only?: boolean;
  spec?: { kind: Tool };
  run: string;
  created: number;
  profile: string;
  version: number;
  status: string;
  scan: Scan;
  path: string;
  fingerprint: string;
  job_id?: string;
  applied?: number;
};
type Options = {
  profiles: Record<string, string>;
  queues: { name: string; layout: string; capacity: number }[];
  queue: string;
  nodes: number;
  simulation_only: boolean;
  runs: Summary[];
};
type Package = Summary & {
  bulk?: unknown;
  chemical?: number;
  chemical_source?: string;
  formula: string;
  atoms: number;
  module: string;
  texts: Record<string, string>;
  poscar: string;
  mesh: number[];
  axis?: string;
  spacing?: number;
  resources: { queue: string; nodes: number; total_cores: number; ptile: number };
  simulation_only: boolean;
  guide: { rows: { source: string; enmax: number; element: string; sha256: string }[]; suggested?: number };
  warnings: string[];
  blockers: string[];
  reason?: string;
  tolerance?: number;
  cases?: {
    title?: string;
    formula?: string;
    poscar?: string;
    volume?: number;
    lengths?: number[];
    point: Point;
    name: string;
    texts: Record<string, string>;
    job_id?: string;
    status: string;
  }[];
};
type Series = {
  fit?: Fit;
  result_digest?: string;
  has_output: boolean;
  rows: {
    has_output: boolean;
    result_digest?: string;
    energy_source?: string;
    convergence_source?: string;
    point: Point;
    energy: number | null;
    gamma?: number;
    relative?: number;
    adsorption?: number;
    delta: number | null;
    passed: boolean | null;
  }[];
  tolerance: number;
  complete: boolean;
  converged: boolean;
  recommended: Point | null;
  streak: number;
};
type Result = {
  surface?: { reason?: string; gamma?: number };
  reference?: number;
  has_output: boolean;
  converged: boolean;
  energy: number | null;
  queue_state?: string;
  energy_source?: string;
  structure_source?: string;
  convergence_source?: string;
  can_apply: boolean;
  result_digest?: string;
};
const states: Record<string, string> = {
  prepared: '已准备',
  dry_run: '已模拟 · 未提交',
  submitted: '已提交 LSF',
  submitting: '提交中 · 请核对',
  uncertain: '回执待核对',
  partial: '部分提交 · 请核对',
};
const pointName = (p: Point, eos = false) =>
  Array.isArray(p) ? p.join(' × ') : eos ? '× ' + p : p + ' eV';
const positive = (n: number) => Number.isFinite(n) && n > 0;

function InputFiles({ data, start }: { data: Package; start: number }) {
  const [file, select] = useState('INCAR'),
    [index, show] = useState(data.cases?.[start] ? start : 0);
  const which = data.cases?.[index];
  const text =
    file === 'POTCAR'
      ? data.guide.rows
          .map((r) => r.element + '   ENMAX = ' + r.enmax + ' eV\n' + r.source + '\nSHA-256  ' + r.sha256)
          .join('\n\n') || '未读取到赝势。'
      : file === 'POSCAR'
        ? which?.poscar || data.poscar
        : (which || data).texts[file];
  return (
    <div className="inputs-view">
      <div className="run-tabs">
        {['INCAR', 'KPOINTS', 'POTCAR', 'POSCAR', 'vasp.lsf'].map((f) => (
          <button key={f} onClick={() => select(f)} aria-pressed={file === f}>
            {f}
          </button>
        ))}
        {data.cases && (
          <select aria-label="查看测试点" value={index} onChange={(e) => show(+e.target.value)}>
            {data.cases.map((c, i) => (
              <option key={i} value={i}>
                {c.title || pointName(c.point, data.scan === 'eos')}
              </option>
            ))}
          </select>
        )}
      </div>
      <pre>{text}</pre>
      {file === 'POSCAR' && text.length >= 4096 && (
        <small>仅预览前 4096 个字符，生成时保留完整结构。</small>
      )}
      {file === 'POTCAR' && <small>仅显示赝势来源和摘要，原文件留在服务器。</small>}
    </div>
  );
}

export function VaspRuns({
  startAt,
  linkedRun,
  linkedIndex,
  batch,
  space,
  item,
  group,
  root,
  dirty,
  applied,
  suggest,
  created,
  close,
}: {
  space: string;
  item: Item;
  group: number;
  startAt: BulkStart;
  linkedRun: string;
  linkedIndex: number;
  batch?: Batch;
  root: string;
  dirty: boolean;
  applied: (v: Item) => void;
  suggest: (value: { encut: number; memo: string }) => void;
  created: (items: Item[]) => void;
  close: () => void;
}) {
  const { modal } = App.useApp();
  const offline = space === 'offline';
  const [options, setup] = useState<Options>();
  const [number, choose] = useState(batch?.version ?? item.versions.length);
  const version = item.versions[number - 1];
  const [profile, method] = useState(
    batch?.relax
      ? 'adsorption_relax'
      : startAt === 'adsorption'
        ? 'adsorption_static'
        : startAt === 'surface'
          ? 'surface_static'
          : startAt === 'static' || startAt === 'eos'
            ? 'bulk_static'
            : startAt === 'relax'
              ? 'bulk_relax_isif3'
              : group === 5 && version.model_kind
                ? version.model_kind + '_relax'
                : ['', 'bulk_relax_isif2', 'surface_relax', 'adsorption_relax', '', 'cluster_relax'][
                    group
                  ] ||
                  (version.model_kind
                    ? version.model_kind + '_relax'
                    : version.template === 'pag111'
                      ? 'adsorption_relax'
                      : version.template === 'ag111' || version.sample === 'slab'
                        ? 'surface_relax'
                        : 'bulk_relax_isif2'),
  );
  const [queue, pick] = useState(''),
    [amount, allocate] = useState(1);
  const [scan, mode] = useState<Scan>(
    batch
      ? 'models'
      : startAt === 'encut' || startAt === 'kpoints' || startAt === 'eos'
        ? startAt
        : 'single',
  );
  const [limits, limit] = useState(version.settings?.thresholds || defaults);
  const [scales, setScales] = useState('0.94, 0.96, 0.98, 1, 1.02, 1.04, 1.06');
  const [cuts, cut] = useState(''),
    [meshes, mesh] = useState('');
  const [data, display] = useState<Package>(),
    [history, browse] = useState(startAt === 'history');
  const [result, setResult] = useState<Result>(),
    [series, setSeries] = useState<Series>(),
    [tolerance, adjust] = useState(10);
  const [busy, load] = useState(false),
    [error, fail] = useState(''),
    [nonce, reset] = useState(0);
  const [nextId, identify] = useState('');
  const endpoint = '/studio/' + space + '/runs';
  const current = options?.queues.find((q) => q.name === queue);
  const direct = current?.layout === 'cores';
  const start = version.settings?.values.encut || version.guidance?.suggested || 400;
  const suggested = [start, start + 50, start + 100].join(', ');
  const grid =
    profile.includes('surface') || profile.includes('adsorption')
      ? '3x3x1, 5x5x1, 7x7x1'
      : '3x3x3, 5x5x5, 7x7x7';
  const adsorptionBatch = data?.spec?.kind === 'patterns' || data?.spec?.kind === 'sites';
  const relaxing = data?.profile === 'adsorption_relax' && adsorptionBatch;
  const invalid = dirty || item.status !== 'active';
  const clear = () => {
    display(undefined);
    setResult(undefined);
    setSeries(undefined);
    fail('');
  };
  useEffect(() => {
    let active = true;
    load(true);
    fail('');
    api(endpoint, { action: 'options', target: item.id, version: number })
      .then((o: Options) => {
        if (!active) return;
        setup(o);
        if (!o.queues.some((q) => q.name === o.queue)) fail('请在经典版配置中核对默认队列和每节点核心数。');
        if (!o.profiles[profile]) {
          if (profile === 'adsorption_static') {
            setup(undefined);
            fail('服务器尚未提供吸附静态计算，请在运行环境中安装或修复新版工作模块。');
            return;
          }
          method(Object.keys(o.profiles)[0] || '');
        }
        pick(o.queue);
        const def = o.queues.find((q) => q.name === o.queue);
        allocate(def?.layout === 'cores' ? def.capacity : o.nodes);
      })
      .catch((e) => {
        if (active) fail(e.message);
      })
      .finally(() => {
        if (active) load(false);
      });
    return () => {
      active = false;
    };
  }, [nonce]);
  const followed = useRef(false);
  useEffect(() => {
    if (!options || busy || !linkedRun || followed.current) return;
    followed.current = true;
    const target = options.runs.find((r) => r.run === linkedRun);
    if (target) void run('inspect', target);
    else fail('该计算记录不可用，请核对来源。');
  }, [options, busy, linkedRun]);
  function fields() {
    const common = { profile, queue, ...(direct ? { cores: amount } : { nodes: amount }), scan };
    if (!positive(amount)) throw Error('请填写资源数量。');
    if (scan === 'models') {
      if (!batch) throw Error('请先选择构型。');
      const { relax, ...selection } = batch;
      return { ...common, ...selection, profile: relax ? 'adsorption_relax' : 'surface_static' };
    }
    if (scan === 'single') return common;
    if (scan === 'eos') {
      const values = scales
        .trim()
        .split(/[,，;；\s]+/)
        .filter(Boolean)
        .map(Number);
      if (
        values.length < 5 ||
        values.length > 24 ||
        values.some((v, i) => !positive(v) || (i > 0 && v <= values[i - 1]))
      )
        throw Error('请输入 5 至 24 个严格递增的正数倍率。');
      return { ...common, scales: values };
    }
    const tolerance = limits[scan];
    if (!positive(tolerance)) throw Error('收敛标准必须为正数。');
    const parse = (s: string) =>
      s
        .trim()
        .split(/[,，;；\s]+/)
        .filter(Boolean);
    const check = (s: string) => {
      if (!/^[1-9]\d*$/.test(s) || !Number.isSafeInteger(+s)) throw Error('测试点必须是正整数。');
      return Number(s);
    };
    if (scan === 'encut')
      return { ...common, tolerance, cutoffs: parse(cuts.trim() || suggested).map(check) };
    return {
      ...common,
      tolerance,
      meshes: parse((meshes.trim() || grid).replace(/\s*[xX×*]\s*/g, 'x')).map((s) => {
        const tuple = s.split('x').map(check);
        if (tuple.length !== 3) throw Error('每个网格请填写三个正整数，例如 3×3×1。');
        return tuple;
      }),
    };
  }
  async function run(action: string, chosen?: Summary, threshold?: number) {
    if (busy) return;
    load(true);
    fail('');
    try {
      if (action === 'preview') clear();
      document.querySelector('.calc-work .run-main')?.scrollTo(0, 0);
      const payload: any = { target: item.id, version: chosen?.version || number, action };
      if (action === 'preview' || action === 'prepare') Object.assign(payload, fields());
      if (action === 'prepare') {
        payload.run = nextId;
        payload.fingerprint = data!.fingerprint;
      }
      if (chosen) {
        payload.run = chosen.run;
        payload.fingerprint = chosen.fingerprint;
      }
      if (action === 'submit') payload.approved = true;
      if (action === 'apply') {
        payload.expected = item.revision;
        payload.result_digest = result?.result_digest ?? series?.result_digest;
      }
      if (threshold !== undefined) {
        if (!positive(threshold)) throw Error('请输入正数阈值。');
        payload.tolerance = threshold;
      }
      const r = await api(endpoint, payload);
      if (action === 'preview') {
        display(r);
        identify(crypto.randomUUID().replaceAll('-', ''));
        return;
      }
      if (action === 'apply') {
        applied(r.item);
        close();
        return;
      }
      const stored: Package = r.record;
      display(stored);
      browse(true);
      setResult(r.result);
      setSeries(r.series);
      adjust(r.series?.tolerance ?? stored.tolerance ?? 10);
      setup(
        (prev) =>
          prev && {
            ...prev,
            runs: [stored, ...prev.runs.filter((x) => x.run !== stored.run)].sort(
              (a, b) => b.created - a.created,
            ),
          },
      );
    } catch (e) {
      if (action === 'submit' || action === 'simulate' || action === 'inspect') clear();
      fail((e as Error).message);
    } finally {
      load(false);
    }
  }
  const [links, setLinks] = useState<Record<string, string>>({});
  async function branchResult(index: number, hash: string) {
    if (!data || busy || invalid) return;
    load(true);
    fail('');
    const popup = window.open('about:blank', '_blank');
    if (popup) {
      popup.opener = null;
      popup.document.body.textContent = '正在核对弛豫结果…';
    }
    try {
      const { item: child } = await api(endpoint, {
        action: 'case_branch',
        target: item.id,
        version: data.version,
        expected: item.revision,
        run: data.run,
        fingerprint: data.fingerprint,
        choices: [index],
        result_digest: hash,
      });
      const url = '/?space=' + encodeURIComponent(space) + '&node=' + child.id;
      created([child]);
      setLinks((prev) => ({ ...prev, [data.run + index]: url }));
      popup?.location.replace(url);
    } catch (e) {
      popup?.close();
      fail((e as Error).message);
    } finally {
      load(false);
    }
  }
  async function useCutoff(data: Package, series: Series) {
    if (busy || invalid || offline || !data.cases || typeof series.recommended !== 'number') return;
    load(true);
    fail('');
    try {
      const analysis = '/studio/' + space + '/analysis';
      const catalog = await api(analysis, { action: 'catalog', task_filter: item.id });
      const points: Entry[] = catalog.rows.filter(
        (r: Entry) => r.key.task === item.id && r.key.run === data.run && r.version === data.version,
      );
      if (points.length !== data.cases.length) throw Error('扫描记录不完整，请刷新结果。');
      const report = await api(analysis, {
        action: 'scan',
        selection: points.map((r) => r.key),
        tolerance: series.tolerance,
      });
      if (
        !report.complete ||
        !report.converged ||
        report.recommended !== series.recommended ||
        report.rows.some(
          (r: { energy: number; fingerprint: string }, i: number) =>
            r.energy !== series.rows[i]?.energy || r.fingerprint !== data.fingerprint,
        )
      ) {
        throw Error('输入或结果已变化，或仍有测试点未通过核验，请先刷新结果。');
      }
      suggest({
        encut: series.recommended,
        memo:
          'ENCUT 收敛建议 ' +
          series.recommended +
          ' eV · ' +
          series.tolerance +
          ' meV/atom · V' +
          data.version +
          ' · ' +
          data.path,
      });
    } catch (e) {
      fail(e instanceof Error ? e.message : String(e));
    } finally {
      load(false);
    }
  }
  function confirm(live: boolean) {
    if (!data) return;
    const count = data.cases?.length || 1;
    modal.confirm({
      title: live
        ? '正式提交到 LSF？'
        : data.scan === 'eos'
          ? '保存拟合晶胞为新版本？'
          : data.profile === 'adsorption_static'
            ? '保存吸附静态结果？'
            : result?.surface
              ? '保存表面静态结果？'
              : result?.reference != null
                ? '保存体相静态参考能？'
                : '将 CONTCAR 保存为新版本？',
      okText: live ? '确认正式提交' : '确认新增版本',
      cancelText: '取消',
      content: live ? (
        <>
          <p>
            V{data.version} · {data.formula} · {data.resources.queue}
          </p>
          <p>
            共 {count} 个作业，每个 {data.resources.total_cores} 核。将实际占用计算资源。
          </p>
          <code>{data.path}</code>
        </>
      ) : data.scan === 'eos' ? (
        <p>
          根据 V{data.version} 的拟合倍率 {series?.fit?.scale.toFixed(6)}{' '}
          生成晶胞，保留已有版本。请再进行体相静态计算。
        </p>
      ) : result?.reference != null ? (
        <p>
          保留 V{data.version} 的原结构和参数，将 {result.reference.toFixed(7)} eV/atom 记录为{' '}
          {data.formula} 的体相参考能。
        </p>
      ) : (
        <p>
          来源为 V{data.version}，E₀ = {result?.energy}{' '}
          eV。新增版本将继承该次输入的参数，所有已保存版本保留。
        </p>
      ),
      onOk: () => run(live ? 'submit' : 'apply', data),
    });
  }
  const ready =
    data &&
    !data.applied &&
    !result?.has_output &&
    !series?.has_output &&
    ['prepared', 'dry_run'].includes(data.status);
  return (
    <Modal
      open
      centered
      width={1040}
      title={'VASP 计算 · ' + item.name}
      onCancel={() => !busy && close()}
      footer={null}
      maskClosable={false}
    >
      <div className="calc-work">
        <div className="calc-side">
          <div className="tabs-r">
            <button
              disabled={busy}
              className={!history ? 'sel' : ''}
              onClick={() => {
                browse(false);
                clear();
              }}
            >
              <PlusOutlined />
              新建
            </button>
            <button
              disabled={busy}
              className={history ? 'sel' : ''}
              onClick={() => {
                browse(true);
                clear();
                reset(nonce + 1);
              }}
            >
              <HistoryOutlined />
              计算记录 {options?.runs.length}
            </button>
          </div>
          {!options ? (
            <button className="btn" disabled={busy} onClick={() => reset(nonce + 1)}>
              重新读取
            </button>
          ) : history ? (
            <div className="run-list">
              {!options.runs.length && <p>该任务尚未生成算例。</p>}
              {options.runs.map((r) => (
                <button
                  key={r.run}
                  disabled={busy}
                  className={data?.run === r.run ? 'chosen' : ''}
                  onClick={() => {
                    clear();
                    run('inspect', r);
                  }}
                >
                  <b>
                    V{r.version} · {r.spec ? tools[r.spec.kind] : scans[r.scan]}
                  </b>
                  <span>{r.analysis_only ? '独立静态重算' : options.profiles[r.profile]}</span>
                  <small>{new Date(r.created).toLocaleString('zh-CN')}</small>
                  <strong>
                    {states[r.status] || r.status}
                    {r.applied && ' · 已写入 V' + r.applied}
                  </strong>
                </button>
              ))}
            </div>
          ) : (
            <fieldset disabled={busy}>
              <label>
                输入版本
                <select
                  disabled={!!batch}
                  value={number}
                  onChange={(e) => {
                    clear();
                    choose(+e.target.value);
                    if (group === 5 && scan === 'single')
                      method((item.versions[+e.target.value - 1].model_kind ?? 'cluster') + '_relax');
                    limit(item.versions[+e.target.value - 1].settings?.thresholds || defaults);
                  }}
                >
                  {item.versions
                    .slice()
                    .reverse()
                    .map((v) => (
                      <option value={v.number} key={v.number}>
                        V{v.number} · {v.formula} {v.title}
                      </option>
                    ))}
                </select>
              </label>
              <label>
                计算类型
                <select
                  disabled={scan === 'eos' || !!batch}
                  value={profile}
                  onChange={(e) => {
                    clear();
                    method(e.target.value);
                  }}
                >
                  {Object.entries(options.profiles).map(([k, v]) => (
                    <option key={k} value={k}>
                      {v}
                    </option>
                  ))}
                </select>
              </label>
              <label>
                计算方式
                <select
                  aria-label="计算方式"
                  disabled={!!batch}
                  value={scan}
                  onChange={(e) => {
                    clear();
                    if (e.target.value === 'eos') method('bulk_static');
                    mode(e.target.value as Scan);
                  }}
                >
                  {Object.entries(scans)
                    .filter(([k]) => (batch ? k === 'models' : k !== 'models'))
                    .map(([k, v]) => (
                      <option key={k} value={k}>
                        {v}
                      </option>
                    ))}
                </select>
              </label>
              {scan === 'eos' && (
                <>
                  <label>
                    晶格倍率
                    <textarea
                      aria-label="晶格倍率"
                      rows={3}
                      value={scales}
                      onChange={(e) => {
                        clear();
                        setScales(e.target.value);
                      }}
                    />
                  </label>
                  <small>
                    沿 a、b、c 等比例缩放，保持分数坐标。输入 5 至 24 个递增倍率，例如 0.98 表示长度缩小
                    2%。全组使用同一 K 点网格。
                  </small>
                </>
              )}
              {profile === 'cluster_relax' && (
                <small>
                  自由团簇使用单 Γ 点，固定晶胞。请核对真空和自旋。带衬底的团簇请选择吸附结构弛豫。
                </small>
              )}
              {scan === 'single' && profile === 'bulk_static' && (
                <small>完成后在计算记录中刷新结果，可手动保存每原子参考能。</small>
              )}
              {scan === 'single' && profile === 'adsorption_static' && (
                <small>沿用表面静态设置。保存后可按版本来源关联清洁表面并计算相图。</small>
              )}
              {scan === 'single' && profile === 'bulk_relax_isif3' && (
                <small>ISIF = 3 · 同时优化晶胞形状、体积和原子位置。仅适用于三维周期体相。</small>
              )}
              {batch && (
                <small>
                  {tools[batch.spec.kind]} · {batch.choices.length} 个独立{batch.relax ? '弛豫' : '静态'}
                  作业。
                  {batch.relax
                    ? '保留原有约束，完成后比较弛豫能量。'
                    : batch.spec.kind === 'sites' || batch.spec.kind === 'patterns'
                      ? '固定原子坐标，仅比较初始构型。'
                      : '使用相同面内 K 点网格。'}
                </small>
              )}
              {scan !== 'models' && scan !== 'single' && scan !== 'eos' && (
                <>
                  <label>
                    {scan === 'encut' ? '截断能序列 · eV' : '网格序列 · a × b × c'}
                    <input
                      aria-label="测试点序列"
                      value={scan === 'encut' ? cuts : meshes}
                      placeholder={scan === 'encut' ? suggested : grid}
                      onChange={(e) => {
                        clear();
                        (scan === 'encut' ? cut : mesh)(e.target.value);
                      }}
                    />
                  </label>
                  <small>留空使用上方示例。至少 3 个点，按精度递增。固定结构计算静态能量。</small>
                  <Threshold
                    key={scan + number}
                    label={scan === 'encut' ? 'ENCUT' : 'KPOINTS'}
                    value={limits[scan]}
                    change={(v) => {
                      clear();
                      limit({ ...limits, [scan]: v });
                    }}
                  />
                </>
              )}
              <div className="queue-select">
                <label>
                  LSF 队列
                  <select
                    value={queue}
                    onChange={(e) => {
                      clear();
                      const q = options.queues.find((q) => q.name === e.target.value)!;
                      pick(q.name);
                      allocate(q.layout === 'cores' ? q.capacity : 1);
                    }}
                  >
                    {options.queues.map((q) => (
                      <option key={q.name}>{q.name}</option>
                    ))}
                  </select>
                </label>
                <label>
                  {direct ? '核心数' : '节点数'}
                  <input
                    type="number"
                    min={current?.layout === 'whole_or_half' ? 0.5 : 1}
                    max={direct ? current?.capacity : undefined}
                    step={current?.layout === 'whole_or_half' ? 0.5 : 1}
                    value={Number.isFinite(amount) ? amount : ''}
                    onChange={(e) => {
                      clear();
                      allocate(e.target.valueAsNumber);
                    }}
                  />
                </label>
              </div>
              <button className="btn primary" disabled={invalid} onClick={() => run('preview')}>
                <ExperimentOutlined />
                预览计算输入
              </button>
            </fieldset>
          )}
          {!offline && (
            <a target="_blank" rel="noopener" href={'/?classic=01&space=' + space}>
              配置赝势库与调度参数 ↗
            </a>
          )}
        </div>
        <div className="run-main">
          {dirty && <Alert type="warning" message="有未保存的编辑，请先保存结构再准备或提交计算。" />}
          {offline && <Alert type="info" message="离线预览 · 生成文件和提交需要在服务器课题中进行。" />}
          {error && <Alert type="error" showIcon message={error} />}
          {busy && <Spin />}
          {!data && !busy && !error && (
            <section className="run-empty">
              <CloudServerOutlined />
              <h3>{history ? '选择左侧记录查看输入与结果' : '从已保存的结构开始'}</h3>
              <p>
                {history
                  ? '可刷新作业回执、检查能量与收敛状态。'
                  : '先核对结构、参数、赝势和队列，再生成独立的服务器计算目录。'}
              </p>
              {!history && (
                <div>
                  <b>01　预览输入</b>
                  <b>02　生成文件</b>
                  <b>03　确认提交</b>
                </div>
              )}
            </section>
          )}
          {data && (
            <>
              <div className="run-head">
                <b>
                  {data.spec && '来源 '}V{data.version} · {data.formula} ·{' '}
                  {data.spec
                    ? tools[data.spec.kind] + ' · ' + data.cases?.length + ' 个作业'
                    : data.analysis_only
                      ? '独立静态重算'
                      : scans[data.scan]}
                </b>
                {history ? (
                  <button
                    disabled={busy}
                    onClick={() =>
                      run(
                        'inspect',
                        data,
                        data.cases && data.scan !== 'eos' && !adsorptionBatch ? tolerance : undefined,
                      )
                    }
                  >
                    <ReloadOutlined />
                    刷新结果
                  </button>
                ) : (
                  <span>输入预览 · 尚未生成</span>
                )}
              </div>
              <div className="run-facts">
                {[
                  [
                    data.cases ? (relaxing ? '弛豫构型' : '静态测试点') : 'K 点网格',
                    data.cases ? data.cases.length + ' 个' : data.mesh.join(' × '),
                  ],
                  ['队列 / 每个作业', data.resources.queue + ' · ' + data.resources.total_cores + ' 核'],
                  ['VASP 模块', data.module],
                ].map(([a, b]) => (
                  <div key={a}>
                    <small>{a}</small>
                    <b>{b}</b>
                  </div>
                ))}
              </div>
              {history && (
                <div className="run-path">
                  <strong>
                    {states[data.status] || data.status} {data.job_id && ' · LSF ' + data.job_id}{' '}
                    {result?.queue_state}
                  </strong>
                  <code>
                    {root}/{data.path}
                  </code>
                  {data.reason && <p>{data.reason}</p>}
                </div>
              )}
              {data.blockers.map((t) => (
                <Alert key={t} type="warning" message={t} />
              ))}
              {data.spec && data.cases ? (
                <div className="scan-table model-results">
                  <b>
                    {tools[data.spec.kind]} · {relaxing ? '离子弛豫' : '静态计算'} · 网格{' '}
                    {data.mesh.join(' × ')}
                  </b>
                  {adsorptionBatch ? (
                    <p>
                      相对能量以本组最低能量为零点。
                      {data.chemical != null
                        ? '吸附能 = E₀ − 清洁表面能 − 单原子参考能。参考值 ' +
                          data.chemical +
                          ' eV，来源 ' +
                          data.chemical_source
                        : '同组成全部收敛后按相对能量排序。'}
                    </p>
                  ) : (
                    <>
                      <p>
                        {data.spec.kind === 'layers'
                          ? '双面平均表面能 γ = (E₀ − N × 体相每原子能量) / (2A)。请核对终止面和计算条件。'
                          : '比较相邻两点 |ΔE₀| / (2A)，面内面积与原子数保持不变。'}{' '}
                        原阈值 {data.tolerance} mJ/m²。
                      </p>
                      {history && (
                        <div className="reevaluate">
                          <label>
                            复核阈值 (mJ/m²){' '}
                            <input
                              aria-label="表面复核阈值"
                              type="number"
                              step="any"
                              min="0"
                              value={Number.isFinite(tolerance) ? tolerance : ''}
                              onChange={(e) => adjust(e.target.valueAsNumber)}
                            />
                          </label>
                          <button
                            className="btn"
                            disabled={busy}
                            onClick={() => run('inspect', data, tolerance)}
                          >
                            重新判定
                          </button>
                        </div>
                      )}
                      {series && (
                        <p className="scan-outcome">
                          {!series.complete
                            ? '存在缺失或未收敛的结果'
                            : data.spec.kind === 'layers' && !data.bulk
                              ? '缺少可比的体相参考能'
                              : series.converged
                                ? '连续达标区间起点 ' +
                                  series.recommended +
                                  (data.spec.kind === 'layers' ? ' 层' : ' Å')
                                : '末尾未连续两次达标'}{' '}
                          · {series.tolerance} mJ/m²
                        </p>
                      )}
                    </>
                  )}
                  <table>
                    <thead>
                      <tr>
                        <th>模型</th>
                        <th>状态 / 作业号</th>
                        <th>E₀ (eV)</th>
                        {adsorptionBatch ? (
                          <>
                            <th>相对 (eV)</th>
                            {data.chemical != null && <th>吸附 (eV)</th>}
                          </>
                        ) : (
                          <>
                            {data.spec.kind === 'layers' && <th>γ (J/m²)</th>}
                            <th>Δ (mJ/m²)</th>
                          </>
                        )}
                      </tr>
                    </thead>
                    <tbody>
                      {data.cases
                        .map((c, i) => ({ c, i }))
                        .sort((a, b) =>
                          adsorptionBatch && series?.complete
                            ? (series.rows[a.i].relative ?? 0) - (series.rows[b.i].relative ?? 0)
                            : 0,
                        )
                        .map(({ c, i }) => {
                          const r = series?.rows[i];
                          return (
                            <tr
                              key={c.name}
                              style={
                                data.run === linkedRun && i === linkedIndex
                                  ? { background: '#dff5ef' }
                                  : undefined
                              }
                            >
                              <td>
                                {c.title}
                                <br />
                                {c.formula}
                                {relaxing && r?.result_digest && (
                                  <div>
                                    {links[data.run + i] ? (
                                      <a target="_blank" rel="noopener" href={links[data.run + i]}>
                                        打开分支
                                      </a>
                                    ) : (
                                      <button
                                        className="pt-link"
                                        disabled={busy || invalid}
                                        onClick={() => branchResult(i, r.result_digest!)}
                                      >
                                        从弛豫结果建分支
                                      </button>
                                    )}
                                  </div>
                                )}
                              </td>
                              <td>
                                {!history
                                  ? '预览'
                                  : r?.energy != null
                                    ? '已收敛'
                                    : r?.has_output
                                      ? '待确认'
                                      : states[c.status] || c.status}{' '}
                                {c.job_id}
                              </td>
                              <td>{r?.energy?.toFixed(6) ?? '—'}</td>
                              {adsorptionBatch ? (
                                <>
                                  <td>{r?.relative?.toFixed(5) ?? '—'}</td>
                                  {data.chemical != null && <td>{r?.adsorption?.toFixed(5) ?? '—'}</td>}
                                </>
                              ) : (
                                <>
                                  {data.spec?.kind === 'layers' && <td>{r?.gamma?.toFixed(5) ?? '—'}</td>}
                                  <td>
                                    {r?.delta != null ? r.delta.toFixed(4) + (r.passed ? ' ✓' : ' ×') : '—'}
                                  </td>
                                </>
                              )}
                            </tr>
                          );
                        })}
                    </tbody>
                  </table>
                </div>
              ) : (
                data.cases && (
                  <div className="scan-table">
                    {data.scan === 'eos' ? (
                      <>
                        <b>等比例扫描 · 固定网格 {data.mesh.join(' × ')}</b>
                        {!series?.fit && <p>逐点核对 POSCAR、体积与能量，拟合后可另存晶胞。</p>}
                        {series?.fit && (
                          <EosChart
                            fit={series.fit}
                            atoms={data.atoms}
                            points={series.rows.flatMap((r, i) =>
                              r.energy != null
                                ? [[data.cases![i].volume!, r.energy] as [number, number]]
                                : [],
                            )}
                          />
                        )}
                      </>
                    ) : (
                      <>
                        <b>
                          相邻能量差 · {history ? '原标准 ' : ''}
                          {data.tolerance} meV/atom
                        </b>
                        <p>
                          ΔE = |E₀ᵢ − E₀ᵢ₋₁| × 1000 / {data.atoms}。全部点有效且末尾连续两次达标才通过。
                        </p>
                        {history && (
                          <div className="reevaluate">
                            <Threshold key={data.run} label="复核" value={tolerance} change={adjust} />
                            <button
                              className="btn"
                              disabled={busy}
                              onClick={() => run('inspect', data, tolerance)}
                            >
                              重新判定
                            </button>
                          </div>
                        )}
                        {series && (
                          <p className="scan-outcome">
                            复核标准 {series.tolerance} meV/atom ·{' '}
                            {!series.complete
                              ? '有结果缺失或未收敛'
                              : series.converged
                                ? '通过 · 连续达标区间起点 ' + pointName(series.recommended!)
                                : '未通过 · 请增加测试点或检查参数'}
                            {data.scan === 'encut' &&
                              series.complete &&
                              series.converged &&
                              typeof series.recommended === 'number' &&
                              (invalid ||
                              data.version !== item.versions.length ||
                              item.versions.at(-1)?.settings?.locks.includes('encut') ? (
                                <small>请使用当前已保存版本，且 ENCUT 未锁定时再带入建议。</small>
                              ) : (
                                <button
                                  className="btn"
                                  disabled={
                                    busy ||
                                    data.simulation_only ||
                                    data.cases?.some((c) => c.status === 'dry_run')
                                  }
                                  onClick={() => void useCutoff(data, series)}
                                >
                                  带入计算参数
                                </button>
                              ))}
                          </p>
                        )}
                      </>
                    )}
                    <table>
                      <thead>
                        <tr>
                          <th>{data.scan === 'eos' ? '晶格倍率' : '测试点'}</th>
                          <th>状态 / 作业号</th>
                          <th>E₀ (eV)</th>
                          <th>{data.scan === 'eos' ? '体积 (Å³)' : 'ΔE (meV/atom)'}</th>
                        </tr>
                      </thead>
                      <tbody>
                        {data.cases.map((c, i) => {
                          const r = series?.rows[i];
                          return (
                            <tr
                              key={c.name}
                              style={
                                data.run === linkedRun && i === linkedIndex
                                  ? { background: '#dff5ef' }
                                  : undefined
                              }
                            >
                              <td>{c.title || pointName(c.point, data.scan === 'eos')}</td>
                              <td
                                title={[r?.energy_source, r?.convergence_source]
                                  .filter(Boolean)
                                  .join(' · ')}
                              >
                                {!history
                                  ? '预览'
                                  : r?.energy != null
                                    ? '已收敛'
                                    : r?.has_output
                                      ? '待确认'
                                      : states[c.status] || c.status}
                                {c.job_id && ' · ' + c.job_id}
                              </td>
                              <td>{r?.energy?.toFixed(6) ?? '—'}</td>
                              <td>
                                {data.scan === 'eos'
                                  ? c.volume?.toFixed(4)
                                  : r?.delta != null
                                    ? r.delta.toFixed(4) + (r.passed ? ' ✓' : ' ×')
                                    : '—'}
                              </td>
                            </tr>
                          );
                        })}
                      </tbody>
                    </table>
                  </div>
                )
              )}
              {result && (
                <div className="run-path">
                  <b>
                    {result.energy != null ? 'E₀ = ' + result.energy + ' eV · ' : ''}
                    {result.reference != null && result.reference.toFixed(7) + ' eV/atom · '}
                    {result.converged ? '已确认收敛' : '尚未确认收敛'}
                  </b>
                  {result.surface && (
                    <p>
                      {result.surface.gamma != null
                        ? '双面平均表面能 ' +
                          result.surface.gamma.toFixed(6) +
                          ' J/m² · 请核对两侧终止面和参数可比性。'
                        : result.surface.reason}
                    </p>
                  )}
                  <small>
                    {[result.structure_source, result.energy_source, result.convergence_source]
                      .filter(Boolean)
                      .join(' · ')}
                  </small>
                </div>
              )}

              {data.warnings
                .filter((t) => !offline || !t.includes('dry_run'))
                .map((t) => (
                  <p className="run-warn" key={t}>
                    {t}
                  </p>
                ))}
              <InputFiles
                key={data.fingerprint}
                data={data}
                start={linkedRun === data.run ? linkedIndex : 0}
              />
              <div className="run-buttons">
                {!history && !offline && (
                  <button
                    className="btn primary"
                    disabled={busy || invalid || !!data.blockers.length}
                    onClick={() => run('prepare')}
                  >
                    生成计算文件
                  </button>
                )}
                {history && ready && (
                  <>
                    <button
                      className="btn"
                      disabled={busy || invalid}
                      onClick={() => run('simulate', data)}
                    >
                      模拟提交
                    </button>
                    <button
                      className="btn primary"
                      disabled={busy || invalid || data.simulation_only || options?.simulation_only}
                      onClick={() => confirm(true)}
                    >
                      正式提交 LSF
                    </button>
                  </>
                )}
                {history && !offline && (
                  <>
                    <a
                      href={'/?jobs=1&space=' + space + '&task=' + item.id + '&run=' + data.run}
                      target="_blank"
                      rel="noopener"
                    >
                      作业管理 ↗
                    </a>
                    <a
                      href={analysisLink(space, item.id, data.version, data.run)}
                      target="_blank"
                      rel="noopener"
                    >
                      分析本次计算 ↗
                    </a>
                    {(data.profile === 'adsorption_static' ||
                      (data.profile === 'surface_static' &&
                        (adsorptionBatch || data.scan === 'single'))) && (
                      <a
                        href={analysisLink(space, item.id, data.version, data.run, true)}
                        target="_blank"
                        rel="noopener"
                      >
                        关联表面相图 ↗
                      </a>
                    )}
                  </>
                )}
                {(result?.can_apply || (series?.result_digest && !data.applied)) && (
                  <button disabled={busy || invalid} className="btn primary" onClick={() => confirm(false)}>
                    {data.scan === 'eos'
                      ? '保存拟合晶胞为新版本'
                      : data.profile === 'adsorption_static'
                        ? '保存吸附静态结果'
                        : result?.surface
                          ? '保存表面静态结果'
                          : result?.reference != null
                            ? '保存体相参考能'
                            : '应用 CONTCAR 为新版本'}
                  </button>
                )}
                {data.applied && (
                  <span>
                    <CheckCircleOutlined /> 已生成 V{data.applied}
                  </span>
                )}
              </div>
            </>
          )}
        </div>
      </div>
    </Modal>
  );
}
