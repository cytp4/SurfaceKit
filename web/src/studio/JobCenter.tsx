import { useEffect, useRef, useState } from 'react';
import { Alert, App, Spin } from 'antd';
import {
  ApartmentOutlined,
  CheckCircleOutlined,
  ClockCircleOutlined,
  DatabaseOutlined,
  ExportOutlined,
  FolderOpenOutlined,
  PlayCircleOutlined,
  ReloadOutlined,
  SearchOutlined,
  WarningOutlined,
  CopyOutlined,
  ExperimentOutlined,
} from '@ant-design/icons';
import { api } from '../api';
import type { Server } from '../ServerSettings';
import RemoteJobs from '../RemoteJobs';
import type { Space } from './Research';
import { Brand } from './Shared';
import { displayState, jobLabels as labels, type JobStatus, type ResultState } from './jobStatus';
import './jobCenter.css';

type Key = { task: string; run: string; index: number; token: string };
const resultColors: Record<ResultState, string> = {
  converged: '#087b52',
  completed: '#2866b0',
  unconverged: '#b55406',
  failed: '#bd3434',
  unverified: '#58697a',
};
type State = keyof typeof labels;
type Job = JobStatus & {
  key: Key;
  space: string;
  project: string;
  project_id: string;
  task: string;
  version: number;
  title?: string;
  formula: string;
  created: number;
  profile: string;
  scan: string;
  kind?: string;
  label: string;
  points: number;
  queue: string;
  cores: number;
  nodes?: number;
  job_id: string;
  result_reason?: string;
  scheduler?: string;
  receipt: string;
  applied?: number;
  path: string;
  can_cancel: boolean;
  ionic?: number;
  nsw?: number;
  electronic?: number;
  energy?: number;
  issues: { code: string; advice: string }[];
  accuracy?: boolean;
  finished?: boolean;
  incomplete_xml?: boolean;
  output?: boolean;
  stop?: { status: string };
};
type Detail = Job & {
  energies: number[][];
  force?: number;
  logs: Record<string, string>;
  module: string;
  incar: string;
  kpoints: string;
  reason?: string;
  origin?: { path: string; file: string };
  checkpoint?: string;
  checkpoint_error?: string;
  can_retry: boolean;
  fingerprint: string;
  structure: string;
};
const categories: Record<string, string> = {
  encut: 'ENCUT 收敛',
  kpoints: 'KPOINTS 收敛',
  eos: '晶格扫描',
  layers: '层数收敛',
  vacuum: '真空收敛',
  sites: '吸附位点',
  patterns: '吸附构型',
};
const receipts: Record<string, string> = {
  submitted: '已提交',
  submitting: '提交中',
  uncertain: '回执不明',
  dry_run: '仅模拟，未提交',
  prepared: '已准备，未提交',
};
const groups = [
  { name: '全部作业', icon: DatabaseOutlined, states: [], color: '#395977' },
  { name: '运行中', icon: PlayCircleOutlined, states: ['running'], color: '#008979' },
  { name: '排队中', icon: ClockCircleOutlined, states: ['pending'], color: '#bb760c' },
  { name: '已收敛 / 已完成', icon: CheckCircleOutlined, states: ['converged', 'completed'], color: '#4373b6' },
  {
    name: '需关注',
    icon: WarningOutlined,
    states: ['suspended', 'stopping', 'unconverged', 'failed', 'unverified'],
    color: '#bf5e48',
  },
  { name: '准备 / 模拟', icon: ExperimentOutlined, states: ['ready', 'simulation'], color: '#7a6999' },
];
const group = (r: Job) => groups.findIndex((g) => g.states.includes(displayState(r)));
const id = (r: Job) => [r.space, r.key.task, r.key.run, r.key.index].join('/');
const projectId = (r: Job) => r.space + '/' + r.project_id;
const type = (r: Job) => categories[r.kind || r.scan] || r.profile;
const stamp = (n: number) =>
  new Date(n).toLocaleString('zh-CN', {
    month: '2-digit',
    day: '2-digit',
    hour: '2-digit',
    minute: '2-digit',
    hour12: false,
  });
const taskUrl = (space: string, task: string, run?: string, index = 0) =>
  '/?' +
  new URLSearchParams({ space, node: task, ...(run ? { run, point: String(index) } : {}) }).toString();
const errorText = (e: unknown) => (e instanceof Error ? e.message : String(e));
const query = new URLSearchParams(location.search);
const f = (n: number | undefined, digits = 5) => (n != null ? n.toFixed(digits) : '—');
const pageSize = 12;
const demoRows = (): Detail[] => {
  const list: [State, string, string, string, string, string][] = [
    ['running', 'P₂ 双原子吸附', 'Ag16P2', '吸附结构弛豫', 'RUN', ''],
    ['pending', 'Ag(111) 表面', 'Ag16', '表面弛豫', 'PEND', ''],
    ['failed', 'P₄ 自由团簇', 'P4', '团簇弛豫', 'EXIT', ''],
    ['completed', 'Ag 体相', 'Ag4', '体相静态能量', 'DONE', ''],
    ['completed', 'Ag 体相', 'Ag4', '体相静态能量', 'DONE', ''],
    ['completed', 'Ag 体相', 'Ag4', '体相静态能量', 'DONE', ''],
    ['ready', 'Ag(111) 真空扫描', 'Ag16', '表面静态能量', '', 'vacuum'],
    ['simulation', 'P₄ / Ag(111)', 'Ag16P4', '吸附结构弛豫', '', ''],
  ];
  return list.map(([state, task, formula, profile, scheduler, kind], i) => {
    const scan = i >= 3 && i <= 5;
    const steps = i === 0 ? 18 : state === 'completed' ? 1 : i === 2 ? 6 : 0;
    const energies = Array.from({ length: steps }, (_, j) => [
      j + 1,
      -(i === 0 ? 54.9 : 11.23) + Math.exp(-j / 4) * 1.5 + Math.sin(j) * 0.018 - i * 0.001,
    ]);
    return {
      space: 'offline',
      key: {
        task: 'demo' + (scan ? 3 : i),
        run: 'demo' + (scan ? 3 : i),
        index: scan ? i - 3 : 0,
        token: '',
      },
      project: i === 2 ? '磷团簇' : 'P–Ag 表面研究',
      project_id: i === 2 ? 'cluster' : 'surface',
      task,
      version: scan ? 2 : 3,
      formula,
      created: Date.now() - (scan ? 4 : i) * 2000000 - 100000,
      profile,
      scan: scan ? 'encut' : kind ? 'models' : 'single',
      kind,
      label: scan ? 250 + i * 50 + ' eV' : kind ? '真空 15 Å' : '',
      points: scan ? 3 : 1,
      queue: i === 0 ? 'mem128' : 'mem64',
      cores: i === 0 ? 48 : 24,
      job_id: scheduler ? '示例 ' + (1086 - i) : '',
      state: state === 'completed' ? 'ended' : state,
      result_state: state === 'completed' || state === 'failed' ? state : null,
      result_reason: state === 'completed' ? '静态计算正常结束，已读到最终能量。' : undefined,
      scheduler,
      receipt: scheduler ? 'submitted' : i === 6 ? 'prepared' : 'dry_run',
      path: '示例 / ' + task + (scan ? ' / point-0' + (i - 2) : ''),
      can_cancel: false,
      ionic: steps || undefined,
      electronic: steps ? 7 : undefined,
      energy: energies.at(-1)?.[1],
      energies,
      force: i === 0 ? 0.0674 : undefined,
      issues:
        i === 2 ? [{ code: 'ZBRENT', advice: '离子步线搜索失败。检查初始结构、离子步长和电子收敛。' }] : [],
      logs: {},
      module: '演示环境',
      kpoints: '',
      incar: '',
      can_retry: false,
      fingerprint: '',
      structure: '',
      finished: state === 'completed',
      output: !!steps,
    };
  });
};
function Trend({ values }: { values: number[][] }) {
  if (values.length < 2) return null;
  const es = values.map((v) => v[1]),
    max = Math.max(...es),
    min = Math.min(...es);
  const coords = values.map((v, i) => [
    6 + (300 * i) / (values.length - 1),
    8 + (66 * (max - v[1])) / (max - min || 1),
  ]);
  const path = coords.map((p) => p.join(',')).join(' ');
  return (
    <div className="jc-plot">
      <div>
        <b>离子步能量 E₀</b>
        <small>最近 {values.length} 步 · eV</small>
      </div>
      <svg role="img" aria-label="最近离子步总能量变化" viewBox="0 0 312 84">
        {[9, 41, 74].map((y) => (
          <line key={y} x1="5" x2="307" y1={y} y2={y} stroke="#dce6eb" strokeDasharray="3 4" />
        ))}
        <polygon points={'6,80 ' + path + ' 306,80'} fill="#0d9c8210" />
        <polyline fill="none" stroke="#087f76" strokeWidth={2.2} strokeLinejoin="round" points={path} />
        {coords.map(([x, y], i) => (
          <circle key={i} cx={x} cy={y} r={i === coords.length - 1 ? 4 : 2.3} fill="#087f76">
            <title>
              第 {values[i][0]} 步 · {f(es[i])} eV
            </title>
          </circle>
        ))}
      </svg>
      <div>
        <small>
          第 {values[0][0]} 步　{f(es[0])}
        </small>
        <small>
          {f(es.at(-1))}　第 {values.at(-1)![0]} 步
        </small>
      </div>
    </div>
  );
}
function Badge({ r }: { r: Job }) {
  const color = r.result_state ? resultColors[r.result_state] : groups[group(r)]?.color;
  return (
    <span className="jc-badge" style={{ color, backgroundColor: color + '10' }}>
      <i />
      {labels[displayState(r)]}
    </span>
  );
}
type Action = 'cancel' | 'retry' | 'continue';
function Inspector({
  row: r,
  d,
  loading,
  warning,
  perform,
  disabled,
  server,
}: {
  row: Job;
  d?: Detail;
  loading: boolean;
  warning: string;
  perform: (action: Action, items: Job[], hash?: string) => void;
  disabled: boolean;
  server?: Server;
}) {
  const demo = r.space === 'offline';
  const [log, setLog] = useState(''),
    [live, peek] = useState(''),
    [reading, read] = useState(false);
  const { message } = App.useApp();
  const keys = Object.keys(d?.logs || {});
  const file = keys.includes(log) ? log : keys[0];
  const [source, choose] = useState<'output' | 'input'>('output');
  async function jobLog() {
    read(true);
    try {
      const result = await api('/servers/' + server!.id + '/jobs/query', {
        operation: 'job_details',
        parameters: { job_id: r.job_id },
      });
      peek(
        [result.details, result.history, result.output]
          .map((v) => v?.output?.slice(-6000))
          .filter(Boolean)
          .join('\n') || '暂无调度输出。',
      );
    } catch (e) {
      peek(errorText(e));
    } finally {
      read(false);
    }
  }
  return (
    <aside className="jc-side">
      <div className="jc-line">
        <span className="jc-eyebrow">作业详情 {loading && <Spin size="small" />}</span>
        <Badge r={r} />
      </div>
      <h2>{r.task}</h2>
      <p>
        {r.project} · V{r.version} · {r.formula}
      </p>
      <div className="jc-context">
        <b>
          {type(r)}
          {r.label ? ' · ' + r.label : ''}
        </b>
        <small>
          {type(r) !== r.profile && r.profile + ' · '}
          {r.queue} · {r.nodes ? r.nodes + ' 节点 · ' : ''}
          {r.cores} 核
        </small>
        <span>
          {r.job_id || '尚无作业号'}　{receipts[r.receipt] || r.receipt}
          {r.job_id && <small>LSF 调度 · {r.scheduler || '无当前记录'}</small>}
        </span>
      </div>
      {warning && <Alert type="warning" message={warning} />}
      {r.state === 'unknown' && <p className="jc-note">未核实调度状态。请先查队列或历史，避免重复提交。</p>}
      {r.state === 'simulation' && (
        <p className="jc-note">仅有模拟提交回执，未提交到 LSF。目录中已有的输出需另行核对。</p>
      )}
      {r.stop && (
        <p className="jc-note">
          终止请求
          {r.stop.status === 'requested'
            ? '已发送，请刷新确认最终状态'
            : r.stop.status === 'failed'
              ? '失败，请核对调度记录'
              : '回执未知，请核对调度记录'}
          。
        </p>
      )}
      <div className="jc-vitals">
        {[
          ['离子步', r.nsw ? (r.ionic ?? '—') + ' / ' + r.nsw : (r.ionic ?? '—')],
          ['电子步', r.electronic ?? '—'],
          ['E₀ (eV)', f(r.energy)],
          ['最大原子力 (eV/Å)', f(d?.force, 4)],
        ].map(([k, v]) => (
          <div key={k}>
            <small>{k}</small>
            <b>{v}</b>
          </div>
        ))}
      </div>
      {d && <Trend values={d.energies} />}
      {r.issues.map((t) => (
        <Alert key={t.code} type="warning" message={t.code} description={t.advice} />
      ))}
      {r.result_reason && <p className="jc-note">{r.result_reason}</p>}
      {r.incomplete_xml && !r.result_reason && (
        <p className="jc-note">vasprun.xml 尚未写完，数据仅供监控。</p>
      )}
      {r.applied && <p>结果已写入 V{r.applied}</p>}
      {d?.reason && <p>{d.reason}</p>}
      {d?.checkpoint_error && <p>{d.checkpoint_error}</p>}
      {d?.origin && (
        <div className="jc-note">
          从 {d.origin.file} 重建<code>{d.origin.path}</code>
        </div>
      )}
      {!demo && (
        <div className="jc-actions">
          <a
            className="btn primary"
            href={taskUrl(r.space, r.key.task, r.key.run, r.key.index)}
            target="_blank"
            rel="noopener"
          >
            查看计算记录 <ExportOutlined />
          </a>
          <a className="btn" href={taskUrl(r.space, r.key.task)} target="_blank" rel="noopener">
            研究任务 <ExportOutlined />
          </a>
          <a
            className="btn"
            target="_blank"
            rel="noopener"
            href={
              '/?' +
              new URLSearchParams({
                analysis: '1',
                space: r.space,
                task: r.key.task,
                version: String(r.version),
                run: r.key.run,
                point: String(r.key.index),
              })
            }
          >
            分析结果 <ExportOutlined />
          </a>
          {r.can_cancel && (
            <button className="btn jc-danger" disabled={disabled} onClick={() => perform('cancel', [r])}>
              终止作业
            </button>
          )}
          {d?.can_retry && (
            <button className="btn" disabled={disabled} onClick={() => perform('retry', [r])}>
              重算新分支
            </button>
          )}
          {d?.checkpoint && (
            <button
              className="btn"
              disabled={disabled}
              onClick={() => perform('continue', [r], d.checkpoint)}
            >
              从 CONTCAR 续算
            </button>
          )}
        </div>
      )}
      <div className="jc-line">
        <b>计算目录</b>
        {!demo && (
          <button
            className="jc-link"
            onClick={() =>
              navigator.clipboard
                .writeText(r.path)
                .then(() => message.success('已复制目录'))
                .catch(() => message.warning('请手动复制下方路径'))
            }
          >
            <CopyOutlined />
            复制
          </button>
        )}
      </div>
      <code>{r.path}</code>
      {!demo && d && (
        <>
          <div className="tabs-r">
            <button className={source === 'output' ? 'sel' : ''} onClick={() => choose('output')}>
              输出尾部
            </button>
            <button className={source === 'input' ? 'sel' : ''} onClick={() => choose('input')}>
              计算输入
            </button>
          </div>
          {source === 'input' ? (
            <>
              <small>{d.module} · INCAR / KPOINTS</small>
              <pre>{d.incar + '\n' + d.kpoints}</pre>
              <small>输入结构 SHA-256</small>
              <code>{d.structure}</code>
            </>
          ) : file ? (
            <>
              <select aria-label="输出文件" value={file} onChange={(e) => setLog(e.target.value)}>
                {keys.map((k) => (
                  <option key={k}>{k}</option>
                ))}
              </select>
              <pre>{d.logs[file]}</pre>
            </>
          ) : (
            <p>尚无可读输出。</p>
          )}
          {server && r.scheduler && r.job_id && (
            <>
              <button className="jc-link" disabled={reading} onClick={jobLog}>
                查询 LSF 历史与实时输出
              </button>
              {live && <pre>{live}</pre>}
            </>
          )}
        </>
      )}
    </aside>
  );
}
export default function JobCenter() {
  const [spaces, setSpaces] = useState<Space[]>([]),
    [servers, setServers] = useState<Server[]>([]);
  const [scope, setScope] = useState(query.get('space') || 'offline'),
    [resource, toggleResource] = useState(false);
  const [rows, setRows] = useState<Job[]>([]),
    [warnings, setWarnings] = useState<string[]>([]),
    [ready, init] = useState(false),
    [busy, load] = useState(false),
    [refresh, bump] = useState(0),
    [auto, watch] = useState(false);
  const [stampMs, updated] = useState(0),
    [run, focusRun] = useState(scope === 'offline' ? '' : query.get('run') || ''),
    [task, focus] = useState(scope === 'offline' ? '' : query.get('task') || ''),
    [project, projectFilter] = useState(''),
    [kind, filter] = useState(''),
    [status, setStatus] = useState(''),
    [text, search] = useState(''),
    [tab, show] = useState(0),
    [page, paginate] = useState(0);
  const [selected, pick] = useState(''),
    [checked, check] = useState<string[]>([]),
    [detail, setDetail] = useState<Detail>(),
    [reading, read] = useState(false),
    [error, fail] = useState(''),
    [acting, act] = useState(false);
  const [newLink, link] = useState('');
  const { modal, message } = App.useApp();
  const timer = useRef(false);
  const demo = scope === 'offline';
  const spaceMap = new Map(spaces.map((s) => [s.id, s]));
  const serverFor = (sid: string) => servers.find((s) => s.id === spaceMap.get(sid)?.server_id);
  const spaceName = (s: Space) => (serverFor(s.id)?.name ?? '') + ' · ' + s.root;
  const workspace = spaceMap.get(scope);
  useEffect(() => {
    document.title = '作业管理中心 · SurfaceKit';
    Promise.all([api('/servers'), api('/projects'), api('/health')])
      .then(([profiles, dirs, h]) => {
        if (h.studio_version !== '0.2.21') throw Error('请用启动脚本打开新版工作台。');
        setServers(profiles);
        setSpaces(dirs.filter((s: Space) => profiles.some((p: Server) => p.id === s.server_id)));
        init(true);
      })
      .catch((e) => setWarnings([errorText(e)]));
  }, []);
  useEffect(() => {
    if (!auto || demo || resource || acting) return;
    const t = setInterval(() => {
      if (!timer.current && !document.hidden) bump((n) => n + 1);
    }, 30000);
    return () => clearInterval(t);
  }, [auto, demo, resource, acting]);
  useEffect(() => {
    if (!ready || resource) return;
    let active = true;
    timer.current = true;
    load(true);
    const get = async () => {
      const list = scope === 'all' ? spaces : spaces.filter((s) => s.id === scope);
      const errors: string[] = [];
      if (!demo && !list.length) errors.push('没有对应的服务器工作目录，请在研究项目中连接并选择目录。');
      const next: Job[] = demo ? demoRows() : [];
      for (const s of list) {
        if (!active) return;
        try {
          const result = await api('/studio/' + s.id + '/jobs', { action: 'overview' });
          if (result.warning) errors.push(spaceName(s) + ' · ' + result.warning);
          if (result.errors.length)
            errors.push(spaceName(s) + ' · ' + result.errors.length + ' 条记录无法读取，已跳过。');
          for (const row of result.rows) next.push({ ...row, space: s.id });
        } catch (e) {
          errors.push(spaceName(s) + ' · ' + errorText(e));
        }
      }
      if (!active) return;
      setRows(next.sort((a, b) => b.created - a.created));
      setWarnings(errors);
      updated(Date.now());
      check([]);
      load(false);
      timer.current = false;
    };
    void get();
    return () => {
      active = false;
      timer.current = false;
    };
  }, [scope, ready, refresh, resource, spaces]);
  const match = rows.filter(
    (r) =>
      (!task || r.key.task === task) &&
      (!run || r.key.run === run) &&
      (!project || projectId(r) === project) &&
      (!kind || type(r) === kind) &&
      [r.task, r.title, r.label, r.project, r.formula, r.job_id, r.queue, r.path, r.profile, type(r), r.scheduler, labels[displayState(r)]]
        .join(' ')
        .toLowerCase()
        .includes(text.trim().toLowerCase()),
  );
  const filtered = match.filter((r) => (!tab || group(r) === tab) && (!status || displayState(r) === status));
  const current = Math.min(page, Math.max(0, Math.ceil(filtered.length / pageSize) - 1));
  const entries = filtered.slice(current * pageSize, (current + 1) * pageSize);
  const row = entries.find((r) => id(r) === selected) ?? entries[0];
  const currentDetail =
    detail && row && id(row) === id(detail) && detail.key.token === row.key.token ? detail : undefined;
  useEffect(() => {
    let active = true;
    setDetail(undefined);
    fail('');
    if (!row || demo || resource) {
      read(false);
      return;
    }
    read(true);
    api('/studio/' + row.space + '/jobs', { action: 'detail', selection: [row.key] })
      .then((result) => {
        if (active) {
          setDetail({ ...result.row, space: row.space });
          fail(result.warning);
        }
      })
      .catch((e) => {
        if (active) fail(errorText(e));
      })
      .finally(() => {
        if (active) read(false);
      });
    return () => {
      active = false;
    };
  }, [row, resource, demo]);
  function clearTask() {
    focus('');
    focusRun('');
    history.replaceState(null, '', '/?' + new URLSearchParams({ jobs: '1', space: scope }));
  }
  function clear() {
    projectFilter('');
    clearTask();
    filter('');
    setStatus('');
    search('');
    show(0);
    paginate(0);
    check([]);
    pick('');
  }
  function change(value: string) {
    clear();
    setRows([]);
    setWarnings([]);
    setScope(value);
    updated(0);
    watch(false);
    link('');
    const q = new URLSearchParams({ jobs: '1', space: value });
    history.replaceState(null, '', '/?' + q);
  }
  function resetPage() {
    paginate(0);
    check([]);
    pick('');
  }
  const chosen = entries.filter((r) => checked.includes(id(r)));
  const eligible = entries.filter((r) => r.can_cancel);
  const perform = (action: Action, items: Job[], checkpoint?: string) => {
    const cancel = action === 'cancel';
    const first = items[0];
    const title = cancel
      ? '终止所选 ' + items.length + ' 个 LSF 作业？'
      : action === 'retry'
        ? '用原始 POSCAR 新建重算分支？'
        : '从 CONTCAR 新建续算分支？';
    act(true);
    modal.confirm({
      title,
      okText: cancel ? '确认终止' : '创建分支和输入',
      okButtonProps: { danger: cancel },
      cancelText: '取消',
      maskClosable: false,
      content: (
        <div className="jc-confirm">
          <p>{spaceName(spaceMap.get(first.space)!)}</p>
          {items.map((r) => (
            <p key={id(r)}>
              {r.task} · V{r.version} {r.label} · LSF {r.job_id || '—'}
            </p>
          ))}
          <p>
            {cancel
              ? '终止后未写入磁盘的计算进度可能丢失。会再次核对账号、作业号和计算目录。'
              : '保持原计算目录，复制经校验的输入与资源设置。不会复制波函数和电荷密度。新作业需要另行确认提交。'}
          </p>
        </div>
      ),
      onCancel: () => act(false),
      onOk: async () => {
        try {
          const result = await api('/studio/' + first.space + '/jobs', {
            action,
            selection: items.map((r) => r.key),
            approved: true,
            checkpoint,
          });
          if (cancel) {
            const pending = result.results.filter((v: { status: string }) => v.status !== 'requested');
            if (pending.length) message.warning('部分终止回执需要核对，请查看作业详情。');
            else message.success('已发送终止请求，请刷新核对最终状态。');
          } else {
            localStorage.setItem('surfacekit.tree.' + first.space, crypto.randomUUID());
            link(taskUrl(first.space, result.task, result.run));
            message.success('新分支已准备，尚未提交。');
          }
        } catch (e) {
          message.error(errorText(e));
        } finally {
          act(false);
          check([]);
          bump((v) => v + 1);
        }
      },
    });
  };
  const projectRows = Array.from(
    new Map(
      rows.map((r) => [
        projectId(r),
        scope === 'all' ? r.project + ' · ' + spaceName(spaceMap.get(r.space)!) : r.project,
      ]),
    ).entries(),
  );
  const home = '/?space=' + (workspace?.id || 'offline');
  return (
    <div className="jc">
      <header>
        <div className="jc-shell row">
          <Brand />
          <a href={home}>
            <FolderOpenOutlined />
            研究项目
          </a>
          <a href={'/?analysis=1&space=' + (workspace?.id || 'offline')} target="_blank" rel="noopener">
            数据分析
          </a>
          <nav>
            <button className={!resource ? 'current' : ''} onClick={() => toggleResource(false)}>
              作业管理
            </button>
            <button className={resource ? 'current' : ''} onClick={() => toggleResource(true)}>
              服务器资源
            </button>
          </nav>
          <a
            className="btn"
            href={'/?classic=08&space=' + (workspace?.id || 'offline')}
            target="_blank"
            rel="noopener"
          >
            经典版 <ExportOutlined />
          </a>
        </div>
      </header>
      <main className="jc-shell">
        <div className="jc-head">
          <div>
            <h1>{resource ? '服务器资源' : '作业管理中心'}</h1>
            <p>
              {resource
                ? '查看当前账号的作业、队列和节点负载。'
                : '按课题与研究版本跟踪每个算例。批量计算逐点显示。'}
            </p>
          </div>
          <div className="jc-controls">
            <select
              aria-label="工作目录"
              disabled={acting}
              value={scope}
              onChange={(e) => change(e.target.value)}
            >
              <option value="offline">离线 · 示例数据</option>
              {spaces.length > 1 && <option value="all">全部已登记目录</option>}
              {spaces.map((s) => (
                <option key={s.id} value={s.id}>
                  {spaceName(s)}
                </option>
              ))}
            </select>
            {!resource && !demo && (
              <>
                <label>
                  <input type="checkbox" checked={auto} onChange={(e) => watch(e.target.checked)} />每 30 秒
                </label>
                <button className="btn" onClick={() => bump((v) => v + 1)} disabled={busy || acting}>
                  <ReloadOutlined spin={busy} />
                  刷新
                </button>
              </>
            )}
          </div>
        </div>
        {resource ? (
          <section className="jc-panel">
            {!servers.length ? (
              <p className="jc-empty">请在研究项目中连接计算服务器。</p>
            ) : (
              <RemoteJobs
                key={scope}
                servers={servers}
                projectId={workspace?.id}
                projectServerId={workspace?.server_id}
                initialOperation="node_availability"
              />
            )}
          </section>
        ) : (
          <>
            {demo && (
              <div className="jc-demo">
                <ExperimentOutlined />
                <b>仅为演示</b> 下方作业、回执与能量均为示例。选择服务器目录后可查看真实记录。
              </div>
            )}
            {warnings.map((w, i) => (
              <Alert key={i} type="warning" message={w} />
            ))}
            {newLink && (
              <div className="jc-demo">
                新分支已准备，尚未提交。
                <a href={newLink} target="_blank" rel="noopener">
                  核对新算例 <ExportOutlined />
                </a>
              </div>
            )}
            <div className="jc-cards">
              {groups.map((g, i) => (
                <button
                  className={tab === i ? 'active' : ''}
                  key={i}
                  aria-pressed={tab === i}
                  style={{ '--accent': g.color } as React.CSSProperties}
                  onClick={() => {
                    show(i);
                    setStatus('');
                    resetPage();
                  }}
                >
                  <span>{g.name}</span>
                  <strong>{i ? match.filter((r) => group(r) === i).length : match.length}</strong>
                  <g.icon />
                </button>
              ))}
            </div>
            <div className="jc-body">
              <div className="jc-panel">
                <div className="jc-filter">
                  <label>
                    <SearchOutlined />
                    <input
                      aria-label="搜索作业"
                      placeholder="任务、体系、作业号、队列"
                      value={text}
                      onChange={(e) => {
                        search(e.target.value);
                        resetPage();
                      }}
                    />
                  </label>
                  <select
                    aria-label="筛选课题"
                    value={project}
                    onChange={(e) => {
                      projectFilter(e.target.value);
                      resetPage();
                    }}
                  >
                    <option value="">全部课题</option>
                    {projectRows.map(([id, title]) => (
                      <option key={id} value={id}>
                        {title}
                      </option>
                    ))}
                  </select>
                  <select
                    aria-label="计算类型筛选"
                    value={kind}
                    onChange={(e) => {
                      filter(e.target.value);
                      resetPage();
                    }}
                  >
                    <option value="">全部类型</option>
                    {Array.from(new Set(rows.map(type))).map((k) => (
                      <option key={k}>{k}</option>
                    ))}
                  </select>
                  <select
                    aria-label="作业状态筛选"
                    value={status}
                    onChange={(e) => {
                      setStatus(e.target.value);
                      show(0);
                      resetPage();
                    }}
                  >
                    <option value="">全部状态</option>
                    {Object.entries(labels).map(([k, title]) => (
                      <option key={k} value={k}>
                        {title}
                      </option>
                    ))}
                  </select>
                  <button className="jc-link" onClick={clear}>
                    重置
                  </button>
                </div>
                <div className="jc-count">
                  <b>
                    {status ? labels[status as State] : groups[tab].name} · {filtered.length}
                  </b>
                  {busy && <Spin size="small" />}
                  {task && (
                    <button
                      className="jc-link"
                      onClick={() => {
                        clearTask();
                        resetPage();
                      }}
                    >
                      {run ? '仅本次计算 ×' : '仅当前任务 ×'}
                    </button>
                  )}
                  {chosen.length > 0 && (
                    <button
                      className="jc-link jc-danger"
                      disabled={busy || acting || chosen.some((r) => r.space !== chosen[0].space)}
                      onClick={() => perform('cancel', chosen)}
                    >
                      终止所选 ({chosen.length})
                    </button>
                  )}
                  <small>{demo ? '示例工作区' : stampMs ? '查询于 ' + stamp(stampMs) : '等待查询'}</small>
                </div>
                <div className="jc-scroll">
                  <table>
                    <thead>
                      <tr>
                        <th>
                          <input
                            type="checkbox"
                            aria-label="选择本页可终止作业"
                            disabled={!eligible.length || scope === 'all'}
                            checked={!!eligible.length && chosen.length === eligible.length}
                            onChange={(e) => check(e.target.checked ? eligible.map(id) : [])}
                          />
                        </th>
                        <th>任务与版本</th>
                        <th>计算 / 测试点</th>
                        <th>作业号 / 队列</th>
                        <th>计算状态 / 调度</th>
                        <th>离子步</th>
                        <th>准备时间</th>
                      </tr>
                    </thead>
                    <tbody>
                      {entries.map((r) => (
                        <tr
                          key={id(r)}
                          className={row === r ? 'picked' : ''}
                          onClick={() => {
                            pick(id(r));
                            if (matchMedia('(max-width: 1100px)').matches)
                              requestAnimationFrame(() =>
                                document.querySelector('.jc-side')?.scrollIntoView({ block: 'start' }),
                              );
                          }}
                        >
                          <td onClick={(e) => e.stopPropagation()}>
                            <input
                              type="checkbox"
                              aria-label={'选择作业 ' + r.job_id}
                              disabled={!r.can_cancel || scope === 'all'}
                              checked={checked.includes(id(r))}
                              onChange={(e) =>
                                check(
                                  e.target.checked
                                    ? [...checked, id(r)]
                                    : checked.filter((x) => x !== id(r)),
                                )
                              }
                            />
                          </td>
                          <td>
                            <button title={r.task}>{r.task}</button>
                            <small>
                              {r.formula} · V{r.version} · {r.project}
                            </small>
                            <small className="jc-mobile">
                              {type(r)} {r.label}
                            </small>
                            {scope === 'all' && (
                              <small>
                                {serverFor(r.space)?.name} · {spaceMap.get(r.space)?.name}
                              </small>
                            )}
                          </td>
                          <td>
                            <b>{type(r)}</b>
                            <small>
                              {r.label || r.title || (type(r) !== r.profile ? r.profile : '单次计算')}
                            </small>
                          </td>
                          <td>
                            {r.job_id || '—'}
                            <small>
                              {r.queue} · {r.cores} 核
                            </small>
                          </td>
                          <td>
                            <Badge r={r} />
                            {r.job_id && <small>LSF · {r.scheduler || '无当前记录'}</small>}
                            <small className="jc-mobile">{r.job_id || '—'}</small>
                          </td>
                          <td>{r.ionic ?? '—'}</td>
                          <td>{stamp(r.created)}</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
                {!entries.length && (
                  <div className="jc-empty">
                    {busy || !ready
                      ? '正在读取作业…'
                      : rows.length
                        ? '没有匹配的作业，请调整筛选条件。'
                        : warnings.length
                          ? '未取得可显示的记录。'
                          : '此工作目录没有新版算例。生成计算文件后，作业会自动出现在这里。'}
                  </div>
                )}
                <div className="jc-page">
                  <span>
                    第 {current + 1} / {Math.max(1, Math.ceil(filtered.length / pageSize))} 页
                  </span>
                  <button
                    disabled={!current}
                    onClick={() => {
                      paginate(current - 1);
                      check([]);
                    }}
                  >
                    上一页
                  </button>
                  <button
                    disabled={(current + 1) * pageSize >= filtered.length}
                    onClick={() => {
                      paginate(current + 1);
                      check([]);
                    }}
                  >
                    下一页
                  </button>
                </div>
              </div>
              {row ? (
                <Inspector
                  key={id(row)}
                  row={currentDetail ?? row}
                  d={demo ? (row as Detail) : currentDetail}
                  loading={reading}
                  warning={error}
                  disabled={acting || busy || reading || !!error}
                  server={serverFor(row.space)}
                  perform={perform}
                />
              ) : (
                <aside className="jc-side jc-empty">
                  <ApartmentOutlined />
                  选择一条记录查看进度、输出与来源。
                </aside>
              )}
            </div>
          </>
        )}
      </main>
    </div>
  );
}
