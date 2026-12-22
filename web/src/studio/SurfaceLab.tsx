import { useState, useId } from 'react';
import { Alert, Modal, Spin } from 'antd';
import { BranchesOutlined, ExperimentOutlined, ExportOutlined, EyeOutlined } from '@ant-design/icons';
import { ClusterView, clusterOptions, clusterFields, shapeOptions } from './Cluster';
import { api } from '../api';
import type { Item } from './Research';
import './surfaceLab.css';

export const tools = {
  cluster: '自由团簇建模',
  supported: '团簇放到表面',
  slab: '晶面切割',
  layers: '层数收敛',
  vacuum: '真空收敛',
  sites: '吸附位点',
  patterns: '吸附构型',
};
export type Tool = keyof typeof tools;
type Vec = number[];
export type Scene = { cell: Vec[]; sites: [string, number, number, number, boolean][] };
export type ModelRow = {
  box?: number;
  clearance?: number;
  internal_distance?: number;
  cluster_formula?: string;
  title: string;
  formula: string;
  fixed: number;
  atoms: number;
  gap: number;
  area: number;
  layers: number;
  thickness: number;
  shift?: number;
  top?: string;
  bottom?: string;
  added?: number;
  positions?: Vec[];
  distance?: number;
  blocked?: string;
  labels?: string[];
  heights?: Record<string, number>;
  coverage?: number;
  pair_distance?: number;
  slab_distance?: number;
};
export type Preview = {
  stats?: { tried: number; duplicates: number; too_close: number; truncated: boolean; dedup_ops: number };
  fingerprint: string;
  rows: ModelRow[];
  scenes: Scene[];
  terms?: { index: number; top_formula: string; bottom_formula: string; shift: number }[];
  element?: string;
  groups?: string[];
  group?: string;
  selected?: number;
  operations?: number;
  residual?: number;
  polygon?: Vec[];
};
export type Spec = { kind: Tool; [key: string]: unknown };
export type Batch = {
  version: number;
  spec: Spec;
  choices: number[];
  model_digest: string;
  relax?: boolean;
  chemical?: number;
  chemical_source?: string;
  tolerance?: number;
};
const hints = {
  cluster: '沿用所选版本的计算参数。新模型只含团簇，独立放在立方盒中央。几何初猜需弛豫后再比较。',
  supported:
    'u、v 为团簇几何中心的面内分数坐标。高度从衬底最高原子量到团簇最低原子。放置时保留衬底约束与计算参数。',
  slab: '选择三维体相版本。h、k、l 按所选晶胞解释，扩胞会真实增加原子。',
  layers: '从体相切割同一终止面。使用已保存体相参考能的版本可检查双面平均表面能收敛。',
  vacuum: '选择已有表面，保持面内晶格和原子间距不变，调整 c 轴并居中。',
  sites: '选择清洁表面。根据上表面识别顶位、桥位和空心位，每个候选单独放置一个原子。',
  patterns: '勾选同组成的构型，可比较相对能量或一起进行离子弛豫。',
};
const color = (symbol: string) =>
  ({ Ag: '#889db5', P: '#e48638', Cu: '#c37441', H: '#c1d8ec', O: '#c25b62', Ni: '#619e86' })[symbol] ||
  '#7563b7';
const fixed = (n: number) => n.toFixed(3);
export type Overlay = {
  fragments?: Vec[][];
  rotations?: { frac: Vec; order: number }[];
  mirrors?: Vec[][];
  glides?: Vec[][];
  shifts?: Vec[];
  points?: { xy: Vec; active: boolean; label: string }[];
};
export function Diagram({
  overlay,
  scene,
  side,
  polygon,
  added,
}: {
  scene: Scene;
  overlay?: Overlay;
  side: boolean;
  polygon?: Vec[];
  added: number;
}) {
  const id = useId().replace(/:/g, '');
  const [a, b, c] = scene.cell;
  const project = ([u, v]: Vec) => [u * a[0] + v * b[0], u * a[1] + v * b[1]];
  const top = [
    [0, 0],
    [1, 0],
    [1, 1],
    [0, 1],
  ].map(project);
  const corners = side
    ? [
        [Math.min(...top.map((p) => p[0])), 0],
        [Math.max(...top.map((p) => p[0])), 0],
        [Math.max(...top.map((p) => p[0])), c[2]],
        [Math.min(...top.map((p) => p[0])), c[2]],
      ]
    : top;
  const atoms = scene.sites
    .map(([s, x, y, z, locked]) => ({ s, x, y: side ? z : y, z, locked }))
    .sort((a, b) => a.z - b.z);
  const points = [
    ...corners,
    ...atoms.map((p) => [p.x, p.y]),
    ...(!side && polygon ? polygon.map(project) : []),
  ];
  const xs = points.map((p) => p[0]),
    ys = points.map((p) => p[1]);
  const lo = Math.min(...xs),
    hi = Math.max(...ys);
  const w = Math.max(...xs) - lo,
    h = hi - Math.min(...ys);
  const scale = Math.min(486 / w, 254 / h);
  const X = (x: number) => 270 + (x - lo - w / 2) * scale,
    Y = (y: number) => 154 + (hi - y - h / 2) * scale;
  const path = (list: Vec[]) => list.map(([x, y]) => [X(x), Y(y)].join(',')).join(' ');
  const xy = (point: Vec) => {
    const [x, y] = project(point);
    return 'translate(' + X(x) + ' ' + Y(y) + ')';
  };
  const elements = Array.from(new Set(atoms.map((p) => p.s)));
  return (
    <div className="model-plot">
      <svg viewBox="0 0 540 308" role="img" aria-label={side ? '结构侧视图' : '表面俯视图'}>
        <defs>
          {elements.map((s, i) => (
            <radialGradient key={s} id={id + i} cx=".32" cy=".27" r=".76">
              <stop stopColor="#fff" stopOpacity=".95" />
              <stop offset=".38" stopColor={color(s)} />
              <stop offset="1" stopColor={color(s)} stopOpacity=".78" />
            </radialGradient>
          ))}
        </defs>
        <polygon points={path(corners)} stroke="#68829a" strokeWidth="1.3" fill="#e9f3f677" />
        {atoms.map((p, i) => {
          const isNew = i >= atoms.length - added;
          const r = Math.min(isNew ? 12 : 16, Math.max(2, scale * (isNew ? 0.68 : 0.98)));
          return (
            <g key={i}>
              <circle
                cx={X(p.x)}
                cy={Y(p.y)}
                r={r}
                stroke={isNew ? '#ba5418' : p.locked ? '#46546c' : color(p.s)}
                strokeWidth={isNew ? 2 : 1}
                fill={'url(#' + id + elements.indexOf(p.s) + ')'}
              >
                <title>
                  {p.s} · z {fixed(p.z)} Å {p.locked ? '固定' : ''}
                </title>
              </circle>
              {p.locked && <circle cx={X(p.x)} cy={Y(p.y)} r={Math.min(2, r / 3)} fill="#213c53" />}
            </g>
          );
        })}
        {!side && polygon && (
          <polygon points={path(polygon.map(project))} fill="#00a99042" stroke="#008573" strokeWidth="2" />
        )}
        {overlay && !side && (
          <g className="plane-overlay">
            {overlay.fragments?.map((poly, i) => (
              <polygon
                key={'f' + i}
                points={path(poly.map(project))}
                fill="#0caa8133"
                stroke="#008573"
                strokeWidth={2}
              />
            ))}
            {[overlay.mirrors, overlay.glides].map((lines, k) =>
              lines?.map((line, i) => (
                <polyline
                  key={'line' + k + '-' + i}
                  points={path(line.map(project))}
                  stroke={k ? '#c47821' : '#346fd1'}
                  strokeWidth="1.7"
                  strokeDasharray={k ? '5 4' : undefined}
                />
              )),
            )}
            {overlay.shifts?.map((p, i) => (
              <g key={'s' + i}>
                <polyline
                  points={path([[0, 0], p].map(project))}
                  stroke="#9346b4"
                  strokeWidth="1.7"
                  strokeDasharray="3 3"
                />
                <circle transform={xy(p)} r={5} fill="#9346b4" />
              </g>
            ))}
            {overlay.rotations?.map((r, i) => (
              <g key={'r' + i} transform={xy(r.frac)}>
                <circle r={9} fill="#114955" stroke="white" />
                <text textAnchor="middle" y={4} fill="white" fontSize={11}>
                  {r.order}
                </text>
              </g>
            ))}
            {overlay.points?.map((p, i) => (
              <circle
                key={'p' + i}
                transform={xy(p.xy)}
                r={p.active ? 6 : 4}
                stroke="#fff"
                strokeWidth={1.5}
                fill={p.active ? '#df5c1c' : '#287789'}
              >
                <title>{p.label}</title>
              </circle>
            ))}
          </g>
        )}
      </svg>
      <div className="model-key">
        {elements.map((s) => (
          <span key={s}>
            <i style={{ backgroundColor: color(s) }} />
            {s}
          </span>
        ))}
        {atoms.some((p) => p.locked) && <span>● 固定原子</span>}
        {polygon && !side && <span>◇ 不对称单元</span>}
        {overlay?.fragments && <span>◇ 不对称单元</span>}
        {overlay?.points && <span>● 候选点 · 橙色为当前轨道</span>}
        {side && <span>沿 y 投影</span>}
      </div>
    </div>
  );
}

export type ModelProps = {
  item: Item;
  space: string;
  dirty: boolean;
  close: () => void;
  saved: (item: Item) => void;
  created: (items: Item[]) => void;
  calculate: (payload: Batch) => void;
};
export function SurfaceLab({
  preset,
  transfer,
  records = [],
  fromCluster,
  kind,
  item,
  space,
  dirty,
  close,
  saved,
  created,
  calculate,
}: ModelProps & {
  kind: Tool;
  records?: Item[];
  fromCluster?: string;
  transfer?: (version: number, element: string, height: string, minimum: string, xy: number[]) => void;
  preset?: { version: number; spec: Spec; preview: Preview; back: () => void; summary: string };
}) {
  const free = kind === 'cluster',
    supported = kind === 'supported',
    building = free || supported;
  const sources = clusterOptions(records);
  const current = item.versions.at(-1)!;
  const initial = supported
    ? (item.versions
        .slice()
        .reverse()
        .find((v) => v.model_kind === 'surface') ?? current)
    : current;
  const isFreeTask = supported && current.model_kind === 'cluster' && initial.model_kind === 'cluster';
  const [relax, setRelax] = useState(false);
  const cut = kind === 'slab' || kind === 'layers',
    seq = kind === 'layers' || kind === 'vacuum';
  const [version, select] = useState(preset?.version ?? initial.number),
    [busy, wait] = useState(false),
    [error, fail] = useState('');
  const [info, show] = useState<Preview | undefined>(preset?.preview),
    [index, pick] = useState(0),
    [chosen, check] = useState<number[]>(
      preset?.preview.rows
        .flatMap((r, i) => (r.formula === preset.preview.rows[0].formula ? [i] : []))
        .slice(0, 24) ?? [],
    ),
    [side, turn] = useState(cut || kind === 'vacuum' || supported);
  const [branches, links] = useState<Item[]>([]);
  const [params, set] = useState<Record<string, string>>({
    basis: 'conventional',
    h: '1',
    k: '1',
    l: '1',
    layers: '4',
    fixed: '2',
    vacuum: '12',
    a: '2',
    b: '2',
    termination: '1',
    values: kind === 'layers' ? '4, 5, 6, 7' : '10, 12, 15, 18',
    element: 'P',
    height: '2',
    minimum: '1.5',
    scope: 'all',
    depth: '2',
    tolerance: '0.05',
    u: '0',
    v: '0',
    group: '',
    ...(building
      ? clusterFields(
          supported,
          current.cluster_settings,
          fromCluster ||
            (supported && current.model_kind === 'cluster' ? item.id + '-' + current.number : undefined),
        )
      : {}),
  });
  const [units, limit] = useState('10'),
    [mu, chemical] = useState(''),
    [source, label] = useState('');
  const [terms, choices] = useState<Preview['terms']>();
  const row = info?.rows[index];
  const mixed =
    !!preset && !!info && chosen.some((i) => info.rows[i].formula !== info.rows[chosen[0]].formula);
  const reset = () => {
    show(undefined);
    fail('');
    check([]);
    pick(0);
  };
  function update(k: string, v: string) {
    reset();
    const state = { ...params, [k]: v };
    if (['h', 'k', 'l', 'basis', 'version', 'vacuum'].includes(k)) {
      state.termination = '1';
      choices(undefined);
    }
    if (k === 'count') state.shape = 'all';
    if (k === 'version' && free)
      Object.assign(state, clusterFields(false, item.versions[+v - 1].cluster_settings));
    set(state);
  }
  const input = (k: string, title: string, step = '1') => (
    <label>
      {title}
      <input
        aria-label={title}
        value={params[k]}
        type="number"
        step={step}
        onChange={(e) => update(k, e.target.value)}
      />
    </label>
  );
  const dropdown = (k: string, title: string, values: string[][]) => (
    <label>
      {title}
      <select aria-label={title} value={params[k]} onChange={(e) => update(k, e.target.value)}>
        {values.map(([k, title]) => (
          <option key={k} value={k}>
            {title}
          </option>
        ))}
      </select>
    </label>
  );
  function specification(): Spec {
    const n = (key: string) => {
      if (!params[key].trim() || !Number.isFinite(+params[key])) throw Error('请填写完整参数。');
      return +params[key];
    };
    if (preset) return preset.spec;
    const spec: Spec = { kind };
    if (building) {
      const source =
        supported && params.from ? sources.find((s) => s.id === params.from)?.source : undefined;
      if (supported && params.from && !source) throw Error('该团簇版本不可用，请重新选择。');
      const edge = n('edge');
      if (!source && (edge < 0.5 || edge > 5)) throw Error('请输入 0.5 至 5 Å 的初始最近邻距离。');
      if (free && (n('vacuum') < 6 || n('vacuum') > 100)) throw Error('请输入 6 至 100 Å 的真空间隔。');
      if (
        supported &&
        ([n('u'), n('v')].some((x) => x < 0 || x > 1) ||
          Math.abs(n('angle')) > 360 ||
          n('height') <= 0 ||
          n('height') > 30 ||
          n('minimum') <= 0 ||
          n('minimum') > 10)
      )
        throw Error('u、v 取 0 到 1，转角取 ±360° 内，高度与间距须为正值且分别不超过 30 和 10 Å。');
      return {
        kind,
        cluster: {
          ...(source ? { source } : { count: n('count'), shape: params.shape, edge }),
          angle: supported ? n('angle') : 0,
        },
        ...(!source ? { element: params.element.trim() } : {}),
        ...(free
          ? { vacuum: n('vacuum') }
          : { seed: [n('u'), n('v')], height: n('height'), minimum: n('minimum') }),
      };
    }
    if (cut)
      Object.assign(spec, {
        hkl: ['h', 'k', 'l'].map(n),
        basis: params.basis,
        repeat: [n('a'), n('b')],
        fixed: n('fixed'),
        termination: n('termination'),
        vacuum: n('vacuum'),
      });
    if (kind === 'slab') spec.layers = n('layers');
    if (seq)
      spec.values = params.values
        .trim()
        .split(/[,，;；\s]+/)
        .map(Number);
    if (kind === 'sites')
      Object.assign(spec, { height: n('height'), element: params.element.trim(), minimum: n('minimum') });
    return spec;
  }
  const batch = (): Batch => ({
    version,
    spec: specification(),
    model_digest: info!.fingerprint,
    choices: chosen,
  });
  function submitBatch() {
    try {
      const data = batch();
      if (seq) {
        if (!(Number(units) > 0 && Number.isFinite(+units))) throw Error('收敛阈值必须为正数。');
        data.tolerance = +units;
      }
      if (kind === 'sites' && mu.trim()) {
        if (!Number.isFinite(+mu) || !source.trim()) throw Error('请填写参考能和来源。');
        data.chemical = +mu;
        data.chemical_source = source.trim();
      }
      calculate({ ...data, relax });
    } catch (e) {
      fail((e as Error).message);
    }
  }
  async function perform(action: 'preview' | 'version' | 'branch') {
    if (busy) return;
    wait(true);
    fail('');
    let popup: Window | null = null;
    try {
      if (action === 'branch' && chosen.length === 1) {
        popup = window.open('about:blank', '_blank');
        if (popup) {
          popup.opener = null;
          popup.document.body.textContent = '正在保存独立分支…';
        }
      }
      const body =
        action === 'preview'
          ? { action: 'model_preview', version, spec: specification() }
          : {
              action: 'model_save',
              expected: item.revision,
              branches: action === 'branch',
              ...batch(),
              choices: action === 'version' ? [index] : chosen,
            };
      const res = await api('/studio/' + space + '/runs', { ...body, target: item.id });
      if (action === 'preview') {
        show(res);
        choices(res.terms);

        pick(0);
        check(res.rows.flatMap((r: ModelRow, i: number) => (r.blocked ? [] : [i])).slice(0, 24));
      } else if (action === 'version') {
        saved(res.item);
        close();
      } else {
        created(res.branches);
        links(res.branches);
        if (popup) {
          popup.location.replace(url(res.branches[0]));
          close();
        }
      }
    } catch (e) {
      popup?.close();
      fail((e as Error).message);
    } finally {
      wait(false);
    }
  }
  const url = (t: Item) => '/?space=' + encodeURIComponent(space) + '&node=' + t.id;
  const disable = busy || dirty || !chosen.length || item.status !== 'active';
  return (
    <Modal
      centered
      open
      width={1010}
      title={tools[kind] + ' · ' + item.name}
      onCancel={() => !busy && close()}
      maskClosable={false}
      footer={null}
    >
      {isFreeTask ? (
        <div className="model-links">
          <b>选择要放置 {current.formula} 的衬底任务</b>
          <p>
            以下链接会在新网页打开所选任务，使用其最近的清洁表面版本和本页已保存的 V{current.number}{' '}
            团簇。也可以直接在自己的衬底任务里选择「团簇放到表面」。
          </p>
          {records
            .filter((r) => r.status === 'active' && r.versions.some((v) => v.model_kind === 'surface'))
            .map((r) => (
              <a
                key={r.id}
                href={url(r) + '&cluster=' + item.id + '-' + current.number}
                target="_blank"
                rel="noopener"
              >
                {r.name} <ExportOutlined />
              </a>
            ))}
          {!records.some(
            (r) => r.status === 'active' && r.versions.some((v) => v.model_kind === 'surface'),
          ) && <p>还没有保存过清洁表面，可在同一工作区添加 Ag (111) 清洁表面示例。</p>}
        </div>
      ) : branches.length ? (
        <div className="model-links">
          <b>已保存 {branches.length} 个独立分支</b>
          <p>原任务保留在当前窗口。点击名称在新标签页打开。</p>
          {branches.map((t) => (
            <a key={t.id} target="_blank" rel="noopener" href={url(t)}>
              {t.name}
              <ExportOutlined />
            </a>
          ))}
        </div>
      ) : (
        <div className="model-lab">
          <fieldset disabled={busy}>
            <label>
              {free ? '继承参数的版本' : supported ? '衬底版本' : '输入版本'}
              <select
                disabled={!!preset}
                aria-label="输入版本"
                value={version}
                onChange={(e) => {
                  select(+e.target.value);
                  update('version', e.target.value);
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
            {supported &&
              dropdown('from', '团簇来源', [
                ['', '新建几何构型'],
                ...(params.from && !sources.some((s) => s.id === params.from)
                  ? [[params.from, '来源不可用，请重新选择']]
                  : []),
                ...sources.map((s) => [s.id, s.label]),
              ])}
            {supported && item.versions[version - 1].model_kind === 'adsorption' && (
              <small>此版本已有吸附物。继续放置会保留它们，高度按当前最高原子计算。</small>
            )}
            {building && !(supported && params.from) && (
              <>
                <div className="model-cols">
                  <label>
                    元素
                    <input
                      aria-label="团簇元素"
                      maxLength={2}
                      value={params.element}
                      onChange={(e) => update('element', e.target.value)}
                    />
                  </label>
                  {dropdown(
                    'count',
                    '原子数',
                    [2, 3, 4, 5, 6].map((n) => [String(n), String(n)]),
                  )}
                </div>
                {dropdown('shape', '初始构型', shapeOptions(+params.count))}
                {input('edge', '初始最近邻距离 (Å)', 'any')}
              </>
            )}
            {free && (
              <>
                {input('vacuum', '最小真空间隔 (Å)', 'any')}
                <small>沿三个晶轴，团簇外缘与相邻周期像之间的最小空隙。默认 15 Å 仅供试用。</small>
              </>
            )}
            {supported && (
              <>
                <div className="model-cols">
                  {input('u', '中心 u', 'any')}
                  {input('v', '中心 v', 'any')}
                </div>
                <div className="model-cols">
                  {input('height', '底部高度 (Å)', 'any')}
                  {input('angle', '转角 (°)', 'any')}
                </div>
                {input('minimum', '最小外部间距 (Å)', 'any')}
                <small>外部间距检查衬底和相邻晶胞中的团簇。</small>
              </>
            )}
            {cut && (
              <>
                {dropdown('basis', '晶面指数基准', [
                  ['conventional', '标准常规晶胞'],
                  ['input', '输入晶胞'],
                ])}
                <div className="model-cols">
                  {['h', 'k', 'l'].map((k) => (
                    <div key={k}>{input(k, k)}</div>
                  ))}
                </div>
                {dropdown(
                  'termination',
                  '终止面',
                  terms?.map((t) => [
                    String(t.index),
                    'T' +
                      t.index +
                      ' · ' +
                      t.top_formula +
                      ' / ' +
                      t.bottom_formula +
                      ' · ' +
                      t.shift.toFixed(3),
                  ]) || [['1', '预览后列出可选终止面']],
                )}
                <div className="model-cols">
                  {input('a', 'a 方向扩胞')}
                  {input('b', 'b 方向扩胞')}
                </div>
                <div className="model-cols">
                  {kind === 'slab' && input('layers', '总层数')}
                  {input('fixed', '固定底层数')}
                  {input('vacuum', '真空 (Å)', 'any')}
                </div>
              </>
            )}
            {seq && (
              <label>
                {kind === 'layers' ? '层数序列' : '真空序列 (Å)'}
                <input
                  aria-label="扫描序列"
                  value={params.values}
                  onChange={(e) => update('values', e.target.value)}
                />
              </label>
            )}
            {kind === 'sites' && (
              <>
                <label>
                  吸附元素
                  <input value={params.element} onChange={(e) => update('element', e.target.value)} />
                </label>
                <div className="model-cols">
                  {input('height', '离表面高度 (Å)', 'any')}
                  {input('minimum', '最小间距 (Å)', 'any')}
                </div>
              </>
            )}
            <small>{hints[kind]}</small>
            {kind === 'sites' && transfer && info?.element && row?.positions && (
              <button
                className="btn"
                onClick={() =>
                  transfer(version, info.element!, params.height, params.minimum, row.positions![0])
                }
              >
                用当前位点生成对称构型
              </button>
            )}
            {preset ? (
              <>
                <p>{preset.summary}</p>
                {info?.stats && (
                  <div className="pattern-stats">
                    <b>保留 {info.rows.length} 个候选</b>
                    <p>
                      检查 {info.stats.tried} 组 · 间距排除 {info.stats.too_close} 组 · 去重{' '}
                      {info.stats.duplicates} 组
                    </p>
                    <p>去重采用 {info.stats.dedup_ops} 个操作，依据完整衬底及约束。</p>
                    {info.stats.truncated && <strong>已达输出或搜索上限，只展示部分构型。</strong>}
                  </div>
                )}
                {preset && info && row && (
                  <div className="pattern-method">
                    <label>
                      计算方式
                      <select
                        value={relax ? 'relax' : 'static'}
                        onChange={(e) => setRelax(e.target.value === 'relax')}
                      >
                        <option value="static">静态初筛</option>
                        <option value="relax">批量弛豫</option>
                      </select>
                    </label>
                    <button
                      className="btn"
                      onClick={() =>
                        check(
                          info.rows.flatMap((r, i) => (r.formula === row.formula ? [i] : [])).slice(0, 24),
                        )
                      }
                    >
                      勾选同组成
                    </button>
                    <button className="btn" onClick={() => check([])}>
                      清空勾选
                    </button>
                  </div>
                )}
                <button className="btn" onClick={preset.back}>
                  返回调整方案
                </button>
              </>
            ) : (
              <button className="btn primary" onClick={() => perform('preview')}>
                <EyeOutlined />
                预览结构
              </button>
            )}
          </fieldset>
          <section>
            {dirty && <Alert type="warning" message="当前预览使用已保存的结构。请先保存编辑器中的修改。" />}
            {error && <Alert type="error" message={error} />}
            {busy && <Spin />}
            {!info && !busy && (
              <div className="model-blank">
                <ExperimentOutlined />
                <b>{tools[kind]}</b>
                <p>点击左侧预览，核对结构后可保存新版本或创建独立分支。</p>
              </div>
            )}
            {info && row && (
              <>
                <div className="model-heading">
                  <b>
                    {row.title}
                    {!free && ' · ' + row.formula}
                  </b>
                  {!free && (
                    <div className="tabs-r">
                      {['俯视', '侧视'].map((t, i) => (
                        <button key={t} className={side === !!i ? 'sel' : ''} onClick={() => turn(!!i)}>
                          {t}
                        </button>
                      ))}
                    </div>
                  )}
                </div>
                {free ? (
                  <ClusterView scene={info.scenes[index]} edge={row.internal_distance!} />
                ) : (
                  <Diagram
                    scene={info.scenes[index]}
                    side={side}
                    added={row.added || 0}
                    polygon={
                      info.group === 'p1' ||
                      (preset?.spec.pattern && (preset.spec.pattern as { mode: string }).mode === 'direct')
                        ? undefined
                        : info.polygon
                    }
                  />
                )}
                <div className="model-stats">
                  <span>
                    {row.atoms} 原子 · {row.fixed} 固定
                  </span>
                  {free ? (
                    <>
                      <span>盒边长 {fixed(row.box!)} Å</span>
                      <span>最小真空 {fixed(row.clearance!)} Å</span>
                      <span>最近邻 {fixed(row.internal_distance!)} Å</span>
                    </>
                  ) : (
                    <>
                      <span>面积 {fixed(row.area)} Å²</span>
                      <span>真空 {fixed(row.gap)} Å</span>
                      <span>
                        {row.distance != null
                          ? '最近 ' + fixed(row.distance) + ' Å'
                          : '厚度 ' + fixed(row.thickness) + ' Å'}
                      </span>
                    </>
                  )}
                </div>
                {supported && (
                  <p>
                    团簇 {row.cluster_formula} · 内部最近邻 {fixed(row.internal_distance!)} Å · 距衬底最近{' '}
                    {fixed(row.slab_distance!)} Å
                  </p>
                )}
                {row.coverage != null && (
                  <p>
                    新增 {row.added} 个 · 覆盖度 {fixed(row.coverage)} ML（按顶层原子数） · 衬底间距{' '}
                    {fixed(row.slab_distance!)} Å · 吸附原子间距 {fixed(row.pair_distance!)} Å
                  </p>
                )}
                {row.top && (
                  <p>
                    上表面 {row.top}　下表面 {row.bottom}　终止面位移 {row.shift}
                  </p>
                )}
                {row.blocked && <Alert type="warning" message={row.blocked} />}
                {info.rows.length > 1 && (
                  <>
                    <p>
                      {building
                        ? '点击名称查看当前构型，勾选可分别创建独立分支。'
                        : '点击名称查看并保存当前候选。勾选用于批量建分支或计算，最多 24 个。'}
                    </p>
                    <div className="model-options">
                      {info.rows.map((r, i) => (
                        <div key={i} className={index === i ? 'picked' : ''}>
                          <input
                            type="checkbox"
                            aria-label={'选择候选 ' + (i + 1)}
                            checked={chosen.includes(i)}
                            disabled={busy || !!r.blocked}
                            onChange={(e) =>
                              check(e.target.checked ? [...chosen, i] : chosen.filter((v) => v !== i))
                            }
                          />
                          <button onClick={() => pick(i)}>
                            {r.title}
                            <small>{r.blocked ? '距离过近' : r.atoms + ' 原子'}</small>
                          </button>
                        </div>
                      ))}
                    </div>
                  </>
                )}
                {row.positions && (
                  <details>
                    <summary>
                      {supported
                        ? row.cluster_formula + ' · ' + row.added + ' 个原子'
                        : '新增 ' + row.added + ' 个 ' + info.element}{' '}
                      · 面内分数坐标
                    </summary>
                    {row.positions.map((p, i) => (
                      <code key={i}>
                        {row.labels?.[i]}　{p.map((x) => x.toFixed(5)).join('　')}
                        {row.heights && row.labels ? '　高度 ' + row.heights[row.labels[i]] + ' Å' : ''}
                      </code>
                    ))}
                  </details>
                )}
                {seq && (
                  <label className="model-threshold">
                    相邻差阈值 (mJ/m²)
                    <input
                      type="number"
                      min="0"
                      step="any"
                      value={units}
                      onChange={(e) => limit(e.target.value)}
                    />
                    末尾连续两次达标
                  </label>
                )}
                {kind === 'sites' && (
                  <details>
                    <summary>可选 · 输入单个 {info.element} 的参考能以计算吸附能</summary>
                    <p>需先在清洁表面保存静态能量。留空只比较各位点的相对能量。</p>
                    <div className="model-cols">
                      <input
                        type="number"
                        step="any"
                        placeholder="参考能 (eV/atom)"
                        aria-label="吸附原子参考能"
                        value={mu}
                        onChange={(e) => chemical(e.target.value)}
                      />
                      <input
                        placeholder="来源与计算条件"
                        value={source}
                        onChange={(e) => label(e.target.value)}
                      />
                    </div>
                  </details>
                )}
                {mixed && <p>批量计算需选择相同组成。仍可为不同组成分别创建分支。</p>}
                <div className="run-buttons">
                  <button
                    className="btn"
                    disabled={busy || dirty || !!row.blocked || item.status !== 'active'}
                    onClick={() => perform('version')}
                  >
                    {info.rows.length > 1 ? '保存当前为新版本' : '保存为新版本'}
                  </button>
                  <button
                    className="btn"
                    disabled={disable || chosen.length > 24}
                    onClick={() => perform('branch')}
                  >
                    <BranchesOutlined />
                    创建分支 ({chosen.length})
                  </button>
                  {(seq || kind === 'sites' || preset) && (
                    <button
                      className="btn primary"
                      disabled={disable || !!mixed || chosen.length > 24 || (seq && chosen.length < 3)}
                      onClick={submitBatch}
                    >
                      预览批量计算
                    </button>
                  )}
                </div>
              </>
            )}
          </section>
        </div>
      )}
    </Modal>
  );
}
