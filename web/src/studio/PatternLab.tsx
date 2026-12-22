import { useEffect, useRef, useState } from 'react';
import { Alert, Modal, Spin } from 'antd';
import { ArrowRightOutlined, ReloadOutlined } from '@ant-design/icons';
import { api } from '../api';
import { SurfaceLab, Diagram, type Scene, type Preview, type ModelProps, type Spec } from './SurfaceLab';
import './patterns.css';

export const stages = ['平面群识别', '对称操作', '不对称单元', '同晶胞子群', '候选点生成', '构型枚举'];
const families: Record<string, string> = {
  top: '顶位',
  bridge: '桥位',
  fcc_hollow: 'FCC 空心位',
  hcp_hollow: 'HCP 空心位',
  hollow: '其他空心位',
};
const pools: Record<string, string> = {
  physical: '物理吸附位点',
  grid: '沿晶格的规则网格',
  special: '特殊位置与边界',
  custom: '自定义分数坐标',
};
const latticeNames: Record<string, string> = {
  hexagonal: '六方',
  square: '正方',
  rectangular: '矩形',
  centered_rectangular: '中心矩形',
  oblique: '斜方',
};
type Entry = { key: string; family: string; size: number; xy: number[]; points: number[][] };
type Report = {
  scene: Scene;
  fingerprint: string;
  parent: string;
  group: string;
  recommended: string;
  groups: string[];
  selected: number;
  residual: number;
  rms: number;
  checks: { group: string; confirmed: boolean; count: number }[];
  subgroups: {
    group: string;
    index_in_parent: number;
    operation_count: number;
    basis_orientation: string;
  }[];
  symbols: {
    rotation_centers: { frac: number[]; order: number }[];
    mirror_lines: { segment_frac: number[][] }[];
    glide_lines: { segment_frac: number[][] }[];
  };
  transforms: { name: string; matrix: number[][]; offset: number[] }[];
  translations: number[][];
  operations: number;
  fragments: number[][][];
  polygon: number[][];
  fraction: number;
  origin: number[];
  orientation: string;
  lattice: { family: string; a_A: number; b_A: number; angle_deg: number };
  pool?: Entry[];
  seed_count: number;
  rejected: number;
  grid?: number[];
};
export type Recipe = {
  kind: 'patterns';
  scope: string;
  depth: number;
  tolerance: number;
  group: string;
  height: number;
  minimum: number;
  pattern: {
    mode: 'surface' | 'direct';
    subgroup: string;
    internal: boolean;
    z_tolerance: number;
    layer_tolerance: number;
    elements: string[];
    pool: string;
    spacing: number;
    families: string[];
    seeds: number[][];
    allowed: string[];
    composition: Record<string, number>;
    heights?: Record<string, number>;
    occupancy: string;
    pair_minimum: number;
    dedup: boolean;
    limit: number;
  };
};
export type RecipeRecord = {
  spec: Recipe;
  source_digest: string;
  analysis?: { group: string; operations: number; origin: number[]; residual?: number };
};
type Form = Record<string, string>;
export type Memory = Record<string, Form>;
const fmt = (a: number[]) => a.map((v) => v.toFixed(4)).join(', ');
const split = (v: string) =>
  v
    .trim()
    .split(/[，,、\s]+/)
    .filter(Boolean);
const init = (direct: boolean, saved?: RecipeRecord, same = false): Form => {
  const s = saved?.spec,
    p = s?.pattern;
  const aligned = same && p?.mode === (direct ? 'direct' : 'surface');
  return {
    ...Object.fromEntries(Object.entries(p?.heights ?? {}).map(([el, h]) => ['height_' + el, String(h)])),
    scope: s?.scope ?? 'all',
    depth: String(s?.depth ?? 2),
    tolerance: String(s?.tolerance ?? 0.05),
    z: String(p?.z_tolerance ?? 0.05),
    layer: String(p?.layer_tolerance ?? 0.2),
    elements: same ? (p?.elements.join(' ') ?? '') : '',
    group: aligned ? (s?.group ?? '') : '',
    subgroup: aligned ? (p?.subgroup ?? '') : '',
    internal: aligned && p?.internal ? '1' : '0',
    pool: p?.pool ?? 'physical',
    spacing: String(p?.spacing ?? 2),
    families: (p?.families ?? Object.keys(families)).join(' '),
    seeds: p?.seeds.length ? p.seeds.map((v) => v.join(' ')).join('\n') : '0 0',
    allowed: aligned ? (p?.allowed.join(' ') ?? '') : '',
    composition: p
      ? Object.entries(p.composition)
          .map(([el, n]) => el + ' ' + n)
          .join(', ')
      : direct
        ? 'P 2'
        : 'P 1',
    occupancy: direct ? 'atoms' : (p?.occupancy ?? 'orbit'),
    height: String(s?.height ?? 2),
    minimum: String(s?.minimum ?? 1.5),
    pair: String(p?.pair_minimum ?? 1.8),
    dedup: p?.dedup === false ? '0' : '1',
    limit: String(p?.limit ?? 12),
  };
};
function recipe(f: Form, direct: boolean): Recipe {
  const n = (k: string, min: number, max: number, integer = false) => {
    const x = Number(f[k]);
    if (!f[k]?.trim() || !Number.isFinite(x) || x < min || x > max || (integer && !Number.isInteger(x)))
      throw Error('请检查数值范围 ' + min + ' 至 ' + max + (integer ? '，需为整数。' : '。'));
    return x;
  };
  const composition: Record<string, number> = {};
  for (const piece of f.composition.trim().split(/[,，、;；]+/)) {
    const m = piece.trim().match(/^([A-Z][a-z]?)\s*(\d*)$/);
    if (!m || composition[m[1]] || +(m[2] || 1) < 1)
      throw Error('每种元素填写一次，用逗号分隔，例如 P 2, O 1。');
    composition[m[1]] = +(m[2] || 1);
  }
  if (Object.keys(composition).length > 5 || Object.values(composition).reduce((a, b) => a + b, 0) > 48)
    throw Error('最多 5 种元素、48 个新增原子。');
  if (
    f.occupancy === 'orbit' &&
    (Object.keys(composition).length !== 1 || Object.values(composition)[0] !== 1)
  )
    throw Error('单轨道只填一个元素，如 P。需要指定数量时请选择按原子数。');
  const seeds =
    f.pool === 'custom'
      ? f.seeds
          .trim()
          .split(/[;；\n]+/)
          .map((line) => {
            const xy = split(line).map(Number);
            if (xy.length !== 2 || xy.some((v) => !Number.isFinite(v) || v < 0 || v > 1))
              throw Error('每行输入两个 0 到 1 之间的分数坐标。');
            return xy;
          })
      : [];
  return {
    kind: 'patterns',
    scope: f.scope,
    depth: n('depth', 1, 64, true),
    tolerance: n('tolerance', 0.000001, 0.5),
    group: f.group,
    height: n('height', 0.001, 30),
    minimum: n('minimum', 0.001, 10),
    pattern: {
      mode: direct ? 'direct' : 'surface',
      subgroup: f.subgroup,
      internal: f.internal === '1',
      z_tolerance: n('z', 0.000001, 0.5),
      layer_tolerance: n('layer', 0.001, 1),
      elements: split(f.elements),
      pool: f.pool,
      spacing: n('spacing', 0.3, 50),
      families: split(f.families),
      seeds,
      allowed: split(f.allowed),
      composition,
      heights:
        Object.keys(composition).length > 1
          ? Object.fromEntries(
              Object.keys(composition)
                .filter((el) => f['height_' + el]?.trim())
                .map((el) => [el, n('height_' + el, 0.001, 30)]),
            )
          : {},
      occupancy: f.occupancy,
      pair_minimum: n('pair', 0.001, 20),
      limit: n('limit', 1, 48, true),
      dedup: f.dedup === '1',
    },
  };
}
export function transferSite(
  item: ModelProps['item'],
  memory: Memory,
  v: number,
  element: string,
  height: string,
  minimum: string,
  xy: number[],
) {
  const key = item.id + '-' + v + '-false',
    src = item.versions[v - 1];
  const previous =
    memory[key] ?? init(false, src.pattern_settings, src.digest === src.pattern_settings?.source_digest);
  memory[key] = {
    ...previous,
    pool: 'custom',
    seeds: xy.join(' '),
    allowed: '',
    composition: element,
    occupancy: 'orbit',
    height,
    minimum,
  };
}
export function PatternLab({
  start,
  memory,
  initial,
  ...props
}: ModelProps & { start: number; memory: Memory; initial?: number }) {
  const { item, dirty, space, close, saved } = props;
  const [direct, normal] = useState(start < 0),
    [step, go] = useState(start < 0 ? 4 : start);
  const [version, select] = useState(initial ?? item.versions.length);
  const source = item.versions[version - 1];
  const record = source.pattern_settings;
  const key = (v: number, d: boolean) => item.id + '-' + v + '-' + d;
  function restore(v: number, d: boolean) {
    const src = item.versions[v - 1];
    return (
      memory[key(v, d)] ?? init(d, src.pattern_settings, src.digest === src.pattern_settings?.source_digest)
    );
  }
  const [f, set] = useState(() => restore(version, direct));
  const [info, show] = useState<Report>(),
    [preview, display] = useState<Preview>();
  const [busy, wait] = useState(false),
    [error, fail] = useState(''),
    [active, pick] = useState(0);
  const [layers, toggle] = useState([true, true, true, false]);
  const endpoint = '/studio/' + space + '/runs';
  const held = useRef(false);
  const wanted = split(f.allowed);
  const symbols = Array.from(new Set(f.composition.match(/[A-Z][a-z]?/g) ?? [])).slice(0, 5);
  const heightSummary =
    symbols.length > 1
      ? symbols.map((el) => el + ' ' + (f['height_' + el] || f.height) + ' Å').join(' / ')
      : f.height + ' Å';
  const update = (k: string, value: string) => {
    const next = { ...f, [k]: value };
    if (['scope', 'depth', 'tolerance', 'z', 'layer', 'elements'].includes(k)) {
      next.group = '';
      next.subgroup = '';
    }
    if (k === 'group') next.subgroup = '';
    if (
      !k.startsWith('height_') &&
      !['composition', 'occupancy', 'pair', 'limit', 'dedup', 'minimum', 'allowed'].includes(k)
    ) {
      next.allowed = '';
      pick(0);
      if (['pool', 'spacing', 'families', 'height', 'seeds'].includes(k)) {
        show(info && { ...info, pool: undefined });
      } else show(undefined);
    }
    if (k === 'occupancy' && value === 'orbit')
      next.composition = f.composition.match(/[A-Z][a-z]?/)?.[0] ?? 'P';
    memory[key(version, direct)] = next;
    set(next);
    fail('');
  };
  async function run(action: string, form = f, v = version, d = direct) {
    if (held.current) return;
    held.current = true;
    wait(true);
    fail('');
    try {
      const spec = recipe(form, d);
      const ask = (action: string, extra = {}) =>
        api(endpoint, { target: item.id, version: v, action, spec, ...extra });
      if (action === 'pattern_save') {
        const verified = await ask(step >= 4 ? 'pattern_pool' : 'pattern_info');
        const result = await ask(action, { expected: item.revision, model_digest: verified.fingerprint });
        saved(result.item);
        close();
      } else {
        const result = await ask(action);
        if (action === 'model_preview') display(result);
        else {
          show(result);
          pick(0);
        }
      }
    } catch (e) {
      fail((e as Error).message);
    } finally {
      held.current = false;
      wait(false);
    }
  }
  const switchStep = (i: number) => {
    go(i);
    fail('');
    if (!info || (i >= 4 && !info.pool)) void run(i >= 4 ? 'pattern_pool' : 'pattern_info');
  };
  useEffect(() => {
    void run(step >= 4 ? 'pattern_pool' : 'pattern_info');
  }, []);
  const setVersion = (v: number) => {
    const temp = restore(v, direct);
    select(v);
    set(temp);
    show(undefined);
    void run(step >= 4 ? 'pattern_pool' : 'pattern_info', temp, v);
  };
  function changeDirection() {
    const temp = { ...f, group: '', subgroup: '', internal: '0', allowed: '', occupancy: 'atoms' };
    const d = !direct;
    normal(d);
    set(temp);
    memory[key(version, d)] = temp;
    show(undefined);
    go(4);
    void run('pattern_pool', temp, version, d);
  }
  const num = (k: string, title: string, integer = false) => (
    <label>
      {title}
      <input
        type="number"
        aria-label={title}
        value={f[k]}
        step={integer ? '1' : 'any'}
        onChange={(e) => update(k, e.target.value)}
      />
    </label>
  );
  const selectField = (k: string, title: string, options: Record<string, string>) => (
    <label>
      {title}
      <select aria-label={title} value={f[k]} onChange={(e) => update(k, e.target.value)}>
        {Object.entries(options).map(([value, name]) => (
          <option value={value} key={value}>
            {name}
          </option>
        ))}
        {f[k] && !(f[k] in options) && <option value={f[k]}>{f[k]}</option>}
      </select>
    </label>
  );
  const flag = (k: string, title: string) => (
    <label className="pt-check">
      <input
        type="checkbox"
        checked={f[k] === '1'}
        onChange={(e) => update(k, e.target.checked ? '1' : '0')}
      />
      {title}
    </label>
  );
  const pool = info?.pool;
  const visible = step >= 4;
  const overlay = info && {
    fragments: direct ? undefined : info.fragments,
    rotations: !visible && layers[0] ? info.symbols.rotation_centers : undefined,
    mirrors: !visible && layers[1] ? info.symbols.mirror_lines.map((r) => r.segment_frac) : undefined,
    glides: !visible && layers[2] ? info.symbols.glide_lines.map((r) => r.segment_frac) : undefined,
    shifts: !visible && layers[3] ? info.translations.slice(1) : undefined,
    points: visible
      ? pool?.flatMap((r, i) =>
          r.points.map((xy) => ({ xy, label: r.family + ' ' + fmt(xy), active: i === active })),
        )
      : undefined,
  };
  if (preview)
    return (
      <SurfaceLab
        {...props}
        kind="patterns"
        preset={{
          preview,
          version,
          spec: recipe(f, direct),
          back: () => display(undefined),
          summary:
            (direct ? '自由吸附' : preview.group + ' 对称吸附') +
            ' · ' +
            f.composition +
            ' · 高度 ' +
            heightSummary +
            ' · ' +
            pools[f.pool],
        }}
      />
    );
  const allowed = (r: Entry) => !wanted.length || wanted.includes(r.key);
  const title = direct ? '多原子与共吸附' : '对称性研究';
  return (
    <Modal
      open
      centered
      width={1080}
      title={title + ' · ' + item.name}
      footer={null}
      onCancel={() => !busy && close()}
      maskClosable={false}
    >
      <div className="pattern-lab">
        <div className="pattern-nav">
          {stages.map((name, i) =>
            direct && i < 4 ? null : (
              <button
                key={i}
                className={step === i ? 'current' : ''}
                disabled={busy}
                onClick={() => switchStep(i)}
              >
                <span>0{i + (direct ? -3 : 1)}</span>
                {name}
              </button>
            ),
          )}
        </div>
        <div className="model-lab">
          <fieldset disabled={busy}>
            <label>
              输入版本
              <select value={version} aria-label="输入版本" onChange={(e) => setVersion(+e.target.value)}>
                {item.versions
                  .slice()
                  .reverse()
                  .map((v) => (
                    <option key={v.number} value={v.number}>
                      V{v.number} · {v.formula} {v.title}
                    </option>
                  ))}
              </select>
            </label>
            {record && (
              <small>
                {record.source_digest === source.digest
                  ? '沿用已保存方案，按当前版本重新核验。'
                  : '结构已改变。沿用建模参数，重新识别群与位点。'}
              </small>
            )}
            {!visible && (
              <>
                {selectField('scope', '识别范围', { all: '整块薄膜', top: '最上层', layers: '顶部若干层' })}
                {f.scope === 'layers' && num('depth', '参与层数', true)}
                <div className="model-cols">
                  {num('tolerance', '面内容差 (Å)')}
                  {num('z', '高度容差 (Å)')}
                </div>
                <details>
                  <summary>分层与元素筛选</summary>
                  {num('layer', '分层容差 (Å)')}
                  <label>
                    限定元素
                    <input
                      placeholder="留空使用全部元素"
                      value={f.elements}
                      onChange={(e) => update('elements', e.target.value)}
                    />
                  </label>
                </details>
                {selectField('group', '母群', {
                  '': '自动识别',
                  ...Object.fromEntries((info?.groups ?? []).map((g) => [g, g])),
                })}
                {selectField('subgroup', '目标子群', {
                  '': '沿用母群',
                  ...Object.fromEntries(
                    (info?.subgroups ?? []).map((s) => [s.group, s.group + ' · 指数 ' + s.index_in_parent]),
                  ),
                })}
                {flag('internal', '保留衬底内部平移')}
                <small>
                  {f.internal === '1'
                    ? '按内平移复制吸附物，一个起点可能生成多个原子。'
                    : '按当前输入晶胞排布，保留超胞内的独立位点。'}
                </small>
              </>
            )}
            {visible && (
              <>
                {!direct && (
                  <button className="btn" onClick={() => switchStep(3)}>
                    目标群 {info?.group ?? '待确认'} · 返回子群选择
                  </button>
                )}
                {step === 4 && (
                  <>
                    {selectField('pool', '候选点来源', pools)}
                    {f.pool === 'physical' ? (
                      <div className="pt-families">
                        {Object.entries(families).map(([k, label]) => (
                          <label key={k} className="pt-check">
                            <input
                              type="checkbox"
                              checked={split(f.families).includes(k)}
                              onChange={(e) =>
                                update(
                                  'families',
                                  (e.target.checked
                                    ? [...split(f.families), k]
                                    : split(f.families).filter((t) => t !== k)
                                  ).join(' '),
                                )
                              }
                            />
                            {label}
                          </label>
                        ))}
                      </div>
                    ) : f.pool === 'custom' ? (
                      <label>
                        面内坐标 u v · 每行一组
                        <textarea
                          rows={4}
                          value={f.seeds}
                          onChange={(e) => update('seeds', e.target.value)}
                        />
                      </label>
                    ) : (
                      num('spacing', '采样间距 (Å)')
                    )}
                    <small>
                      {f.pool === 'physical'
                        ? '同一轨道内的等价点必须落在同类物理位点。'
                        : '用分数坐标定义起点，等价点按当前周期展开。'}
                    </small>
                  </>
                )}
                {step === 5 && (
                  <>
                    {!direct &&
                      selectField('occupancy', '占位方式', {
                        atoms: '按各元素原子数',
                        orbit: '单个等价轨道',
                      })}
                    <label>
                      {f.occupancy === 'orbit' ? '吸附元素' : '元素与数量'}
                      <input
                        aria-label="元素与数量"
                        value={f.composition}
                        onChange={(e) => update('composition', e.target.value)}
                      />
                    </label>
                    <small>
                      {f.occupancy === 'orbit'
                        ? '每组等价位点生成一个构型，数量由轨道决定。'
                        : '例如 P 2 或 P 1, O 1。每条等价轨道仅放置一种元素。'}
                    </small>
                    <div className="model-cols">
                      {num('minimum', '距衬底 (Å)')}
                      {num('pair', '原子间距 (Å)')}
                    </div>
                    <small>以上两项均为最小距离，包含相邻晶胞的周期像。</small>
                    {num('limit', '最多保留构型数 (1–48)', true)}
                    {flag('dedup', '按完整衬底对称性去重')}
                  </>
                )}
                {num('height', '距最高原子高度 (Å)')}
                {step === 5 && symbols.length > 1 && (
                  <div className="pt-families">
                    {symbols.map((el) => (
                      <label key={el}>
                        {el} 高度 (Å)
                        <input
                          type="number"
                          aria-label={el + ' 高度 (Å)'}
                          step="any"
                          placeholder={'沿用 ' + f.height}
                          value={f['height_' + el] ?? ''}
                          onChange={(e) => update('height_' + el, e.target.value)}
                        />
                      </label>
                    ))}
                  </div>
                )}
              </>
            )}
            <button className="btn" onClick={() => run(visible ? 'pattern_pool' : 'pattern_info')}>
              <ReloadOutlined />
              {visible ? '更新候选点' : '重新识别'}
            </button>
            <button
              className="btn primary"
              onClick={() => (step === 5 ? run('model_preview') : switchStep(step + 1))}
            >
              {step === 5 ? '生成构型' : '下一步 · ' + stages[step + 1]}
              <ArrowRightOutlined />
            </button>
            <button
              className="btn"
              disabled={dirty || item.status !== 'active'}
              onClick={() => run('pattern_save')}
            >
              仅保存方案为新版本
            </button>
            {visible && (
              <button className="pt-link" onClick={changeDirection}>
                {direct ? '带入对称性约束' : '转为自由吸附'} · 沿用元素与间距
              </button>
            )}
          </fieldset>
          <section>
            {dirty && (
              <Alert type="warning" message="使用已保存的结构预览。提交前请先保存编辑器中的修改。" />
            )}
            {error && <Alert type="error" message={error} />}
            {busy && <Spin />}
            {!info && !busy && !error && (
              <div className="model-blank">设置已更新，请重新识别或更新候选点。</div>
            )}
            {info && (
              <>
                <div className="model-heading">
                  <b>
                    {direct
                      ? '自由吸附'
                      : info.parent === info.group
                        ? info.group
                        : info.parent + ' → ' + info.group}{' '}
                    · {visible ? pools[f.pool] : stages[step]}
                  </b>
                  <span>
                    {visible
                      ? pool
                        ? pool.length + ' 组轨道 · 已选 ' + pool.filter(allowed).length + ' 组'
                        : '待更新'
                      : info.selected + ' 个参与原子 · ' + info.operations + ' 个对称操作'}
                  </span>
                </div>
                <Diagram scene={info.scene} side={false} added={0} overlay={overlay} />
                {!visible && (
                  <>
                    <div className="pt-toggles">
                      {['旋转中心', '镜线', '滑移线', '内部平移'].map((l, i) => (
                        <label key={l}>
                          <input
                            type="checkbox"
                            checked={layers[i]}
                            onChange={() => toggle(layers.map((b, j) => (i === j ? !b : b)))}
                          />
                          {l}{' '}
                          {
                            [
                              info.symbols.rotation_centers.length,
                              info.symbols.mirror_lines.length,
                              info.symbols.glide_lines.length,
                              info.translations.length - 1,
                            ][i]
                          }
                        </label>
                      ))}
                    </div>
                    <div className="pt-facts">
                      <div>
                        晶格
                        <b>
                          {latticeNames[info.lattice.family]} · {info.lattice.angle_deg.toFixed(1)}°
                        </b>
                      </div>
                      <div>
                        不对称单元占比<b>{(info.fraction * 100).toFixed(2)}%</b>
                      </div>
                      <div>
                        最大偏差<b>{info.residual.toFixed(5)} Å</b>
                      </div>
                    </div>
                    {step === 0 && (
                      <>
                        <p>
                          按晶格筛选后逐群验证。绿色为通过，灰色为未通过。推荐母群 <b>{info.recommended}</b>
                          。
                        </p>
                        <div className="pt-chips">
                          {info.checks.map((c) => (
                            <button
                              key={c.group}
                              disabled={busy || !c.confirmed}
                              onClick={() => {
                                const next = { ...f, group: c.group, subgroup: '', allowed: '' };
                                set(next);
                                memory[key(version, direct)] = next;
                                void run('pattern_info', next);
                              }}
                            >
                              {c.group}
                            </button>
                          ))}
                        </div>
                      </>
                    )}
                    {step === 1 && (
                      <>
                        <p>数字表示旋转阶数。蓝色实线为镜线，橙色虚线为滑移线。操作以分数坐标表达。</p>
                        <table>
                          <thead>
                            <tr>
                              <th>操作</th>
                              <th>二维矩阵</th>
                              <th>平移分量</th>
                            </tr>
                          </thead>
                          <tbody>
                            {info.transforms.map((op, i) => (
                              <tr key={i}>
                                <td>{op.name}</td>
                                <td>{op.matrix.map((v) => v.join(' ')).join(' / ')}</td>
                                <td>{fmt(op.offset)}</td>
                              </tr>
                            ))}
                          </tbody>
                        </table>
                      </>
                    )}
                    {step === 2 && (
                      <>
                        <p>
                          输入晶胞面积{' '}
                          {Math.abs(
                            info.scene.cell[0][0] * info.scene.cell[1][1] -
                              info.scene.cell[0][1] * info.scene.cell[1][0],
                          ).toFixed(4)}{' '}
                          Å² · 原点 ({fmt(info.origin)})
                        </p>
                        <p>边界顶点 (u, v) · 跨晶胞部分已折回显示</p>
                        {info.polygon.map((p, i) => (
                          <code key={i}>{fmt(p)}</code>
                        ))}
                      </>
                    )}
                    {step === 3 && (
                      <>
                        <p>仅显示当前原点和晶胞下操作集合包含于母群的子群。选择后自动更新。</p>
                        <div className="pt-chips">
                          {info.subgroups.map((s) => (
                            <button
                              disabled={busy}
                              className={s.group === info.group ? 'picked' : ''}
                              key={s.group}
                              onClick={() => {
                                const next = { ...f, subgroup: s.group, allowed: '' };
                                set(next);
                                memory[key(version, direct)] = next;
                                void run('pattern_info', next);
                              }}
                            >
                              {s.group} · 指数 {s.index_in_parent}
                            </button>
                          ))}
                        </div>
                      </>
                    )}
                    {f.scope !== 'all' || f.elements ? (
                      <p>识别范围有限，所选群可能不适用于整个衬底。</p>
                    ) : null}
                  </>
                )}
                {visible && pool && (
                  <>
                    <div className="model-heading">
                      <span>
                        {info.seed_count} 个起点 · 排除 {info.rejected} 个不匹配点
                        {info.grid ? ' · 网格 ' + info.grid.join(' × ') : ''}
                      </span>
                      <button className="pt-link" disabled={busy} onClick={() => update('allowed', '')}>
                        选用全部轨道
                      </button>
                    </div>
                    <p>点击名称高亮等价点。勾选限定可用范围，单个轨道中的原子会一起放置。</p>
                    <div className="model-options">
                      {pool.map((r, i) => (
                        <div key={r.key} className={active === i ? 'picked' : ''}>
                          <input
                            type="checkbox"
                            aria-label={'轨道 ' + (i + 1)}
                            disabled={busy || (allowed(r) && pool.filter(allowed).length === 1)}
                            checked={allowed(r)}
                            onChange={(e) => {
                              const next = pool.filter((s) => (s === r ? e.target.checked : allowed(s)));
                              update(
                                'allowed',
                                next.length === pool.length ? '' : next.map((s) => s.key).join(' '),
                              );
                            }}
                          />
                          <button onClick={() => pick(i)}>
                            {r.family} · {r.size} 点<small>{fmt(r.xy)}</small>
                          </button>
                          <button
                            className="pt-only"
                            disabled={busy}
                            onClick={() => {
                              pick(i);
                              update('allowed', r.key);
                            }}
                          >
                            只选
                          </button>
                        </div>
                      ))}
                    </div>
                    {!pool.length && <p>没有匹配的轨道，请更换候选来源或子群。</p>}
                  </>
                )}
              </>
            )}
          </section>
        </div>
      </div>
    </Modal>
  );
}
