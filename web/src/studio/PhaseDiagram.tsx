import { useEffect, useRef, useState } from 'react';
import { Alert, Spin } from 'antd';
import { DownloadOutlined, ExportOutlined, LineChartOutlined } from '@ant-design/icons';
import { api } from '../api';
import { Entry, Result, fmt, name, point, recordUrl, save, csvRows } from './analysisData';
import './phase.css';

type Option = Entry & { role: 'surface' | 'candidate' | 'bulk' };
type Item = Result & { potentials: Record<string, string> };
type Line = { index: number; count: number; adsorption: number | null; intercept: number; slope: number };
type Report = {
  rows: Item[];
  lines: Line[];
  element: string;
  source: string;
  reference?: Item;
  demo?: boolean;
  warning?: string;
  area: number;
  faces: number;
  mu0: number;
  lower: number;
  upper: number;
  regions: { left: number; right: number; winners: number[] }[];
  boundaries: { x: number; winners: number[] }[];
};
const palette = ['#536b82', '#008678', '#7a67bb', '#367dd1', '#cf7839', '#b65780', '#76933f', '#458caa'];
const color = (i: number) => palette[i % palette.length];
const code = (i: number) => 'S' + i;
const ids = (indices: number[]) => indices.map(code).join(' / ');
const title = (row: Result) => name(row, 'compare');
const gamma = (line: Line, x: number) => 1000 * (line.intercept + x * line.slope);
const sourceLabel = (r: Report) => (r.demo ? '演示数据' : '服务器计算记录');
const errorText = (e: unknown) => (e instanceof Error ? e.message : String(e));
const numberLabel = (v: number) => String(Number(v.toFixed(9)));

function downloadData(r: Report, x: number, directory: string) {
  const header = [
    '数据来源',
    '工作目录',
    '编号',
    '构型',
    '版本',
    '化学式',
    '总能量 E₀ (eV)',
    '吸附元素',
    '新增原子数',
    '单面面积 (Å²)',
    '受影响面数',
    'μ₀ (eV/atom)',
    '参考来源',
    '参考类型',
    'Δμ 下限',
    'Δμ 上限',
    '当前 Δμ (eV/atom)',
    'Δγ (meV/Å²)',
    'Δγ 截距 (eV/Å²)',
    '斜率 (atom/Å²)',
    '平均吸附能 (eV/atom)',
    '最低能区间 (eV/atom)',
    '最低能边界点 (eV/atom)',
    '任务编号',
    '计算编号',
    '测试点',
    '作业号',
    '路径',
    '能量来源',
    '收敛依据',
    'INCAR',
    'KPOINTS',
    'POSCAR 摘要',
    '输出结构摘要',
    'POTCAR 摘要',
    '逐元素赝势',
    '计算指纹',
    '提示',
  ];
  const data = [...r.rows, ...(r.reference ? [r.reference] : [])].map((row, i) => {
    const l = r.lines[i];
    return [
      sourceLabel(r),
      directory,
      l ? code(i) : '元素参考',
      title(row),
      row.version,
      row.formula,
      row.energy,
      r.element,
      l?.count,
      r.area,
      r.faces,
      r.mu0,
      r.source,
      r.reference ? '体相静态' : '手动 · 未自动核验',
      r.lower,
      r.upper,
      x,
      l ? gamma(l, x) : null,
      l?.intercept,
      l?.slope,
      l?.adsorption,
      r.regions
        .filter((s) => s.winners.includes(i))
        .map((s) => s.left + ' ~ ' + s.right)
        .join(' / '),
      r.boundaries
        .filter((s) => s.winners.includes(i))
        .map((s) => s.x)
        .join(' / '),
      row.key.task,
      row.key.run,
      row.key.index,
      row.job_id,
      row.path,
      row.energy_source,
      row.convergence_source,
      row.incar,
      row.kpoints,
      row.structure,
      row.result_structure,
      row.potcar,
      JSON.stringify(row.potentials),
      row.fingerprint,
      [r.warning, row.warning].filter(Boolean).join(' · '),
    ];
  });
  save(csvRows([header, ...data]), 'SurfaceKit-' + sourceLabel(r) + '-phase.csv', 'text/csv;charset=utf-8');
}

function Diagram({ report: r, space, directory }: { report: Report; space: string; directory: string }) {
  const [x, move] = useState((r.lower + r.upper) / 2);
  const [active, choose] = useState<number>();
  const svg = useRef<SVGSVGElement>(null);
  const values = r.lines.map((l) => gamma(l, x));
  const best = Math.min(...values);
  const winners = r.lines.map((l) => l.index).filter((i) => values[i] - best <= 1e-7);
  const all = r.lines.flatMap((l) => [gamma(l, r.lower), gamma(l, r.upper)]);
  const min = Math.min(...all),
    max = Math.max(...all);
  const pad = (max - min) * 0.07;
  const X = (v: number) => 80 + (710 * (v - r.lower)) / (r.upper - r.lower);
  const Y = (v: number) => 295 - (230 * (v - min + pad)) / (max - min + 2 * pad);
  const ticks = Array.from({ length: 6 }, (_, i) => i / 5);
  const selected = r.rows[active ?? winners[0]];
  const warnings = [
    ...new Set([r.warning, ...r.rows.map((row) => row.warning), r.reference?.warning].filter(Boolean)),
  ];
  const shift = (v: number) => move(Math.max(r.lower, Math.min(r.upper, v)));
  return (
    <div className="ac-output">
      {warnings.length > 0 && <Alert type="warning" message={warnings.join(' · ')} />}
      <section className="ac-card ph-main">
        <div className="ac-line">
          <h2>{r.element} 吸附 · 表面相图</h2>
          <div className="ac-ref">
            <button className="btn" onClick={() => downloadData(r, x, directory)}>
              <DownloadOutlined />
              导出 CSV
            </button>
            <button
              className="btn"
              onClick={() =>
                save(
                  new XMLSerializer().serializeToString(svg.current!),
                  'SurfaceKit-' + sourceLabel(r) + '-phase.svg',
                  'image/svg+xml',
                )
              }
            >
              <DownloadOutlined />
              导出 SVG
            </button>
          </div>
        </div>
        <div className="ac-stats">
          <div>
            当前最低 Δγ{winners.length > 1 ? ' · 并列' : ''}
            <strong title={ids(winners)}>
              {ids(winners)} · {fmt(best, 3)} meV/Å²
            </strong>
          </div>
          <div>
            当前 μ<sub>{r.element}</sub>
            <strong>{fmt(r.mu0 + x, 4)} eV/atom</strong>
          </div>
          <div>
            单面面积 · {r.faces === 1 ? '单面' : '等效双面'}
            <strong>{fmt(r.area, 3)} Å²</strong>
          </div>
        </div>
        <div className="ph-scroll">
          <svg
            ref={svg}
            viewBox={'0 0 828 ' + (372 + Math.ceil(r.rows.length / 3) * 24)}
            xmlns="http://www.w3.org/2000/svg"
            aria-label="表面相图与最低能区间"
            role="img"
            fontFamily="system-ui,sans-serif"
            fontSize="12"
            fill="#516c7c"
            onClick={(e) => {
              const pos = new DOMPoint(e.clientX, e.clientY).matrixTransform(
                svg.current!.getScreenCTM()!.inverse(),
              );
              if (pos.y <= 300 && pos.y >= 30) shift(r.lower + ((pos.x - 80) / 710) * (r.upper - r.lower));
            }}
          >
            <rect width="100%" height="100%" fill="#fff" />
            <text x={14} y={18} fontWeight="600">
              Δγ (meV/Å²)
            </text>
            <text x={790} y={18} textAnchor="end">
              {sourceLabel(r)} · {r.element} 吸附 · μ₀ = {numberLabel(r.mu0)} eV/atom · {r.faces} 面
            </text>
            {r.regions.map((s) => (
              <g key={s.left}>
                <rect
                  x={X(s.left)}
                  width={X(s.right) - X(s.left)}
                  y={32}
                  height={263}
                  fill={color(s.winners[0])}
                  opacity=".06"
                />
                <rect
                  x={X(s.left)}
                  width={X(s.right) - X(s.left)}
                  y={32}
                  height={23}
                  fill={color(s.winners[0])}
                />
                {X(s.right) - X(s.left) > ids(s.winners).length * 9 + 12 && (
                  <text
                    x={X((s.left + s.right) / 2)}
                    y={48}
                    fill="white"
                    textAnchor="middle"
                    fontWeight="bold"
                  >
                    {ids(s.winners)}
                  </text>
                )}
              </g>
            ))}
            {ticks.map((t) => {
              const v = min + (max - min) * t;
              const u = r.lower + (r.upper - r.lower) * t;
              return (
                <g key={t}>
                  <line x1={80} x2={790} y1={Y(v)} y2={Y(v)} stroke="#dce5ec" />
                  <text x={71} y={Y(v) + 4} textAnchor="end">
                    {+v.toPrecision(4)}
                  </text>
                  <text x={X(u)} y={315} textAnchor="middle">
                    {numberLabel(u)}
                  </text>
                </g>
              );
            })}
            {r.boundaries.slice(1, -1).map((s) => (
              <line
                key={s.x}
                x1={X(s.x)}
                x2={X(s.x)}
                y1={55}
                y2={295}
                stroke="#89a3b7"
                strokeDasharray="4 4"
              />
            ))}
            {r.lines.map((l, i) => (
              <line
                key={i}
                x1={80}
                y1={Y(gamma(l, r.lower))}
                x2={790}
                y2={Y(gamma(l, r.upper))}
                stroke={color(i)}
                opacity={active == null || i === active ? 1 : 0.46}
                strokeWidth={active === i ? 3 : 1.7}
              >
                <title>{code(i) + ' · ' + title(r.rows[i])}</title>
              </line>
            ))}
            {r.regions.map((s) => {
              const l = r.lines[s.winners[0]];
              return (
                <line
                  key={s.left}
                  x1={X(s.left)}
                  x2={X(s.right)}
                  y1={Y(gamma(l, s.left))}
                  y2={Y(gamma(l, s.right))}
                  stroke={color(l.index)}
                  strokeWidth="4.5"
                  strokeLinecap="round"
                />
              );
            })}
            <line x1={X(x)} x2={X(x)} y1={55} y2={295} stroke="#172f40" strokeDasharray="3 3" />
            <circle cx={X(x)} cy={Y(best)} r={5} stroke="#fff" strokeWidth="2" fill="#172f40" />
            <text x={435} y={341} textAnchor="middle">
              Δμ{subscript(r.element)} (eV/atom) · 粗线为所选构型的最低值
            </text>
            {r.rows.map((row, i) => (
              <g
                key={i}
                transform={'translate(' + (40 + (i % 3) * 265) + ' ' + (368 + Math.floor(i / 3) * 24) + ')'}
              >
                <circle r={5} cy={-4} fill={color(i)} />
                <text x={12}>
                  {code(i)} · {title(row).length > 15 ? title(row).slice(0, 15) + '…' : title(row)}
                </text>
              </g>
            ))}
          </svg>
        </div>
        <div className="ph-slider">
          <b>Δμ</b>
          <input
            type="range"
            aria-label="移动化学势"
            min={r.lower}
            max={r.upper}
            step="any"
            value={x}
            onChange={(e) => move(Number(e.target.value))}
          />
          <output>{numberLabel(x)} eV/atom</output>
        </div>
        <p className="ph-caption">
          点击图中任意位置或拖动滑块。当前最低为{' '}
          {winners.map((i) => code(i) + ' ' + title(r.rows[i])).join('、')}。
        </p>
        <h3>最低能区间</h3>
        <div className="ph-spans">
          {r.regions.map((s) => (
            <button
              key={s.left}
              style={{ borderLeftColor: color(s.winners[0]) }}
              onClick={() => move((s.left + s.right) / 2)}
            >
              <b>{ids(s.winners)}</b>
              {numberLabel(s.left)} ~ {numberLabel(s.right)}
            </button>
          ))}
        </div>
        <div className="ph-cuts">
          {r.boundaries
            .filter((b) => b.winners.length > 1)
            .map((b) => (
              <button className="ac-clear" key={b.x} onClick={() => move(b.x)}>
                Δμ = {numberLabel(b.x)} · {ids(b.winners)} 并列
              </button>
            ))}
        </div>
      </section>
      <section className="ac-card ac-table">
        <div className="ac-line">
          <h3>吸附能与相对表面能</h3>
          <span>点击一行核对计算依据</span>
        </div>
        <div className="ph-scroll">
          <table>
            <thead>
              <tr>
                <th>编号</th>
                <th>构型</th>
                <th>新增 {r.element}</th>
                <th>E₀ (eV)</th>
                <th>平均吸附能 (eV/atom)</th>
                <th>Δγ (meV/Å²)</th>
                <th>当前判定</th>
              </tr>
            </thead>
            <tbody>
              {r.rows.map((row, i) => (
                <tr key={i} className={row === selected ? 'ac-pick' : ''} onClick={() => choose(i)}>
                  <td>
                    <b style={{ color: color(i) }}>{code(i)}</b>
                  </td>
                  <td>
                    <button>{title(row)}</button>
                    <small>
                      {row.formula} · V{row.version}
                    </small>
                  </td>
                  <td>{r.lines[i].count}</td>
                  <td>{fmt(row.energy, 6)}</td>
                  <td>{fmt(r.lines[i].adsorption, 6)}</td>
                  <td>{fmt(values[i], 5)}</td>
                  <td>
                    {winners.includes(i) ? (
                      <span className="ac-good">{winners.length > 1 ? '并列最低' : '最低'}</span>
                    ) : (
                      '—'
                    )}
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <div className="ac-origin">
          <div className="ac-line">
            <b>
              {title(selected)} · {selected.formula} · V{selected.version}
            </b>
            {!r.demo && (
              <a className="ac-clear" href={recordUrl(space, selected.key)} target="_blank" rel="noopener">
                查看计算记录 <ExportOutlined />
              </a>
            )}
          </div>
          <p>
            {selected.path} · ENCUT {selected.encut} eV · KPOINTS {point(selected.mesh)} ·{' '}
            {selected.energy_source} · {selected.convergence_source}
          </p>
          <p>
            μ₀ = {fmt(r.mu0, 6)} eV/atom · {r.source}{' '}
            {r.reference ? (
              <>
                {' '}
                · {r.reference.formula} · {fmt(r.reference.energy, 6)} eV / {r.reference.atoms} 原子{' '}
                {!r.demo && (
                  <a
                    className="ac-clear"
                    href={recordUrl(space, r.reference.key)}
                    target="_blank"
                    rel="noopener"
                  >
                    参考记录 ↗
                  </a>
                )}
              </>
            ) : (
              ' · 手动参考值，需自行核对计算条件'
            )}
          </p>
          <details>
            <summary>公式与适用范围</summary>
            <p>
              Δγ = [E₀(吸附) − E₀(清洁) − N × (μ₀ + Δμ)] / (A × f)。N 为整个晶胞新增原子数，A 为单面面积，f
              为受影响面数。平均吸附能固定在 Δμ = 0，按新增原子数取平均。
            </p>
            <p>
              只比较所选同晶胞、中性静态构型。请核对基底终止面、磁态、双面等效性、参考相和收敛性。未计入熵、温压修正和竞争相限制，所选范围不代表实际可达区间。
            </p>
          </details>
        </div>
      </section>
    </div>
  );
}
function subscript(s: string) {
  return (
    <tspan baselineShift="sub" fontSize={10}>
      {s}
    </tspan>
  );
}

type Form = {
  element: string;
  lower: string;
  upper: string;
  faces: string;
  clean: string;
  bulk: string;
  mu: string;
  source: string;
  candidates: string[];
};
const blank: Form = {
  element: 'P',
  lower: '-2',
  upper: '0',
  faces: '1',
  clean: '',
  bulk: '',
  mu: '',
  source: '',
  candidates: [],
};
const optionName = (r: Option) =>
  [
    r.formula,
    r.task,
    r.label,
    'V' + r.version,
    r.job_id ? '作业 ' + r.job_id : r.created ? r.key.run.slice(0, 7) : '',
  ]
    .filter(Boolean)
    .join(' · ');

export function PhaseDiagram({
  space,
  directory,
  refresh,
}: {
  space: string;
  directory: string;
  refresh: number;
}) {
  const demo = space === 'offline';
  const path = '/studio/' + space + '/analysis';
  const [entries, setEntries] = useState<Option[]>([]);
  const [form, set] = useState<Form>(blank);
  const [result, show] = useState<Report>();
  const [busy, wait] = useState(false);
  const [error, fail] = useState('');
  const [warning, warn] = useState('');
  const [search, filter] = useState('');
  const serial = useRef(0);
  const [hint, notice] = useState('');
  const manual = form.bulk === 'manual';
  const max = manual ? 23 : 22;
  const update = (patch: Partial<Form>) => {
    notice('');
    set({ ...form, ...patch });
    show(undefined);
    fail('');
  };
  async function compute(data: Form, pool: Option[]) {
    const id = ++serial.current;
    const custom = data.bulk === 'manual';
    const keys = [data.clean, ...(custom ? [] : [data.bulk]), ...data.candidates].map(
      (t) => pool.find((r) => r.key.token === t)?.key,
    );
    show(undefined);
    fail('');
    if (keys.some((k) => !k) || !data.candidates.length || keys.length > 24) {
      fail('请核对清洁表面、参考能与构型，合计最多 24 条记录。');
      return;
    }
    if (Number(data.upper) - Number(data.lower) < 1e-6) {
      fail('请核对 Δμ 范围，上限应高于下限。');
      return;
    }
    wait(true);
    try {
      const report = await api(path, {
        action: 'phase',
        selection: keys,
        phase_input: {
          element: data.element.trim(),
          lower: Number(data.lower),
          upper: Number(data.upper),
          faces: Number(data.faces),
          ...(custom ? { manual_mu: Number(data.mu), source: data.source.trim() } : {}),
        },
      });
      if (serial.current === id) show(report);
    } catch (e) {
      if (serial.current === id) fail(errorText(e));
    } finally {
      if (serial.current === id) wait(false);
    }
  }
  useEffect(() => {
    const id = ++serial.current;
    wait(true);
    show(undefined);
    fail('');
    warn('');
    const q = new URLSearchParams(location.search);
    const context =
      !demo && !entries.length && q.get('space') === space && q.get('task') && q.get('version')
        ? { task: q.get('task'), version: Number(q.get('version')), run: q.get('run') || undefined }
        : undefined;
    notice('');
    api(path, { action: 'phase_catalog', context })
      .then((data) => {
        if (id !== serial.current) return;
        const pool: Option[] = data.rows;
        setEntries(pool);
        warn([data.warning, data.errors?.length ? '有计算记录无法读取' : ''].filter(Boolean).join(' · '));
        if (data.preset) {
          const { message, ...selection } = data.preset;
          notice(message);
          set({ ...blank, element: '', ...selection });
          wait(false);
        } else if (demo && !entries.length) {
          const defaults = {
            ...blank,
            clean: pool[0].key.token,
            bulk: pool[1].key.token,
            candidates: pool.slice(2).map((r) => r.key.token),
          };
          set(defaults);
          void compute(defaults, pool);
        } else {
          const exists = (t: string) => pool.some((r) => r.key.token === t);
          const valid =
            (!form.clean || exists(form.clean)) &&
            (!form.bulk || manual || exists(form.bulk)) &&
            form.candidates.every(exists);
          if (!valid) {
            set(blank);
            warn('原选择中有记录发生变化，请重新选择。');
          }
          wait(false);
        }
      })
      .catch((e) => {
        if (id === serial.current) {
          fail(errorText(e));
          wait(false);
          setEntries([]);
        }
      });
    return () => {
      serial.current++;
    };
  }, [path, refresh]);
  const slabs = entries.filter((r) => r.role === 'surface');
  const choices = entries.filter(
    (r) =>
      r.role !== 'bulk' &&
      r.key.token !== form.clean &&
      [r.project, optionName(r)].join(' ').toLowerCase().includes(search.trim().toLowerCase()),
  );
  const option = (r: Option) => (
    <option key={r.key.token} value={r.key.token}>
      {optionName(r)}
    </option>
  );
  const hidden = form.candidates.filter((t) => !choices.some((r) => r.key.token === t)).length;
  return (
    <>
      {warning && <Alert type="warning" message={warning} />}
      {hint && <Alert type="info" message={hint + ' 计算前会重新核对输入与输出。'} />}
      <div className="ac-grid ph-grid">
        <aside className="ac-card">
          <form
            onSubmit={(e) => {
              e.preventDefault();
              void compute(form, entries);
            }}
          >
            <fieldset disabled={busy}>
              <h3>01　表面与参考态</h3>
              <label>
                清洁表面
                <select
                  required
                  value={form.clean}
                  onChange={(e) =>
                    update({
                      clean: e.target.value,
                      candidates: form.candidates.filter((t) => t !== e.target.value),
                    })
                  }
                >
                  <option value="">选择表面静态能量</option>
                  {slabs.map(option)}
                </select>
              </label>
              <div className="ph-pair">
                <label>
                  吸附元素
                  <input
                    value={form.element}
                    required
                    maxLength={2}
                    pattern="[A-Z][a-z]?"
                    title="元素符号，例如 P"
                    onChange={(e) => update({ element: e.target.value })}
                  />
                </label>
                <label>
                  受影响面数
                  <select value={form.faces} onChange={(e) => update({ faces: e.target.value })}>
                    <option value="1">单面</option>
                    <option value="2">等效双面</option>
                  </select>
                </label>
              </div>
              <label>
                元素参考能 μ₀
                <select required value={form.bulk} onChange={(e) => update({ bulk: e.target.value })}>
                  <option value="">选择参考能来源</option>
                  {entries.filter((r) => r.role === 'bulk').map(option)}
                  <option value="manual">手动输入参考能</option>
                </select>
              </label>
              {manual && (
                <>
                  <label>
                    μ₀ (eV/atom)
                    <input
                      type="number"
                      required
                      min="-100000"
                      max="100000"
                      step="any"
                      value={form.mu}
                      onChange={(e) => update({ mu: e.target.value })}
                    />
                  </label>
                  <label>
                    参考能来源
                    <input
                      required
                      maxLength={180}
                      value={form.source}
                      placeholder="结构、计算条件或文献"
                      onChange={(e) => update({ source: e.target.value })}
                    />
                  </label>
                  <p className="ac-warning">手动参考能无法自动核对赝势与参数。</p>
                </>
              )}
              <div className="ac-line">
                <h3>02　吸附构型 · {form.candidates.length}</h3>
                <button type="button" onClick={() => update({ candidates: [] })}>
                  清空
                </button>
              </div>
              {!demo && (
                <input
                  aria-label="搜索吸附构型"
                  placeholder="搜索课题、任务或化学式"
                  value={search}
                  onChange={(e) => filter(e.target.value)}
                />
              )}
              <div className="ac-items">
                {choices.map((row) => {
                  const t = row.key.token,
                    on = form.candidates.includes(t);
                  return (
                    <label key={t}>
                      <input
                        type="checkbox"
                        checked={on}
                        disabled={!on && form.candidates.length >= max}
                        onChange={() =>
                          update({
                            candidates: on
                              ? form.candidates.filter((k) => k !== t)
                              : [...form.candidates, t],
                          })
                        }
                      />
                      <span>
                        <b>
                          {row.task}
                          {row.label ? ' · ' + row.label : ''}
                        </b>
                        <small>
                          {row.formula} · V{row.version}
                          {!demo && ' · ' + (row.job_id || row.key.run.slice(0, 7))}
                        </small>
                      </span>
                    </label>
                  );
                })}
              </div>
              {!choices.length && <p className="ac-help">暂无匹配的表面、位点或构型静态能量。</p>}
              {!!hidden && <p className="ac-warning">另有 {hidden} 项已选构型被搜索条件隐藏。</p>}
              <h3>03　Δμ 范围 (eV/atom)</h3>
              <div className="ph-pair">
                {(['lower', 'upper'] as const).map((k) => (
                  <label key={k}>
                    {k === 'lower' ? '下限' : '上限'}
                    <input
                      type="number"
                      required
                      min="-100"
                      max="0"
                      step="any"
                      value={form[k]}
                      onChange={(e) => update({ [k]: e.target.value })}
                    />
                  </label>
                ))}
              </div>
              <button
                className="btn primary"
                disabled={!form.candidates.length || !form.clean || !form.bulk}
              >
                <LineChartOutlined />
                计算表面相图
              </button>
              <p className="ac-help">
                仅读取已有静态结果。请核对终止面、参考相和 Δμ 范围。未考虑竞争相与温压修正。
              </p>
            </fieldset>
          </form>
        </aside>
        {busy ? (
          <div className="ac-card ac-empty">
            <Spin />
            正在核对结构与计算记录…
          </div>
        ) : error ? (
          <Alert type="error" message={error} />
        ) : result ? (
          <Diagram report={result} space={space} directory={directory} />
        ) : (
          <section className="ac-card ph-guide">
            <h2>比较不同吸附量的表面</h2>
            <p>同一晶胞中，随吸附元素化学势改变，哪种构型的相对表面能最低？</p>
            <h3>准备静态计算</h3>
            <ol>
              <li>用「表面静态能量」计算清洁表面。</li>
              <li>选择纯元素的体相静态能量，或填写每原子参考能及来源。</li>
              <li>选择同一晶胞下的吸附静态结果。可从不同任务中选取，最多 {max} 个构型。</li>
            </ol>
            <p>
              当前目录可选 {slabs.length} 条独立表面记录。
              {!demo && '切换到离线示例，可先试用 P/Ag(111) 演示。'}
            </p>
          </section>
        )}
      </div>
    </>
  );
}
