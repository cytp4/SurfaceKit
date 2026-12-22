import { useRef } from 'react';
import { DownloadOutlined } from '@ant-design/icons';
import { Report, Result, fmt, name, point, relative, save, titles, unitOf, valid } from './analysisData';

type Metric = 'relative' | 'energy' | 'history' | 'delta' | 'gamma' | 'adsorption';
const colors = ['#098778', '#4265b6', '#c58138', '#8860ae', '#3689aa', '#b55c69'];
const short = (s: string, n = 19) => {
  const chars = Array.from(s);
  const width = (c: string) => (c.charCodeAt(0) > 255 ? 1 : 0.55);
  if (chars.reduce((a, c) => a + width(c), 0) <= n) return s;
  let remaining = n - 1,
    suffix = '';
  for (const c of chars.reverse()) {
    remaining -= width(c);
    if (remaining < 0) break;
    suffix = c + suffix;
  }
  return '…' + suffix;
};
const tick = (n: number) => Number(n.toPrecision(7)).toString();
export function AnalysisChart({
  report,
  reference,
  focus,
  select,
  metric,
  change,
  atom,
  setAtom,
  choose,
}: {
  report: Report;
  reference?: Result;
  focus: Result;
  select: (r: Result) => void;
  metric: Metric;
  change: (s: Metric) => void;
  atom: boolean;
  setAtom: (b: boolean) => void;
  choose: (s: string) => void;
}) {
  const svg = useRef<SVGSVGElement>(null);
  const { rows, kind, demo } = report;
  const pool = rows.filter(valid);
  const compare = kind === 'compare';
  const categorical = compare || kind === 'sites' || kind === 'patterns';
  const labels: Record<Metric, string> = {
    relative: '相对能',
    energy: '总能量 E₀',
    history: '离子步能量',
    delta: '相邻变化',
    gamma: '双面平均表面能',
    adsorption: '吸附能',
  };
  const unit =
    metric === 'relative'
      ? atom
        ? 'meV/atom'
        : 'meV'
      : metric === 'delta'
        ? unitOf(kind)
        : metric === 'gamma'
          ? 'J/m²'
          : 'eV';
  const history = metric === 'history';
  const bars = metric === 'relative';
  const series = history ? pool.filter((r) => r.history.length) : [];
  const list = bars ? [...pool].sort((a, b) => a.energy - b.energy) : rows;
  const vals = list.map((r) =>
    !valid(r) ? null : bars ? relative(r, reference, atom) : history ? null : r[metric],
  );
  const fit = metric === 'energy' ? report.fit?.curve : undefined;
  const lineY = [
    ...vals.filter((y): y is number => typeof y === 'number'),
    ...(fit || []).map((p) => p[1]),
    ...series.flatMap((r) => r.history.map((p) => p[1])),
  ];
  if (metric === 'delta' && report.tolerance && lineY.length) lineY.push(report.tolerance);
  const min = Math.min(...lineY),
    max = Math.max(...lineY);
  const pad = (max - min) * 0.12 || 0.001;
  const low = metric === 'delta' ? 0 : min - pad,
    high = max + pad;
  const xValues = history
    ? series.flatMap((r) => r.history.map((p) => p[0]))
    : list.map((r, i) =>
        kind === 'eos' ? r.volume! : !categorical && typeof r.point === 'number' ? r.point : i,
      );
  const xl = Math.min(...xValues),
    xh = Math.max(...xValues);
  const x = (v: number) => (xl === xh ? 450 : 100 + ((v - xl) / (xh - xl)) * 709);
  const y = (v: number) => 272 - ((v - low) / (high - low)) * 202;
  const barMin = Math.min(0, min),
    barMax = Math.max(0, max);
  const bx = (v: number) => 207 + (510 * (v - barMin)) / (barMax - barMin || 1);
  const h = bars
    ? Math.max(268, list.length * 50 + 100)
    : history
      ? 336 + Math.ceil(series.length / 3) * 24
      : 344;
  const caption = history
    ? '离子步'
    : (
        {
          encut: 'ENCUT (eV)',
          kpoints: 'K 点网格',
          layers: '层数',
          vacuum: '真空厚度 (Å)',
          eos: '晶胞体积 (Å³)',
        } as Record<string, string>
      )[kind] || '构型编号';
  const file = (demo ? '示例-' : '') + titles[kind] + '-' + labels[metric] + '.svg';
  const nameAt = (r: Result) => name(r, kind);
  const chartTitle = labels[metric] + ' (' + unit + ')';
  return (
    <div className="ac-plot">
      <div className="ac-line">
        <div className="ac-seg">
          {(Object.keys(labels) as Metric[])
            .filter((k) =>
              k === 'relative'
                ? !!reference
                : k === 'history'
                  ? compare && pool.some((r) => r.history.length > 1)
                  : k === 'delta'
                    ? report.tolerance != null
                    : k === 'energy' || pool.some((r) => r[k] != null),
            )
            .map((k) => (
              <button key={k} aria-pressed={metric === k} onClick={() => change(k)}>
                {labels[k]}
              </button>
            ))}
        </div>
        <button
          className="btn"
          disabled={!lineY.length}
          onClick={() =>
            save(new XMLSerializer().serializeToString(svg.current!), file, 'image/svg+xml;charset=utf-8')
          }
        >
          <DownloadOutlined />
          导出 SVG
        </button>
      </div>
      {bars && reference && (
        <div className="ac-ref">
          能量零点
          <select
            aria-label="能量零点"
            value={reference.key.token}
            onChange={(e) => choose(e.target.value)}
          >
            {pool.map((r) => (
              <option key={r.key.token} value={r.key.token}>
                {rows.indexOf(r) + 1} · {nameAt(r)} · V{r.version}
              </option>
            ))}
          </select>
          <select
            aria-label="相对能单位"
            value={atom ? 'atom' : 'total'}
            onChange={(e) => setAtom(e.target.value === 'atom')}
          >
            <option value="total">meV</option>
            <option value="atom">meV/atom</option>
          </select>
        </div>
      )}
      {!lineY.length ? (
        <p className="ac-empty">暂无可绘制的数据，请查看下方核验说明。</p>
      ) : (
        <div className="ac-canvas">
          <svg
            ref={svg}
            xmlns="http://www.w3.org/2000/svg"
            role="img"
            aria-label={chartTitle}
            viewBox={'0 0 860 ' + h}
            width="860"
            height={h}
            fontFamily="PingFang SC,Microsoft YaHei,sans-serif"
            fontSize="13"
            fill="#52677a"
          >
            <rect width="860" height={h} fill="white" />
            <text x="20" y="29" fontWeight="600" fill="#1a374c" fontSize="15">
              {chartTitle} · {titles[kind]}
              {bars && reference
                ? ' · 基准 ' + short(nameAt(reference))
                : fit
                  ? ' · Birch–Murnaghan 拟合'
                  : ''}
            </text>
            <text x="840" y="29" textAnchor="end" fill={demo ? '#a35a18' : '#658397'}>
              {demo ? 'SurfaceKit · 演示数据' : 'SurfaceKit'}
            </text>
            {bars ? (
              <>
                {Array.from({ length: 5 }, (_, i) => {
                  const v = barMin + ((barMax - barMin || 1) * i) / 4;
                  return (
                    <g key={i}>
                      <line
                        x1={bx(v)}
                        x2={bx(v)}
                        y1="54"
                        y2={h - 40}
                        stroke="#dce6ed"
                        strokeDasharray="4 5"
                      />
                      <text x={bx(v)} y={h - 17} textAnchor="middle">
                        {Number(v.toPrecision(4))}
                      </text>
                    </g>
                  );
                })}
                <line x1={bx(0)} x2={bx(0)} y1="54" y2={h - 40} stroke="#96afbd" />
                {list.map((r, i) => {
                  const v = vals[i]!,
                    cy = 54 + ((i + 0.5) * (h - 98)) / list.length,
                    color = r === reference ? '#087f76' : v < 0 ? '#c47c30' : '#4784b9';
                  return (
                    <g key={i} style={{ cursor: 'pointer' }} onClick={() => select(r)}>
                      <title>{nameAt(r) + ' · ' + fmt(v, 4) + ' ' + unit}</title>
                      <rect
                        x="8"
                        width="844"
                        y={cy - 22}
                        height="44"
                        rx="6"
                        fill={r === focus ? '#ebf5f690' : 'transparent'}
                      />
                      <text x="20" y={cy + 5} fill="#1a374c">
                        {rows.indexOf(r) + 1} · {short(nameAt(r), 12)}
                      </text>
                      <rect
                        x={Math.min(bx(0), bx(v))}
                        y={cy - 9}
                        height="18"
                        width={Math.max(2, Math.abs(bx(v) - bx(0)))}
                        rx="4"
                        fill={color}
                      />
                      <circle cx={bx(v)} cy={cy} r={v === 0 ? 5 : 0} fill={color} />
                      <text x="839" y={cy + 5} textAnchor="end" fill={color} fontWeight="600">
                        {v > 0 ? '+' : ''}
                        {fmt(v, 3)}
                      </text>
                    </g>
                  );
                })}
              </>
            ) : (
              <>
                {[0, 1, 2, 3, 4].map((i) => {
                  const v = low + ((high - low) * i) / 4;
                  return (
                    <g key={i}>
                      <line x1="94" x2="815" y1={y(v)} y2={y(v)} stroke="#dde7ee" strokeDasharray="4 4" />
                      <text x="86" y={y(v) + 4} textAnchor="end">
                        {tick(v)}
                      </text>
                    </g>
                  );
                })}
                <line x1="94" x2="815" y1="272" y2="272" stroke="#a9bbc6" />
                <text x="450" y="323" textAnchor="middle">
                  {caption}
                </text>
                {metric === 'delta' && report.tolerance && (
                  <g>
                    <line
                      x1="94"
                      x2="815"
                      y1={y(report.tolerance)}
                      y2={y(report.tolerance)}
                      stroke="#c77922"
                      strokeDasharray="6 4"
                      strokeWidth="1.5"
                    />
                    <text x="812" y={y(report.tolerance) - 7} textAnchor="end" fill="#a35a18">
                      阈值 {report.tolerance}
                    </text>
                  </g>
                )}
                {fit && (
                  <polyline
                    points={fit.map(([a, b]) => x(a) + ',' + y(b)).join(' ')}
                    fill="none"
                    stroke="#087f76"
                    strokeWidth="2.5"
                  />
                )}
                {history ? (
                  <>
                    {Array.from(
                      new Set(Array.from({ length: 7 }, (_, i) => Math.round(xl + ((xh - xl) * i) / 6))),
                    ).map((n) => (
                      <text key={n} x={x(n)} y="296" textAnchor="middle">
                        {n}
                      </text>
                    ))}
                    {series.map((r, i) => (
                      <g key={i} onClick={() => select(r)} style={{ cursor: 'pointer' }}>
                        <polyline
                          points={r.history.map(([a, b]) => x(a) + ',' + y(b)).join(' ')}
                          fill="none"
                          stroke={colors[i % 6]}
                          strokeWidth={r === focus ? 3 : 2}
                          strokeDasharray={i >= 6 ? '6 4' : undefined}
                        />
                        {r.history.map(([a, b]) => (
                          <circle key={a} cx={x(a)} cy={y(b)} fill={colors[i % 6]} r="3">
                            <title>{nameAt(r) + ' · ' + a + ' · ' + b + ' eV'}</title>
                          </circle>
                        ))}
                        <text x={22 + (i % 3) * 282} y={350 + Math.floor(i / 3) * 24} fill={colors[i % 6]}>
                          ● {rows.indexOf(r) + 1} · {short(nameAt(r))}
                        </text>
                      </g>
                    ))}
                  </>
                ) : (
                  list.map((r, i) => {
                    const v = vals[i],
                      prev = vals[i - 1],
                      px = x(xValues[i]);
                    return (
                      <g key={i} onClick={() => select(r)} style={{ cursor: 'pointer' }}>
                        {i % Math.ceil(list.length / 9) === 0 && (
                          <text x={px} y="296" textAnchor="middle">
                            {kind === 'eos' ? fmt(r.volume, 2) : categorical ? i + 1 : point(r.point)}
                          </text>
                        )}
                        {v == null ? (
                          <text x={px} y="264" textAnchor="middle">
                            {i === 0 && metric === 'delta' ? '—' : '×'}
                          </text>
                        ) : (
                          <>
                            {prev != null && !fit && !categorical && (
                              <line
                                x1={x(xValues[i - 1])}
                                x2={px}
                                y1={y(prev)}
                                y2={y(v)}
                                stroke="#26998e"
                                strokeWidth="2.4"
                              />
                            )}
                            <circle
                              cx={px}
                              cy={y(v)}
                              r={r === focus ? 7 : 5}
                              fill={metric === 'delta' && r.passed === false ? '#c77922' : '#087f76'}
                              stroke="white"
                              strokeWidth="1.5"
                            >
                              <title>{nameAt(r) + ' · ' + fmt(v, 7) + ' ' + unit}</title>
                            </circle>
                          </>
                        )}
                      </g>
                    );
                  })
                )}
              </>
            )}
          </svg>
        </div>
      )}
    </div>
  );
}
