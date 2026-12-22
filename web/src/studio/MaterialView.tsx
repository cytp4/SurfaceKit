import { Matrix3, Vector3 } from 'three';
import { useId, useMemo, useRef, useState } from 'react';
import { ZoomInOutlined, ZoomOutOutlined, AimOutlined } from '@ant-design/icons';
import type { Scene } from './SurfaceLab';

const colors: Record<string, string> = {
  Ag: '#8dabc8',
  P: '#ef8840',
  Cu: '#ce7842',
  O: '#e15b62',
  H: '#e6e9ee',
  C: '#68768b',
  N: '#526cde',
  S: '#dcaf26',
  Si: '#947ad0',
  Au: '#e6b73f',
};

// Expand boundary sites for display only. The original site index stays tied to the POSCAR.
export type Markers = {
  height: number;
  rows: { title: string; positions: number[][]; blocked: string }[];
  choose: (index: number) => void;
};
function viewSites(scene: Scene, boundary: boolean, slab: boolean, adsorbed: boolean) {
  const basis = new Matrix3().fromArray(scene.cell.flat());
  const inverse = basis.clone().invert();
  const top = Math.max(...scene.sites.map((s) => s[3]));
  return scene.sites.flatMap(([el, x, y, z, fixed], index) => {
    const pos = new Vector3(x, y, z);
    const fractional = pos.clone().applyMatrix3(inverse).toArray();
    const points = [pos];
    // Only a and b repeat for a slab. Keep the single newly placed adsorbate distinct.
    if (slab && boundary && scene.sites.length <= 256 && !(adsorbed && Math.abs(z - top) < 1e-5)) {
      for (const i of [-1, 0, 1])
        for (const j of [-1, 0, 1]) {
          if (!i && !j) continue;
          const u = fractional[0] + i,
            v = fractional[1] + j;
          if (u < -0.33 || u > 1.33 || v < -0.33 || v > 1.33) continue;
          points.push(
            pos
              .clone()
              .addScaledVector(new Vector3().fromArray(scene.cell[0]), i)
              .addScaledVector(new Vector3().fromArray(scene.cell[1]), j),
          );
        }
    }
    if (
      !slab &&
      boundary &&
      scene.sites.length <= 256 &&
      fractional.every((f) => f >= -1e-6 && f <= 1 + 1e-6)
    ) {
      fractional.forEach((f, k) => {
        const sign = Math.abs(f) < 1e-6 ? 1 : Math.abs(f - 1) < 1e-6 ? -1 : 0;
        if (sign) {
          const axis = new Vector3().fromArray(scene.cell[k]);
          points.push(...points.map((v) => v.clone().addScaledVector(axis, sign)));
        }
      });
    }
    return points.map((v, i) => ({ el, fixed, index, xyz: v.toArray(), image: i !== 0 }));
  });
}

export default function MaterialView({
  scene,
  counts,
  compact,
  studio = false,
  slab = false,
  markers,
  adsorbed = false,
  selected,
  onPick,
}: {
  scene: Scene;
  counts: Record<string, number>;
  compact: boolean;
  studio?: boolean;
  slab?: boolean;
  markers?: Markers;
  adsorbed?: boolean;
  selected?: number;
  onPick?: (i: number) => void;
}) {
  const initial = slab ? [-0.32, 0.46, 1] : studio ? [-0.27, 0.24, 1] : [-0.38, 0.49, 1];
  const [[a, b, zoom], set] = useState(initial);
  const [box, toggle] = useState(!compact && !slab);
  const [boundary, repeat] = useState(studio);
  const sites = useMemo(() => viewSites(scene, boundary, slab, adsorbed), [scene, boundary, slab, adsorbed]);
  const extra = sites.length - scene.sites.length;
  const drag = useRef<number[]>([]);
  const id = useId().replace(/:/g, '');
  const symbols = Object.keys(counts);
  const paint = (s: string) => colors[s] || 'hsl(' + ((symbols.indexOf(s) * 137 + 158) % 360) + ' 46% 55%)';
  function project([x, y, z]: number[]) {
    const u = x * Math.cos(a) - y * Math.sin(a),
      v = y * Math.cos(a) + x * Math.sin(a);
    return { x: u, y: -z * Math.cos(b) + v * Math.sin(b), depth: z * Math.sin(b) + v * Math.cos(b) };
  }
  const corners = Array.from({ length: 8 }, (_, i) =>
    project([0, 1, 2].map((j) => scene.cell.reduce((sum, vec, k) => sum + (i & (1 << k) ? vec[j] : 0), 0))),
  );
  const atoms = sites.map((site) => ({ ...site, ...project(site.xyz) })).sort((p, q) => p.depth - q.depth);
  const peak = Math.max(...scene.sites.map((s) => s[3]));
  const marks =
    markers?.rows.map((row) => {
      const [u, v] = row.positions[0];
      return {
        ...project([
          u * scene.cell[0][0] + v * scene.cell[1][0],
          u * scene.cell[0][1] + v * scene.cell[1][1],
          peak + markers.height,
        ]),
        ...row,
      };
    }) || [];
  const all = [...(box ? corners : []), ...atoms, ...marks];
  const xs = all.map((p) => p.x),
    ys = all.map((p) => p.y);
  const [lo, hi, min, max] = [Math.min(...xs), Math.max(...xs), Math.min(...ys), Math.max(...ys)];
  const scale = Math.min(488 / (hi - lo + 2.7), 306 / (max - min + 2.7), 86) * zoom;
  const X = (x: number) => (x - (lo + hi) / 2) * scale;
  const Y = (y: number) => (y - (min + max) / 2) * scale;
  const radius = (el: string) =>
    (studio ? 0.83 : 1) *
    Math.max(
      2,
      Math.min(
        (studio ? 24 : 34) * zoom,
        scale * ({ Ag: 1.04, H: 0.35, P: 0.78, O: 0.62 } as Record<string, number>)[el] || scale * 0.81,
      ),
    );
  const selectedSite = selected !== undefined ? scene.sites[selected] : undefined;
  return (
    <div className="ml-view">
      <div className="ml-tools">
        <button aria-pressed={box} onClick={() => toggle(!box)}>
          晶胞
        </button>
        {studio && scene.sites.length <= 256 && (
          <button
            title={
              slab
                ? '补画相邻晶胞的基底原子，不改变保存的结构'
                : '仅显示相邻晶胞在边界上的周期像，不改变保存的结构'
            }
            aria-pressed={boundary}
            onClick={() => repeat(!boundary)}
          >
            {slab ? '面内邻胞' : '边界原子'}
          </button>
        )}
        <button onClick={() => set([0, Math.PI / 2, 1])}>俯视</button>
        <button onClick={() => set([0, 0, 1])}>侧视</button>
        <button aria-label="缩小" onClick={() => set([a, b, Math.max(0.5, zoom / 1.2)])}>
          <ZoomOutOutlined />
        </button>
        <button aria-label="放大" onClick={() => set([a, b, Math.min(4, zoom * 1.2)])}>
          <ZoomInOutlined />
        </button>
        <button aria-label="视角归位" onClick={() => set(initial)}>
          <AimOutlined />
        </button>
      </div>
      <svg
        viewBox="-270 -175 540 350"
        aria-label="可旋转的材料结构"
        role="img"
        onPointerDown={(e) => {
          e.currentTarget.setPointerCapture(e.pointerId);
          const site = (e.target as Element).closest('g')?.getAttribute('data-atom');
          drag.current = [e.clientX, e.clientY, a, b, site == null ? -1 : Number(site)];
        }}
        onPointerUp={(e) => {
          if (!e.currentTarget.hasPointerCapture(e.pointerId)) return;
          const [x, y, , , atom] = drag.current;
          if (Math.hypot(x - e.clientX, y - e.clientY) < 4) onPick?.(atom);
        }}
        onPointerMove={(e) => {
          if (e.currentTarget.hasPointerCapture(e.pointerId)) {
            const [x, y, u, v] = drag.current;
            set([u + (e.clientX - x) * 0.012, v + (e.clientY - y) * 0.012, zoom]);
          }
        }}
      >
        <defs>
          {symbols.map((el) => (
            <radialGradient key={el} id={id + el} cx=".32" cy=".24" r=".8">
              <stop stopColor="#fff" />
              <stop offset=".4" stopColor={paint(el)} />
              <stop offset="1" stopColor={paint(el)} stopOpacity=".51" />
            </radialGradient>
          ))}
        </defs>
        {box &&
          corners.map((c, i) =>
            [1, 2, 4].map((bit) => {
              const other = corners[i | bit];
              return (
                !(bit & i) && (
                  <line
                    key={bit}
                    stroke="#88a3b8"
                    strokeWidth="1.2"
                    x1={X(c.x)}
                    y1={Y(c.y)}
                    x2={X(other.x)}
                    y2={Y(other.y)}
                  />
                )
              );
            }),
          )}
        {atoms.map((p, i) => (
          <g
            key={i}
            data-atom={studio ? p.index : undefined}
            opacity={p.image ? (slab ? 0.46 : 0.78) : 1}
            transform={'translate(' + X(p.x) + ' ' + Y(p.y) + ')'}
          >
            <circle
              r={radius(p.el)}
              fill="#0d2544"
              stroke={selected === p.index ? '#ef9b22' : 'none'}
              strokeWidth={p.image ? 2 : 4}
            />
            <circle r={radius(p.el)} fill={'url(#' + id + p.el + ')'}>
              <title>
                {p.el +
                  (studio
                    ? ' ' +
                      (p.index + 1) +
                      (p.image ? ' · 周期像' : '') +
                      ' · ' +
                      p.xyz.map((x) => +x.toFixed(4)).join(', ') +
                      ' Å'
                    : '') +
                  (p.fixed ? ' · 含固定自由度' : '')}
              </title>
            </circle>
          </g>
        ))}
        {marks.map((m, i) => (
          <g
            key={'mark' + i}
            data-site={i}
            transform={'translate(' + X(m.x) + ' ' + Y(m.y) + ')'}
            style={{ cursor: m.blocked ? 'not-allowed' : 'pointer' }}
            onPointerDown={(e) => e.stopPropagation()}
            onClick={() => {
              if (!m.blocked) markers?.choose(i);
            }}
          >
            <title>{m.title + (m.blocked ? ' · ' + m.blocked : '')}</title>
            <circle r={11} fill={m.blocked ? '#7c8993' : '#007e76'} stroke="white" strokeWidth={1.8} />
            <text fill="white" textAnchor="middle" dy="0.34em" fontSize={10} fontWeight={650}>
              {i + 1}
            </text>
          </g>
        ))}
      </svg>
      <div className="ml-legend">
        {symbols.map((s) => (
          <span key={s}>
            <i style={{ background: paint(s) }} />
            {s} × {counts[s]}
          </span>
        ))}
        {extra > 0 && <small>另显 {extra} 个周期像 · 不写入结构</small>}
        <small>{markers ? '点编号选位点 · ' : studio ? '点选原子 · ' : ''}拖动旋转</small>
        {selectedSite && (
          <button className="ml-selected" onClick={() => onPick?.(-1)} title="取消选中">
            输入晶胞内 {selectedSite[0]} {Number(selected) + 1}　(
            {selectedSite
              .slice(1, 4)
              .map((x) => +Number(x).toFixed(4))
              .join(', ')}
            ) Å　×
          </button>
        )}
      </div>
    </div>
  );
}
