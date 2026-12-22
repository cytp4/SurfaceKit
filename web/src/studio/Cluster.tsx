import { useId, useRef, useState } from 'react';
import type { Scene } from './SurfaceLab';
import type { Item } from './Research';

export type ClusterSettings = {
  shape: string;
  spec: {
    element: string;
    vacuum: number;
    seed: number[];
    height: number;
    minimum: number;
    cluster: {
      shape: string;
      count: number;
      angle: number;
      edge: number;
      source?: { task: string; version: number; digest: string };
    };
  };
};
export function clusterOptions(records: Item[]) {
  return records
    .filter((r) => r.status === 'active')
    .flatMap((r) =>
      r.versions
        .filter((v) => v.model_kind === 'cluster')
        .reverse()
        .map((v) => ({
          id: r.id + '-' + v.number,
          label: r.name + ' · V' + v.number + ' · ' + v.formula + ' ' + (v.title || ''),
          source: { task: r.id, version: v.number, digest: v.digest },
        })),
    );
}
export function clusterFields(supported: boolean, settings?: ClusterSettings, from?: string) {
  const prev = settings?.spec,
    opts = prev?.cluster;
  return {
    count: String(opts?.count ?? 4),
    shape: settings && !opts?.source ? settings.shape : supported ? 'solid' : 'all',
    edge: String(opts?.edge ?? 2.2),
    element: prev?.element ?? 'P',
    angle: String(opts?.angle ?? 0),
    vacuum: String(prev?.vacuum ?? 15),
    height: String(prev?.height ?? 2),
    minimum: String(prev?.minimum ?? 1.5),
    u: String(prev?.seed[0] ?? 0.5),
    v: String(prev?.seed[1] ?? 0.5),
    from: from ?? (supported && opts?.source ? opts.source.task + '-' + opts.source.version : ''),
  };
}
export function shapeOptions(n: number) {
  const options = [
    ['all', '比较全部几何构型'],
    ['chain', n === 2 ? '二聚体' : '直链'],
  ];
  if (n >= 3) options.push(['ring', ['正三角形', '正方形', '正五边形', '正六边形'][n - 3]]);
  if (n >= 4) options.push(['solid', ['正四面体', '三角双锥', '正八面体'][n - 4]]);
  return options;
}

// Rotate the Cartesian coordinates of the actual candidate. Depth-sort atoms and
// use projected nearest-neighbour segments only as a guide to the geometry.
export function ClusterView({ scene, edge }: { scene: Scene; edge: number }) {
  const [angle, rotate] = useState([Math.PI / 6, 0.64]);
  const start = useRef<number[]>([]);
  const id = useId().replace(/:/g, '');
  const [yaw, pitch] = angle;
  const center = [0, 1, 2].map((i) => scene.cell[i][i] / 2);
  const points = scene.sites
    .map(([el, x, y, z]) => {
      const [a, b, c] = [x, y, z].map((v, i) => v - center[i]);
      const u = a * Math.cos(yaw) - b * Math.sin(yaw),
        v = a * Math.sin(yaw) + b * Math.cos(yaw);
      return {
        el,
        xyz: [a, b, c],
        x: u,
        y: c * Math.cos(pitch) + v * Math.sin(pitch),
        depth: c * Math.sin(pitch) - v * Math.cos(pitch),
      };
    })
    .sort((a, b) => a.depth - b.depth);
  const radius = Math.max(...points.map((p) => Math.hypot(...p.xyz)));
  const scale = Math.min(158 / (radius + edge * 0.27), 152 / edge);
  const r = Math.min(34, scale * edge * 0.26);
  const el = points[0].el;
  const palette = el === 'P' ? ['#ffd5a6', '#e87e35', '#8d3514'] : ['#edf8ff', '#91aec6', '#435f73'];
  return (
    <div className="model-plot cluster-view">
      <svg
        viewBox="-270 -168 540 336"
        aria-label="可旋转的团簇结构"
        role="img"
        style={{ touchAction: 'none', cursor: 'grab' }}
        onPointerDown={(e) => {
          e.currentTarget.setPointerCapture(e.pointerId);
          start.current = [e.clientX, e.clientY, ...angle];
        }}
        onPointerMove={(e) => {
          if (e.currentTarget.hasPointerCapture(e.pointerId)) {
            const [x, y, a, b] = start.current;
            rotate([a + (e.clientX - x) * 0.014, b + (e.clientY - y) * 0.014]);
          }
        }}
      >
        <defs>
          <radialGradient id={id} cx=".32" cy=".26" r=".8">
            <stop stopColor="white" />
            <stop offset=".18" stopColor={palette[0]} />
            <stop offset=".59" stopColor={palette[1]} />
            <stop offset="1" stopColor={palette[2]} />
          </radialGradient>
        </defs>
        {points.flatMap((p, i) =>
          points
            .slice(i + 1)
            .map((q, j) =>
              Math.hypot(...p.xyz.map((v, k) => v - q.xyz[k])) <= edge * 1.001 ? (
                <line
                  key={i + '-' + j}
                  x1={p.x * scale}
                  y1={-p.y * scale}
                  x2={q.x * scale}
                  y2={-q.y * scale}
                  stroke="#7d96a9"
                  strokeWidth={r * 0.4}
                />
              ) : null,
            ),
        )}
        {points.map((p, i) => (
          <circle key={i} cx={p.x * scale} cy={-p.y * scale} r={r} fill={'url(#' + id + ')'}>
            <title>{p.el}</title>
          </circle>
        ))}
      </svg>
      <div className="model-key">
        <span>
          <i style={{ background: palette[1] }} />
          {el}
        </span>
        拖动旋转 · 连线仅标记最近邻
        <button className="pt-link" onClick={() => rotate([Math.PI / 6, 0.64])}>
          复位
        </button>
      </div>
    </div>
  );
}
