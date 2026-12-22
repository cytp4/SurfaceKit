import { useEffect, useMemo, useRef, useState } from 'react';
import { Vector3, Quaternion, Box3 } from 'three';
import { materials, Sample } from './model';

export type View = {
  rotation: number[];
  zoom: number;
  pan: number[];
  repeat: number[];
  cell: boolean;
  bonds: boolean;
  size: number;
};
export function initial(sample: Sample): View {
  const rotation =
    sample === 'cu'
      ? new Quaternion(-0.48855, 0.51949, 0.51374, -0.477).normalize()
      : new Quaternion()
          .setFromAxisAngle(new Vector3(1, 0, 0), -1.05)
          .multiply(new Quaternion().setFromAxisAngle(new Vector3(0, 0, 1), -0.32));
  return {
    rotation: rotation.toArray(),
    zoom: 1,
    pan: [0, 0],
    repeat: materials[sample].repeat,
    cell: sample !== 'slab',
    bonds: sample !== 'slab',
    size: 1,
  };
}
export const palette = { Cu: '#d9844e', P: '#5269bc' };
export function geometry(sample: Sample, repeat: number[]) {
  const { data } = materials[sample];
  const axes = data.cell.map((v) => new Vector3(...v));
  const at = (x: number, y: number, z: number) =>
    new Vector3().addScaledVector(axes[0], x).addScaledVector(axes[1], y).addScaledVector(axes[2], z);
  const atoms = [];
  for (let i = 0; i < repeat[0]; i++)
    for (let j = 0; j < repeat[1]; j++)
      for (let k = 0; k < repeat[2]; k++) {
        const origin = at(i, j, k);
        for (const [index, p] of data.positions.entries()) {
          const element = data.elements[index] as keyof typeof palette;
          atoms.push({
            p: origin.clone().add(new Vector3(...p)),
            index,
            element,
            radius: sample === 'slab' ? 1.21 : element === 'P' ? 0.55 : 0.75,
          });
        }
      }
  const corners = Array.from({ length: 8 }, (_, i) =>
    at(i & 1 ? repeat[0] : 0, i & 2 ? repeat[1] : 0, i & 4 ? repeat[2] : 0),
  );
  const bonds: number[][] = atoms.map(() => []);
  for (let i = 0; i < atoms.length; i++)
    for (let j = 0; j < i; j++) {
      const d = atoms[i].p.distanceTo(atoms[j].p);
      if (d < (sample === 'cup2' ? 2.55 : 2.65)) {
        bonds[i].push(j);
        bonds[j].push(i);
      }
    }
  return { atoms, corners, bonds, axes };
}

type Props = {
  sample: Sample;
  view?: View;
  update?: (v: View) => void;
  mode?: string;
  selected?: number[];
  pick?: (n: number) => void;
  small?: boolean;
};
// Orthographic projection keeps distances consistent as the crystal rotates.
// Painter's ordering and cached shaded spheres also work on Macs without WebGL.
export default function Crystal({
  sample,
  view = initial(sample),
  update,
  mode,
  selected = [],
  pick,
  small,
}: Props) {
  const canvas = useRef<HTMLCanvasElement>(null);
  const hits = useRef<{ x: number; y: number; r: number; i: number }[]>([]);
  const drag = useRef<{ x: number; y: number; start: View; move: boolean } | null>(null);
  const [size, setSize] = useState([0, 0]);
  const model = useMemo(() => geometry(sample, view.repeat), [sample, view.repeat.join(',')]);
  useEffect(() => {
    const ro = new ResizeObserver(([e]) => setSize([e.contentRect.width, e.contentRect.height]));
    ro.observe(canvas.current!);
    return () => ro.disconnect();
  }, []);
  useEffect(() => {
    const el = canvas.current!,
      ctx = el.getContext('2d')!,
      [w, h] = size;
    if (!w || !h) return;
    const d = Math.min(2, window.devicePixelRatio || 1);
    el.width = w * d;
    el.height = h * d;
    ctx.scale(d, d);
    const { atoms, corners, bonds, axes } = model;
    const base = initial(sample);
    const frame = (rot: number[]) => {
      const q = new Quaternion().fromArray(rot);
      const points = atoms.map((a) => a.p.clone().applyQuaternion(q));
      const box = new Box3().setFromPoints(points);
      if (view.cell) corners.forEach((c) => box.expandByPoint(c.clone().applyQuaternion(q)));
      return { q, box, points };
    };
    const { q, box, points } = frame(view.rotation);
    const center = box.getCenter(new Vector3());
    const extent = frame(base.rotation).box.getSize(new Vector3());
    const margin = atoms[0].radius * 2.3;
    const scale =
      Math.min(w / (extent.x + margin), h / (extent.y + margin)) * (small ? 0.85 : 0.76) * view.zoom;
    const project = (p: Vector3) =>
      new Vector3(
        w / 2 + view.pan[0] + (p.x - center.x) * scale,
        h / 2 + view.pan[1] - (p.y - center.y) * scale,
        p.z,
      );
    const coords = points.map(project);
    const line = (a: Vector3, b: Vector3, color: string, width: number) => {
      ctx.beginPath();
      ctx.moveTo(a.x, a.y);
      ctx.lineTo(b.x, b.y);
      ctx.lineWidth = width;
      ctx.strokeStyle = color;
      ctx.stroke();
    };
    if (view.cell) {
      const c = corners.map((p) => project(p.clone().applyQuaternion(q)));
      c.forEach((v, i) =>
        [1, 2, 4].forEach((bit) => {
          if (!(bit & i)) line(v, c[i | bit], '#66859a99', 1.1);
        }),
      );
    }
    const order = coords.map((p, i) => ({ p, i })).sort((a, b) => a.p.z - b.p.z);
    hits.current = [];
    const sprites = new Map<string, HTMLCanvasElement>();
    for (const { p, i } of order) {
      const { radius, element } = atoms[i],
        r = radius * scale * view.size;
      if (view.bonds)
        for (const j of bonds[i]) {
          if (coords[j].z < p.z || (coords[j].z === p.z && j < i)) continue;
          line(p, coords[j], '#778696', Math.max(1.5, scale * 0.24));
          line(p, coords[j], '#c9d2db', Math.max(1, scale * 0.13));
        }
      if (!sprites.has(element)) {
        const img = document.createElement('canvas');
        img.width = img.height = 256;
        const g = img.getContext('2d')!,
          gradient = g.createRadialGradient(90, 68, 1, 127, 123, 133);
        const stops =
          element === 'Cu'
            ? ['#fff4d8', '#ffc596', '#e79460', '#bc6238', '#883f29', '#c27247']
            : ['#f6fdff', '#b9d0ff', '#788ee1', '#465ab0', '#293877', '#5d72b4'];
        [0, 0.18, 0.48, 0.78, 0.94, 1].forEach((v, j) => gradient.addColorStop(v, stops[j]));
        g.fillStyle = gradient;
        g.beginPath();
        g.arc(128, 128, 127, 0, 2 * Math.PI);
        g.fill();
        sprites.set(element, img);
      }
      ctx.drawImage(sprites.get(element)!, p.x - r, p.y - r, 2 * r, 2 * r);
      hits.current.push({ x: p.x, y: p.y, r, i });
    }
    const marked = selected.map((i) => hits.current.find((a) => a.i === i)).filter((x) => !!x);
    marked.forEach(({ x, y, r }) => {
      ctx.beginPath();
      ctx.arc(x, y, r + 2, 0, 2 * Math.PI);
      ctx.strokeStyle = '#00968a';
      ctx.lineWidth = 3;
      ctx.stroke();
    });
    if (marked.length === 2) {
      ctx.setLineDash([5, 4]);
      line(coords[marked[0].i], coords[marked[1].i], '#005b54', 2);
      ctx.setLineDash([]);
    }
    if (!small) {
      const origin = new Vector3(59, h - 58, 0);
      axes.forEach((axis, i) => {
        const tip = axis.clone().normalize().applyQuaternion(q).multiplyScalar(32);
        tip.y *= -1;
        tip.add(origin);
        const color = ['#d36954', '#159175', '#567cdb'][i];
        line(origin, tip, color, 2);
        ctx.fillStyle = color;
        ctx.beginPath();
        ctx.arc(tip.x, tip.y, 3, 0, 2 * Math.PI);
        ctx.fill();
        ctx.font = 'bold 12px sans-serif';
        ctx.fillText('abc'[i], tip.x + 5, tip.y - 3);
      });
    }
  }, [model, view, selected, size, small, sample]);
  return (
    <canvas
      ref={canvas}
      role="img"
      aria-label={materials[sample].name + '三维结构'}
      style={{ cursor: small ? 'inherit' : mode === '测距' ? 'crosshair' : 'grab' }}
      onWheel={(e) =>
        update?.({ ...view, zoom: Math.max(0.25, Math.min(5, view.zoom * Math.exp(-e.deltaY * 0.002))) })
      }
      onPointerDown={(e) => {
        if (!update) return;
        e.currentTarget.setPointerCapture(e.pointerId);
        drag.current = { x: e.clientX, y: e.clientY, start: view, move: e.shiftKey || mode === '平移' };
      }}
      onPointerMove={(e) => {
        const a = drag.current;
        if (!a || !update) return;
        const x = e.clientX - a.x,
          y = e.clientY - a.y;
        if (a.move) update({ ...a.start, pan: [a.start.pan[0] + x, a.start.pan[1] + y] });
        else if (x || y) {
          const rot = new Quaternion().setFromAxisAngle(
            new Vector3(y, x, 0).normalize(),
            Math.hypot(x, y) * 0.008,
          );
          update({
            ...a.start,
            rotation: rot.multiply(new Quaternion().fromArray(a.start.rotation)).normalize().toArray(),
          });
        }
      }}
      onLostPointerCapture={() => (drag.current = null)}
      onPointerUp={(e) => {
        const a = drag.current;
        drag.current = null;
        if (!a || Math.hypot(e.clientX - a.x, e.clientY - a.y) > 4) return;
        const { left, top } = e.currentTarget.getBoundingClientRect();
        const hit = hits.current
          .slice()
          .reverse()
          .find((p) => Math.hypot(e.clientX - left - p.x, e.clientY - top - p.y) <= p.r);
        pick?.(hit?.i ?? -1);
      }}
    />
  );
}
