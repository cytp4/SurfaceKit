import { add, cart, cross, dot, norm, reciprocal } from './core.js';

export const surfaceMode = (mode) => mode === 'above' || mode === 'below';

// Heights and atom positions are physical Å, even for scaled or Direct POSCAR files.
export function surfaceFrame(state, element = '') {
  const n = state.normal;
  const flat = Math.hypot(n[0], n[1]) < 1e-10;
  const u = flat ? [1, 0, 0] : state.cell[0].map((x) => x / norm(state.cell[0]));
  const v = flat ? [0, 1, 0] : cross(n, u);
  let top = -Infinity,
    bottom = Infinity;
  for (const atom of state.atoms) {
    if (atom.new || (element && atom.elem !== element)) continue;
    const h = dot(atom.pos, n);
    top = Math.max(top, h);
    bottom = Math.min(bottom, h);
  }
  return { n, u, v, flat, top, bottom };
}

export function resolvePlacement(mode, vector, state, selected, frame) {
  if (!vector.every(Number.isFinite)) throw new Error('请完整填写三个坐标。');
  if (mode === 'cartesian') return vector;
  if (mode === 'direct') return cart(vector, state.cell);
  if (mode === 'relative') {
    const atom = state.atoms.find((a) => selected.has(a.uid));
    if (selected.size !== 1 || !atom) throw new Error('请在画布中选择一个参考原子。');
    return add(atom.pos, vector);
  }
  if (!surfaceMode(mode)) throw new Error('请选择放置方式。');
  const [x, y, h] = vector;
  if (h < 0) throw new Error('离面高度应为非负数，方向由上下表面决定。');
  const { n, u, v, top, bottom } = frame;
  if (!Number.isFinite(top)) throw new Error('没有可用的基准原子，请更换基准或使用笛卡尔坐标。');
  const level = mode === 'above' ? top + h : bottom - h;
  return n.map((d, i) => u[i] * x + v[i] * y + d * level);
}

// Mirror the current viewing window only. POSCAR always receives the unwrapped point.
export function displayedPoint(position, scene) {
  const fractional = reciprocal(scene.cell).map((axis) => dot(axis, position));
  const shift = fractional.map((value, i) => {
    const start = (scene.frameOrigin?.[i] ?? 0) - (scene.repeatOrigin?.[i] ?? 0);
    return scene.displayPbc?.[i] ? -Math.floor(value - start + 1e-10) : 0;
  });
  return { point: add(position, cart(shift, scene.cell)), shift, fractional };
}
