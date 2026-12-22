import { strict as assert } from 'node:assert';
import test from 'node:test';
import { surfaceFrame, resolvePlacement, displayedPoint } from '../web/public/structure-editor/placement.js';
import { dot, sub } from '../web/public/structure-editor/core.js';

const slab = {
  normal: [0, 0, 1],
  cell: [
    [10, 0, 0],
    [5, 8, 0],
    [0, 0, 18],
  ],
  atoms: [
    { uid: 'bottom', elem: 'Cu', pos: [0, 0, 6] },
    { uid: 'top', elem: 'Cu', pos: [1, 2, 12] },
    { uid: 'ads', elem: 'P', pos: [1, 2, 14] },
    { uid: 'new', elem: 'P', pos: [1, 2, 16], new: true },
  ],
};
const selected = new Set(['top']);
test('same input values have distinct meanings in each coordinate mode', () => {
  const position = (mode) => resolvePlacement(mode, [1, 1, 1], slab, selected, surfaceFrame(slab, 'Cu'));
  assert.deepEqual(position('cartesian'), [1, 1, 1]);
  assert.deepEqual(position('direct'), [15, 8, 18]);
  assert.deepEqual(position('relative'), [2, 3, 13]);
  assert.deepEqual(position('above'), [1, 1, 13]);
  assert.deepEqual(position('below'), [1, 1, 5]);
  assert.equal(surfaceFrame(slab).top, 14);
  assert.throws(() => resolvePlacement('relative', [1, 1, 1], slab, new Set()), /参考原子/);
  assert.throws(() => resolvePlacement('below', [1, 1, -2], slab, selected, surfaceFrame(slab)), /非负/);
  assert.throws(
    () => resolvePlacement('above', [1, 1, 2], slab, selected, surfaceFrame(slab, 'Au')),
    /基准原子/,
  );
});
test('tilted a/b planes use signed physical height along the normal', () => {
  const state = {
    ...slab,
    cell: [
      [4, 0, 0],
      [1, 4, 3],
      [0, 0, 20],
    ],
    normal: [0, -0.6, 0.8],
  };
  const frame = surfaceFrame(state, 'Cu');
  const above = resolvePlacement('above', [1, 2, 2], state, selected, frame);
  const below = resolvePlacement('below', [1, 2, 2], state, selected, frame);
  for (const [point, target] of [
    [above, frame.top + 2],
    [below, frame.bottom - 2],
  ]) {
    assert.ok(Math.abs(dot(point, frame.n) - target) < 1e-10);
    assert.ok(Math.abs(dot(point, frame.u) - 1) < 1e-10);
    assert.ok(Math.abs(dot(point, frame.v) - 2) < 1e-10);
  }
  assert.ok(Math.abs(Math.hypot(...sub(above, below)) - (frame.top - frame.bottom + 4)) < 1e-10);
});
test('only the preview can move to another periodic image', () => {
  const pos = [1, 1, 1];
  const scene = { cell: slab.cell, displayPbc: [true, true, false], frameOrigin: [0, 0, 0] };
  assert.deepEqual(displayedPoint(pos, scene).point, pos);
  assert.deepEqual(displayedPoint(pos, { ...scene, frameOrigin: [0.2, 0, 0] }).point, [11, 1, 1]);
  assert.deepEqual(
    displayedPoint(pos, { ...scene, frameOrigin: [-1, -1, 0], repeatOrigin: [-1, -1, 0] }).point,
    pos,
  );
  assert.deepEqual(pos, [1, 1, 1]);
});
