import * as T from './vendor/three/build/three.module.min.js';

// The ghost is separate from the pickable WEAS atom mesh and from the POSCAR ledger.
export function placementGuides(root, tjs, render) {
  const layer = document.createElement('canvas');
  layer.id = 'placement-guides';
  layer.style.cssText = 'position:absolute;inset:0;width:100%;height:100%;pointer-events:none;z-index:6';
  root.after(layer);
  const ctx = layer.getContext('2d');
  const ghost = new T.Mesh(
    new T.SphereGeometry(1, 32, 20),
    new T.MeshPhongMaterial({
      color: '#12b9a2',
      transparent: true,
      opacity: 0.52,
      depthWrite: false,
      shininess: 36,
    }),
  );
  ghost.name = 'placement-preview';
  ghost.visible = false;
  ghost.renderOrder = 5;
  tjs.scene.add(ghost);
  let candidate = null,
    exporting = false;
  const observer = new ResizeObserver(() => requestAnimationFrame(render));
  observer.observe(root);
  function draw(options) {
    const w = root.clientWidth,
      h = root.clientHeight,
      ratio = window.devicePixelRatio || 1;
    if (!w || !h) return;
    if (layer.width !== Math.round(w * ratio) || layer.height !== Math.round(h * ratio)) {
      layer.width = Math.round(w * ratio);
      layer.height = Math.round(h * ratio);
    }
    ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
    ctx.clearRect(0, 0, w, h);
    const camera = tjs.camera;
    const project = (vector) => {
      const p = vector.project(camera);
      return [((1 + p.x) * w) / 2, ((1 - p.y) * h) / 2];
    };
    const dark = options.background === '#182631';
    const stroke = dark ? '#182631' : '#f5f7f8';
    function text(value, x, y, color, align = 'center') {
      ctx.font = '600 12px system-ui';
      ctx.textAlign = align;
      ctx.textBaseline = 'middle';
      ctx.strokeStyle = stroke;
      ctx.lineWidth = 3;
      ctx.strokeText(value, x, y);
      ctx.fillStyle = color;
      ctx.fillText(value, x, y);
    }
    const unit = (camera.top - camera.bottom) / (camera.zoom * h);
    if (options.showAxes) {
      const [x, y] = project(new T.Vector3(0, 0, 0));
      ctx.lineJoin = 'round';
      for (let i = 0; i < 3; i++) {
        const color = ['#d94b40', '#09876a', '#396dd6'][i];
        const [a, b] = project(new T.Vector3().setComponent(i, 42 * unit));
        const angle = Math.atan2(b - y, a - x);
        if (Math.hypot(a - x, b - y) < 5) continue;
        ctx.beginPath();
        ctx.moveTo(x, y);
        ctx.lineTo(a, b);
        ctx.lineWidth = 4;
        ctx.strokeStyle = stroke;
        ctx.stroke();
        ctx.lineWidth = 2.1;
        ctx.strokeStyle = color;
        ctx.stroke();
        ctx.save();
        ctx.translate(a, b);
        ctx.rotate(angle);
        ctx.beginPath();
        ctx.moveTo(1, 0);
        ctx.lineTo(-6, -3.2);
        ctx.lineTo(-6, 3.2);
        ctx.fillStyle = color;
        ctx.fill();
        ctx.restore();
        const labelX = a + 10 * Math.cos(angle),
          labelY = b + 10 * Math.sin(angle);
        const preview = candidate && project(ghost.position.clone());
        const offset = preview && Math.hypot(labelX - preview[0], labelY - preview[1]) < 19 ? 16 : 0;
        text('XYZ'[i], labelX + offset * Math.cos(angle), labelY + offset * Math.sin(angle), color);
      }
      ctx.beginPath();
      ctx.arc(x, y, 3.4, 0, Math.PI * 2);
      ctx.fillStyle = dark ? '#fff' : '#31465c';
      ctx.fill();
      text('O', x - 8, y + 10, ctx.fillStyle);
    }
    if (candidate && !exporting) {
      const [x, y] = project(ghost.position.clone());
      const r = Math.max(8, ghost.scale.x / unit + 3);
      const color = dark ? '#71ebd7' : '#007b71';
      ctx.beginPath();
      ctx.arc(x, y, r, 0, Math.PI * 2);
      ctx.setLineDash([4, 3]);
      ctx.lineWidth = 1.6;
      ctx.strokeStyle = color;
      ctx.stroke();
      ctx.setLineDash([]);
      const label = candidate.symbol + (candidate.image ? ' · 周期像预览' : ' · 预览');
      if (x < 0 || x > w || y < 0 || y > h) text('预览点在画面外，可点击归位', w / 2, h - 28, color);
      else
        text(label, Math.min(w - 54, Math.max(54, x + r + 28)), y < r + 22 ? y + r + 10 : y - r - 8, color);
    }
  }
  function update(options) {
    ghost.visible = !!candidate && !exporting;
    if (candidate) {
      ghost.position.fromArray(candidate.position);
      ghost.scale.setScalar(candidate.radius * options.atomScale);
    }
  }
  return {
    draw,
    update,
    set(next) {
      candidate = next;
    },
    get point() {
      return candidate?.position;
    },
    capture(fn) {
      exporting = true;
      try {
        return fn();
      } finally {
        exporting = false;
        render();
      }
    },
    dispose() {
      observer.disconnect();
      ghost.removeFromParent();
      ghost.geometry.dispose();
      ghost.material.dispose();
      layer.remove();
    },
  };
}
