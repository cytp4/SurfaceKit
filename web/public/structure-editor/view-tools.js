import * as THREE from './vendor/three/build/three.module.min.js';

export function styledSegments(positions, {color, style = 'solid', scale = 1, opacity = 1}) {
  const geometry = new THREE.BufferGeometry().setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  const basic = {color, opacity, transparent: opacity < 1, depthWrite: false};
  const material = style === 'solid' ? new THREE.LineBasicMaterial(basic) : new THREE.LineDashedMaterial({
    ...basic, dashSize: scale * (style === 'dotted' ? .025 : .11), gapSize: scale * .07,
  });
  const lines = new THREE.LineSegments(geometry, material);
  if (style !== 'solid') lines.computeLineDistances();
  return lines;
}

export async function capturePng(renderer, render, longSide, composite) {
  const size = renderer.getSize(new THREE.Vector2());
  const pixelRatio = renderer.getPixelRatio();
  const scale = longSide ? longSide / Math.max(size.x, size.y) : pixelRatio;
  const width = Math.round(size.x * scale), height = Math.round(size.y * scale);
  const gl = renderer.getContext();
  const limit = Math.min(gl.getParameter(gl.MAX_RENDERBUFFER_SIZE), gl.getParameter(gl.MAX_TEXTURE_SIZE));
  if (!width || !height || Math.max(width, height) > limit || width * height > 32_000_000) {
    throw new Error('所选 PNG 尺寸超出显卡或内存限制，请选择较小分辨率。');
  }
  let encoded;
  try {
    renderer.setPixelRatio(1);
    renderer.setSize(width, height, false);
    render();
    let canvas = renderer.domElement;
    if (composite) {
      const output = document.createElement('canvas');
      output.width = width;
      output.height = height;
      const context = output.getContext('2d');
      context.drawImage(canvas, 0, 0);
      composite(context, width, height, scale);
      canvas = output;
    }
    encoded = new Promise((resolve, reject) => canvas.toBlob(blob => {
      if (blob) resolve(blob);
      else reject(new Error('PNG 编码失败，请降低分辨率后重试。'));
    }, 'image/png'));
  } finally {
    renderer.setSize(size.x, size.y, false);
    renderer.setPixelRatio(pixelRatio);
    render();
  }
  return {blob: await encoded, width, height};
}

// A free trackball in camera coordinates. Pointer capture keeps rotation
// continuous at the viewport edges and prevents a drag from selecting atoms.
export function trackballControls(camera, canvas, render, onEnd = () => {}) {
  const target = new THREE.Vector3();
  const listeners = new AbortController();
  let drag = null, raf = 0, wheelTimer;
  const controls = {target, enabled: true, sensitivity: 1, update() { camera.lookAt(target); }, dispose};
  const offset = new THREE.Vector3(), quaternion = new THREE.Quaternion();
  const scratch = new THREE.Vector3(), second = new THREE.Vector3();
  const signal = listeners.signal;
  canvas.style.touchAction = 'none';
  canvas.style.cursor = 'grab';

  function draw() {
    if (!raf) raf = requestAnimationFrame(() => {raf = 0; render();});
  }
  function sphere(out, x, y, bounds) {
    const radius = Math.max(1, Math.min(bounds.width, bounds.height) / (2 * controls.sensitivity));
    const u = (x - bounds.left - bounds.width / 2) / radius;
    const v = (bounds.top + bounds.height / 2 - y) / radius;
    const r = u*u + v*v;
    return out.set(u, v, r < .5 ? Math.sqrt(1-r) : .5 / Math.sqrt(r)).normalize();
  }
  function down(event) {
    if (!controls.enabled || drag || event.button > 2) return;
    drag = {id: event.pointerId, x: event.clientX, y: event.clientY,
      pan: controls.panMode || event.button !== 0 || event.shiftKey, changed: false};
    canvas.setPointerCapture(event.pointerId);
    canvas.style.cursor = 'grabbing';
    event.preventDefault();
    event.stopImmediatePropagation();
  }
  function move(event) {
    if (!drag || event.pointerId !== drag.id || !controls.enabled) return;
    event.stopImmediatePropagation();
    const dx = event.clientX - drag.x, dy = event.clientY - drag.y;
    if (!drag.changed && Math.hypot(dx, dy) < 4) return;
    drag.changed = true;
    const bounds = canvas.getBoundingClientRect();
    offset.subVectors(camera.position, target);
    if (drag.pan) {
      const span = camera.isOrthographicCamera ? (camera.top - camera.bottom) / camera.zoom
        : 2 * offset.length() * Math.tan(THREE.MathUtils.degToRad(camera.fov / 2));
      scratch.set(-dx, dy, 0).multiplyScalar(span / Math.max(1, bounds.height)).applyQuaternion(camera.quaternion);
      target.add(scratch);
      camera.position.copy(target).add(offset);
    } else {
      sphere(scratch, drag.x, drag.y, bounds).applyQuaternion(camera.quaternion);
      sphere(second, event.clientX, event.clientY, bounds).applyQuaternion(camera.quaternion);
      quaternion.setFromUnitVectors(second, scratch);
      camera.position.copy(offset.applyQuaternion(quaternion)).add(target);
      camera.up.applyQuaternion(quaternion).normalize();
    }
    drag.x = event.clientX;
    drag.y = event.clientY;
    controls.update();
    draw();
  }
  function end(event) {
    if (!drag || event.pointerId !== drag.id) return;
    if (drag.changed) onEnd();
    drag = null;
    canvas.style.cursor = controls.enabled ? 'grab' : 'crosshair';
    event.stopImmediatePropagation();
  }
  function wheel(event) {
    if (!controls.enabled) return;
    event.preventDefault();
    event.stopImmediatePropagation();
    const pixels = event.deltaY * (event.deltaMode === 1 ? 16 : event.deltaMode === 2 ? canvas.clientHeight : 1);
    const scale = Math.exp(THREE.MathUtils.clamp(pixels, -400, 400) / 550);
    if (camera.isOrthographicCamera) {
      camera.zoom = THREE.MathUtils.clamp(camera.zoom / scale, .15, 30);
      camera.updateProjectionMatrix();
    } else {
      offset.subVectors(camera.position, target);
      camera.position.copy(offset.setLength(THREE.MathUtils.clamp(offset.length() * scale, .75, 60))).add(target);
    }
    draw();
    clearTimeout(wheelTimer);
    wheelTimer = setTimeout(onEnd, 160);
  }
  function dispose() {
    listeners.abort();
    cancelAnimationFrame(raf);
    clearTimeout(wheelTimer);
    drag = null;
  }
  canvas.addEventListener('pointerdown', down, {signal, capture: true});
  canvas.addEventListener('pointermove', move, {signal, capture: true});
  for (const type of ['pointerup', 'pointercancel', 'lostpointercapture']) canvas.addEventListener(type, end, {signal, capture: true});
  canvas.addEventListener('wheel', wheel, {signal, passive: false, capture: true});
  canvas.addEventListener('contextmenu', event => event.preventDefault(), {signal});
  return controls;
}
