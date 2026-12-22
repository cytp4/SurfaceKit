import * as THREE from './vendor/three/build/three.module.min.js';
import {capturePng, styledSegments, trackballControls} from './view-tools.js';

export function drawZone(container, zone, appearance) {
  const scene = new THREE.Scene();
  scene.background = new THREE.Color('#f5f7f8');
  const renderer = new THREE.WebGLRenderer({antialias: true});
  renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
  container.replaceChildren(renderer.domElement);
  const camera = new THREE.PerspectiveCamera(35, 1, 0.01, 100);
  const radius = Math.max(...zone.vertices.map(v => Math.hypot(...v)));
  const vertices = zone.vertices.map(v => v.map(x => x / radius));
  const faces = new THREE.BufferGeometry();
  faces.setAttribute('position', new THREE.Float32BufferAttribute(vertices.flat(), 3));
  faces.setIndex(zone.triangles.flat());
  const material = new THREE.MeshBasicMaterial({side: THREE.DoubleSide, transparent: true, depthWrite: false});
  scene.add(new THREE.Mesh(faces, material));
  const positions = zone.edges.flatMap(edge => edge.flatMap(i => vertices[i]));
  let edges, style, placed = [];

  const colors = ['#b74545', '#29805c', '#355da7'];
  const overlay = document.createElement('div');
  overlay.className = 'bz-labels';
  container.append(overlay);
  const axes = zone.reciprocal_vectors.map((vector, index) => {
    const direction = new THREE.Vector3(...vector).normalize();
    const length = 1.13, color = colors[index], name = ['a*', 'b*', 'c*'][index];
    scene.add(new THREE.ArrowHelper(direction, new THREE.Vector3(), length, color, 0.12, 0.055));
    const label = document.createElement('span');
    label.className = 'bz-axis';
    label.style.color = color;
    label.textContent = name;
    label.title = name + ' · ' + vector.map(x => x.toFixed(4)).join(', ') + ' Å⁻¹';
    overlay.append(label);
    return {anchor: direction.multiplyScalar(length), label, name, color, axis: true};
  });

  const markers = new THREE.Group();
  const markerGeometry = new THREE.SphereGeometry(.018, 14, 10);
  const markerMaterial = new THREE.MeshBasicMaterial({color: '#202d33', transparent: true, depthTest: false, depthWrite: false});
  const points = (zone.special_points || [{label: 'Γ', position: [0, 0, 0]}]).map(point => {
    const marker = new THREE.Mesh(markerGeometry, markerMaterial);
    marker.position.set(...point.position).divideScalar(radius);
    marker.renderOrder = 4;
    markers.add(marker);
    const label = document.createElement('span');
    label.className = 'bz-point';
    label.textContent = point.label;
    label.title = point.label + ' · ' + point.position.map(x => x.toFixed(4)).join(', ') + ' Å⁻¹';
    overlay.append(label);
    return {anchor: marker.position, label, name: point.label, color: '#202d33', axis: false};
  });
  scene.add(markers);
  const projected = new THREE.Vector3();
  const origin = new THREE.Vector3();
  const labels = [...axes, ...points];
  function placeLabels() {
    const width = container.clientWidth, height = container.clientHeight;
    const offsets = [[9,-19], [10,6], [-28,-19], [-28,6], [-8,-35], [18,15], [-36,-31], [-42,17]];
    origin.set(0,0,0).project(camera);
    const center = [(origin.x + 1) * width / 2, (1 - origin.y) * height / 2];
    const onScreen = labels.flatMap(({anchor, label, ...item}) => {
      projected.copy(anchor).project(camera);
      const x = (projected.x + 1) * width / 2, y = (1 - projected.y) * height / 2;
      label.hidden = (!item.axis&&!style?.labels) || projected.z < -1 || projected.z > 1 || x < 0 || x > width || y < 0 || y > height;
      return label.hidden ? [] : [{...item, label, x, y}];
    });
    const occupied = onScreen.map(({x,y}) => [x-2,y-2,x+2,y+2]);
    placed = [];
    for (const {label, name, axis, color, x, y} of onScreen) {
      const w = 10 + name.length*8, h = 19;
      const dx=x-center[0], dy=y-center[1], length=Math.max(1,Math.hypot(dx,dy));
      const nearTip = [dx/length*(10+w/2)-w/2,dy/length*(10+h/2)-h/2];
      const candidates = (axis?[nearTip,...offsets]:offsets)
        .map(([a,b]) => [Math.max(2, Math.min(width-w-2,x+a)), Math.max(2, Math.min(height-h-2,y+b))]);
      const [left,top] = candidates.find(([a,b]) => occupied.every(([l,t,r,d]) => a+w+2<l || a>r+2 || b+h+2<t || b>d+2))
        || candidates[0];
      occupied.push([left,top,left+w,top+h]);
      placed.push({name,left,top,w,h,color,axis});
      label.style.transform = 'translate(' + left + 'px,' + top + 'px)';
    }
  }

  function render() {
    renderer.render(scene, camera);
    placeLabels();
  }
  const controls = trackballControls(camera, renderer.domElement, render);
  function resize() {
    camera.aspect = container.clientWidth / Math.max(1, container.clientHeight);
    camera.updateProjectionMatrix();
    renderer.setSize(container.clientWidth, container.clientHeight);
    render();
  }
  function fit() {
    const distance = 4.5 * Math.max(1, 1 / camera.aspect);
    controls.target.set(0,0,0);
    if (zone.dimension === 2) {
      const a = new THREE.Vector3(...zone.reciprocal_vectors[0]);
      const b = new THREE.Vector3(...zone.reciprocal_vectors[1]);
      camera.position.crossVectors(a,b).setLength(distance);
      camera.up.crossVectors(camera.position,a).normalize();
    } else {
      camera.position.set(1,-1.4,1.05).setLength(distance);
      camera.up.set(0,0,1);
    }
    controls.update();
    render();
  }
  function setStyle(nextStyle) {
    style = nextStyle;
    material.color.set(style.fillColor);
    material.opacity = style.opacity;
    markers.visible = style.labels;
    overlay.classList.toggle('plain-labels', !style.labelBackground);
    if (edges) {
      scene.remove(edges);
      edges.geometry.dispose();
      edges.material.dispose();
    }
    edges = styledSegments(positions, {color: style.lineColor, style: style.lineStyle, scale: 1});
    edges.material.transparent = true;
    edges.renderOrder = 2;
    scene.add(edges);
    render();
  }
  const observer = new ResizeObserver(resize);
  observer.observe(container);
  resize();
  setStyle(appearance);
  fit();
  return {fit, setStyle,
    png(longSide) {
      return capturePng(renderer, render, longSide, (ctx, width, height) => {
        ctx.scale(width / container.clientWidth, height / container.clientHeight);
        ctx.textBaseline = 'middle';
        for (const {name,left,top,w,h,color,axis} of placed) {
          if (!axis && style.labelBackground) {
            ctx.fillStyle = '#f5f7f8ee';
            ctx.beginPath();
            ctx.roundRect(left,top,w,h,4);
            ctx.fill();
          }
          ctx.font = (axis?'700':'600') + ' 12px "Segoe UI", sans-serif';
          ctx.fillStyle = color;
          ctx.fillText(name,left+4,top+h/2);
        }
      });
    },
    dispose() {
      observer.disconnect();
      controls.dispose();
      faces.dispose();
      material.dispose();
      edges.geometry.dispose();
      edges.material.dispose();
      markerGeometry.dispose();
      markerMaterial.dispose();
      scene.traverse(object => {if (object.type === 'ArrowHelper') object.dispose();});
      renderer.dispose();
      renderer.forceContextLoss();
      container.replaceChildren();
    }
  };
}
