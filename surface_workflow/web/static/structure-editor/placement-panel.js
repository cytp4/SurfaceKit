import { surfaceFrame, surfaceMode, resolvePlacement, displayedPoint } from './placement.js';
const $ = (id) => document.getElementById(id);
const xyz = ['x', 'y', 'z'].map((k) => $('add-' + k));
const fixed = (x) => (Math.abs(x) < 0.00005 ? 0 : x).toFixed(4);

export function placementPanel({ getContext, send, estimate, commit, saveAxes }) {
  const mode = $('add-mode'),
    element = $('add-element'),
    reference = $('add-reference');
  const submit = $('add-btn'),
    card = $('add-preview'),
    note = $('add-note');
  const details = submit.closest('details');
  const controls = submit.closest('section');
  const axes = [$('add-axes'), $('show-axes')];
  let lastState,
    frame,
    pending,
    timer,
    sequence = 0,
    radii,
    paused = false;
  let lastMode = mode.value,
    shown = false;
  const inputs = new Map();
  const coords = () => xyz.map((input) => input.valueAsNumber);
  const clear = () => {
    pending = null;
    if (shown) send('placement', { candidate: null });
    shown = false;
  };
  function visible() {
    const { state, blocked } = getContext();
    return (
      state?.atoms &&
      !blocked &&
      !$('panel-edit').hidden &&
      (!details || details.open) &&
      !document.body.classList.contains('side-closed')
    );
  }
  function labels() {
    const relative = surfaceMode(mode.value),
      automatic = mode.value === 'surface-top';
    $('add-vector').hidden = automatic;
    $('add-top').hidden = !automatic;
    $('add-reference-row').hidden = !relative;
    const names = relative
      ? [...(frame.flat ? ['X', 'Y'] : ['U', 'V']), '离面高度']
      : mode.value === 'direct'
        ? ['a', 'b', 'c']
        : mode.value === 'relative'
          ? ['ΔX', 'ΔY', 'ΔZ']
          : ['X', 'Y', 'Z'];
    xyz.forEach(
      (field, i) =>
        (field.previousElementSibling.textContent = names[i] + (mode.value === 'direct' ? '' : ' / Å')),
    );
    const side = mode.value === 'above' ? '上' : '下';
    if (relative && Number.isFinite(frame.top)) {
      const height = mode.value === 'above' ? frame.top : frame.bottom;
      note.textContent =
        side +
        '表面 ' +
        (frame.flat && frame.n[2] > 0 ? 'Z' : '法向投影') +
        ' = ' +
        fixed(height) +
        ' Å。' +
        (frame.flat ? '高度沿表面向外量取。' : 'U 沿 a，V 沿法向 × U。高度沿表面向外量取。');
    } else if (mode.value === 'cartesian') {
      note.textContent =
        '以 POSCAR 原点为准。' +
        (frame.flat && frame.n[2] > 0 && Number.isFinite(frame.top)
          ? '基准原子 Z 范围 ' + fixed(frame.bottom) + ' – ' + fixed(frame.top) + ' Å。'
          : '');
    } else
      note.textContent =
        {
          direct: '沿晶格矢量 a、b、c 的分数坐标。',
          relative: '以选中原子的原始位置为基准，输入笛卡尔偏移。',
        }[mode.value] || '';
    note.hidden = !note.textContent;
  }
  function bindState(state) {
    if (lastState === state) return;
    lastState = state;
    const prev = reference.value;
    const symbols = new Set(state.atoms.filter((a) => !a.new).map((a) => a.elem));
    reference.replaceChildren(
      new Option('本版本原有原子', ''),
      ...[...symbols].map((el) => new Option('仅原有 ' + el, el)),
    );
    if (symbols.has(prev)) reference.value = prev;
    frame = surfaceFrame(state, reference.value);
  }
  function feedback(message, kind = '') {
    card.dataset.kind = kind;
    card.textContent = message;
    card.hidden = !message;
  }
  function refresh({ resume = false } = {}) {
    if (resume) paused = false;
    const request = ++sequence;
    clearTimeout(timer);
    const { state, scene, selection, busy, blocked } = getContext();
    if (!state?.atoms) return;
    if (!controls.inert && state !== lastState) paused = false;
    bindState(state);
    labels();
    submit.disabled = true;
    pending = null;
    if (!visible() || paused || blocked) {
      clear();
      feedback(paused ? '已添加。修改坐标或元素可继续预览。' : '');
      return;
    }
    const symbol = element.value.trim(),
      chosen = mode.value,
      vector = coords();
    const minimum = $('add-min').valueAsNumber;
    const ids = new Set(selection);
    const calculate = async () => {
      try {
        if (!radii) {
          const res = await fetch('./ase-covalent-radii.json');
          if (!res.ok) throw new Error('读取元素半径失败。');
          radii = await res.json();
        }
        if (request !== sequence) return;
        if (!Object.hasOwn(radii, symbol)) throw new Error('请填写有效的元素符号，如 Cu 或 P。');
        if (!(minimum >= 0.1 && minimum <= 5)) throw new Error('最小间距需在 0.1 至 5 Å 之间。');
        const automatic = chosen === 'surface-top';
        const top = automatic ? await estimate(symbol, [...ids]) : null;
        if (request !== sequence) return;
        const position = top ? top.position : resolvePlacement(chosen, vector, state, ids, frame);
        if (!position.every(Number.isFinite)) throw new Error('坐标超出数值范围。');
        // Undo/redo can restore an atom while its placement form is still open.
        const occupied = state.atoms.find((a) =>
          a.pos.every((v, axis) => Math.abs(v - position[axis]) < 1e-8),
        );
        if (occupied) {
          clear();
          feedback('此位置已有 ' + occupied.elem + ' 原子（#' + occupied.index + '），请调整坐标。', 'warn');
          return;
        }
        const { point, shift, fractional } = displayedPoint(position, scene);
        const image = shift.some(Boolean);
        const outside = fractional.some((x) => x < -1e-9 || x >= 1 + 1e-9);
        const hint = image ? '画面显示周期像，写入保留原坐标。' : outside ? '位置超出输入晶胞，请核对。' : '';
        const where =
          frame.flat && frame.n[2] > 0 && Number.isFinite(frame.top) && !surfaceMode(chosen)
            ? position[2] < frame.bottom
              ? '下表面下方 ' + fixed(frame.bottom - position[2]) + ' Å'
              : position[2] > frame.top
                ? '上表面上方 ' + fixed(position[2] - frame.top) + ' Å'
                : '在基准原子高度范围内'
            : '';
        feedback(
          [symbol + ' · 预览坐标 / Å', '(' + position.map(fixed).join(', ') + ')', where, hint]
            .filter(Boolean)
            .join('\n'),
          hint ? 'warn' : '',
        );
        if (top)
          $('add-estimate-result').textContent =
            '#' + top.index + ' ' + top.support + ' · 距离 ' + fixed(top.length) + ' Å';
        pending = { element: symbol, mode: chosen, vector, position, minimum, top };
        shown = true;
        send('placement', { candidate: { position: point, symbol, radius: radii[symbol], image } });
        submit.disabled = busy;
      } catch (e) {
        if (request !== sequence) return;
        clear();
        feedback(e.message, 'error');
      }
    };
    if (chosen === 'surface-top') {
      clear();
      $('add-estimate-result').textContent = '';
      feedback('正在估算顶位…');
      timer = setTimeout(calculate, 100);
    } else void calculate();
  }
  function changeMode() {
    inputs.set(
      lastMode,
      xyz.map((input) => input.value),
    );
    const current = mode.value;
    const previous = inputs.get(current);
    const [x, y] =
      lastMode === 'cartesian' || surfaceMode(lastMode)
        ? [xyz[0].value, xyz[1].value]
        : inputs.get('cartesian') || ['0', '0'];
    const values =
      previous ??
      (surfaceMode(current)
        ? [x, y, '2']
        : current === 'direct'
          ? ['0.5', '0.5', '0.8']
          : current === 'relative'
            ? ['0', '0', '2']
            : ['0', '0', '15']);
    xyz.forEach((input, i) => (input.value = values[i]));
    lastMode = current;
    refresh({ resume: true });
  }
  mode.onchange = changeMode;
  reference.onchange = () => {
    lastState = null;
    refresh({ resume: true });
  };
  for (const field of [...xyz, element, $('add-min')]) field.oninput = () => refresh({ resume: true });
  $('add-estimate').onclick = () => refresh({ resume: true });
  for (const checkbox of axes)
    checkbox.onchange = () => {
      for (const item of axes) item.checked = checkbox.checked;
      saveAxes(checkbox.checked);
    };
  details?.addEventListener('toggle', () => refresh({ resume: details.open }));
  const observer = new MutationObserver(() => refresh());
  observer.observe($('panel-edit'), { attributes: true, attributeFilter: ['hidden'] });
  let sideClosed = document.body.classList.contains('side-closed');
  const sidebar = new MutationObserver(() => {
    const next = document.body.classList.contains('side-closed');
    if (next !== sideClosed) {
      sideClosed = next;
      refresh();
    }
  });
  sidebar.observe(document.body, { attributes: true, attributeFilter: ['class'] });
  submit.onclick = async () => {
    if (!pending || !visible() || getContext().busy) return;
    const data = pending;
    paused = true;
    controls.inert = true;
    refresh();
    feedback('正在检查原子间距…');
    try {
      const ok = await commit(data);
      paused = ok;
    } finally {
      controls.inert = false;
      refresh();
    }
  };
  function selectionChanged() {
    if (!controls.inert && (mode.value === 'relative' || mode.value === 'surface-top'))
      refresh({ resume: true });
  }
  return {
    refresh,
    selectionChanged,
    init(show) {
      axes.forEach((field) => (field.checked = show));
      lastMode = mode.value;
      refresh();
    },
  };
}
