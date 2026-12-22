// Reuse the editor controls and their event listeners. Keep the WebGL iframe mounted.
const $ = (id) => document.getElementById(id);
const find = (selector) => document.querySelector(selector);
const icons = {
  rotate: 'M5 5v5h5 M5 10a8 8 0 1 1 0 5',
  pan: 'M12 2v20M2 12h20M9 5l3-3 3 3M9 19l3 3 3-3M5 9l-3 3 3 3M19 9l3 3-3 3',
  measure: 'M3 16L16 3l5 5L8 21zM13 6l3 3M10 9l2 2M7 12l3 3',
  minus: 'M17 10a7 7 0 1 1-14 0 7 7 0 0 1 14 0M15 15l6 6M7 10h6',
  plus: 'M17 10a7 7 0 1 1-14 0 7 7 0 0 1 14 0M15 15l6 6M7 10h6M10 7v6',
  fit: 'M20 12a8 8 0 1 1-16 0 8 8 0 0 1 16 0M2 12h4M18 12h4M12 2v4M12 18v4M14 12a2 2 0 1 1-4 0 2 2 0 0 1 4 0',
  expand: 'M4 9V4h5M15 4h5v5M20 15v5h-5M9 20H4v-5M4 4l6 6M20 4l-6 6M4 20l6-6M20 20l-6-6',
  collapse: 'M9 4v5H4M15 4v5h5M15 20v-5h5M9 20v-5H4M4 4l5 5M20 4l-5 5M4 20l5-5M20 20l-5-5',
  side: 'M15 6l-6 6 6 6',
};
function make(tag, cls, text) {
  const node = document.createElement(tag);
  if (cls) node.className = cls;
  if (text) node.textContent = text;
  return node;
}
function tool(name, title, showText = false, button = make('button')) {
  button.title = title;
  button.type = 'button';
  button.setAttribute('aria-label', title);
  const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
  svg.setAttribute('viewBox', '0 0 24 24');
  const path = document.createElementNS(svg.namespaceURI, 'path');
  path.setAttribute('d', icons[name]);
  svg.append(path);
  button.replaceChildren(svg);
  if (showText) button.append(title);
  return button;
}

function prepareSidebar(switchTab) {
  const controls = find('.controls');
  const tabs = find('.control-tabs');
  const crystal = make('button', null, '晶胞');
  crystal.dataset.tab = 'crystal';
  tabs.querySelector('[data-tab="display"]').before(crystal);
  const panel = make('div', 'tab-panel');
  panel.id = 'panel-crystal';
  panel.hidden = true;
  $('panel-display').before(panel);
  function section(target, title, ...children) {
    const group = make('section');
    group.append(make('h2', null, title), ...children);
    target.append(group);
    return group;
  }
  section(
    panel,
    '扩胞显示',
    $('repeat-form'),
    make('p', 'hint', '只复制画面中的周期图像，保存的结构和原子数保持不变。'),
  );
  section(panel, '晶胞信息与转换', find('.crystal-summary'), $('cell-forms'));
  section(panel, '布里渊区', $('open-bz'));
  find('.crystal-tools').remove();
  const settings = section($('panel-display'), '观察视角与图片导出', $('view'), find('.png-size'), $('png'));
  $('panel-display').prepend(settings);
  // Both buttons open the same settings dialog. Keep the one inside the bond section.
  $('bond-settings').replaceWith($('view-settings'));
  $('view-settings').textContent = '原子颜色、连键与边框设置';
  $('view-settings').classList.add('wide');
  const note = find('.method-note');
  note.previousElementSibling.append(note);
  for (const tab of controls.querySelectorAll('.tab-panel')) {
    const groups = tab.querySelectorAll(':scope > section');
    groups.forEach((group, i) => {
      const details = make('details', 'tool-group');
      const summary = make('summary');
      const heading = group.querySelector('h2');
      summary.append(
        make('span', 'number', String(i + 1).padStart(2, '0')),
        make('strong', null, heading.textContent),
      );
      if (group.contains($('selected-count'))) summary.append($('selected-count'));
      (group.querySelector('.section-title') || heading).remove();
      group.before(details);
      details.append(summary, group);
      details.addEventListener('toggle', () => {
        if (!details.open) return;
        for (const sibling of tab.children) if (sibling !== details) sibling.open = false;
        requestAnimationFrame(() => {
          if (
            details.open &&
            details.getBoundingClientRect().bottom > controls.getBoundingClientRect().bottom
          )
            controls.scrollTop += details.getBoundingClientRect().top - tabs.getBoundingClientRect().bottom;
        });
      });
    });
  }
  crystal.onclick = () => switchTab('crystal');
  switchTab('selection');
  const side = tool('side', '收起功能栏');
  side.className = 'side-switch';
  side.onclick = () => {
    const hidden = document.body.classList.toggle('side-closed');
    tool('side', hidden ? '展开功能栏' : '收起功能栏', false, side);
  };
  find('.viewport').append(side);
  if (innerWidth <= 680) side.click();
}

function prepareDock() {
  const dock = make('div', 'study-dock');
  const grid = find('.bottom-grid');
  grid.before(dock);
  const atoms = find('.atoms-panel'),
    history = find('.record-panel');
  const items = [
    ['原子记录', atoms],
    ['操作历史与检查', history],
  ];
  for (const [title, panel] of items) {
    const button = make('button', null, title);
    button.setAttribute('aria-expanded', 'false');
    panel.hidden = true;
    button.onclick = () => {
      const open = panel.hidden;
      for (const [, other] of items) other.hidden = true;
      for (const other of dock.children) other.setAttribute('aria-expanded', 'false');
      panel.hidden = !open;
      grid.hidden = !open;
      button.setAttribute('aria-expanded', String(open));
    };
    dock.append(button);
  }
  grid.hidden = true;
  dock.append(find('.metrics'));
  const status = $('status');
  dock.before(status);
  const top = find('.top nav');
  top.prepend($('view-label'), $('edit-count'), find('.history-buttons'));
  $('connection').title = '编辑草稿状态';
  find('.stage-heading').hidden = true;
  find('.canvas-toolbar').hidden = true;
  const bottom = find('.viewport-bottom');
  bottom.firstElementChild.textContent = '拖动旋转 · 滚轮缩放 · 点击选取原子';
  $('panel-crystal').querySelector('.tool-group section').append($('render-status'));
  $('panel-display').lastElementChild.querySelector('section').append(find('.legend'));
}

export function setupResearchLayout(send, switchTab) {
  prepareSidebar(switchTab);
  prepareDock();
  const viewport = find('.viewport');
  const tools = make('div', 'floating-tools');
  tools.setAttribute('role', 'toolbar');
  tools.setAttribute('aria-label', '结构视图');
  const rotate = tool('rotate', '旋转', true, $('rotate-view'));
  const pan = tool('pan', '平移', true);
  const measure = tool('measure', '测量', true);
  const smaller = tool('minus', '缩小'),
    larger = tool('plus', '放大');
  const expand = tool('expand', '最大化');
  const measureBox = find('.measure-toolbar');
  const mode = $('measure-mode');
  const colors = make('div', 'element-key');
  tools.append(
    rotate,
    pan,
    measure,
    make('i'),
    smaller,
    larger,
    tool('fit', '归位', false, $('fit')),
    expand,
  );
  viewport.append(tools, measureBox, colors);

  function activeMode(next) {
    for (const [key, button] of Object.entries({ rotate, pan, measure }))
      button.setAttribute('aria-pressed', String(key === next));
    measureBox.hidden = next !== 'measure';
    find('.viewport-bottom').firstElementChild.textContent = {
      pan: '拖动平移 · 滚轮缩放',
      rotate: '拖动旋转 · 滚轮缩放 · 点击选取原子',
      measure: '点击测量 · Esc 退出',
      box: '拖动框选 · Shift 追加选择',
    }[next];
    send('pan', { enabled: next === 'pan' });
  }
  function choose(next) {
    $('box-select').checked = false;
    send('box-mode', { enabled: false });
    mode.value = next === 'measure' ? 'bond' : 'off';
    mode.dispatchEvent(new Event('change'));
    activeMode(next);
  }
  rotate.onclick = () => choose('rotate');
  pan.onclick = () => choose('pan');
  measure.onclick = () => choose(measureBox.hidden ? 'measure' : 'rotate');
  mode.addEventListener('change', () => activeMode(mode.value === 'off' ? 'rotate' : 'measure'));
  $('box-select').addEventListener('change', () => activeMode($('box-select').checked ? 'box' : 'rotate'));
  activeMode('rotate');
  smaller.onclick = () => send('zoom', { increase: false });
  larger.onclick = () => send('zoom', { increase: true });
  expand.onclick = () => {
    const active = document.body.classList.toggle('expanded');
    tool(active ? 'collapse' : 'expand', active ? '退出最大化' : '最大化', false, expand);
    parent.postMessage({ channel: 'surfacekit-editor', type: 'maximize', active }, location.origin);
  };
  function escape() {
    if (find('dialog[open]')) return;
    if (document.body.classList.contains('expanded')) expand.click();
    else choose('rotate');
  }
  window.addEventListener('keydown', (e) => {
    if (e.key === 'Escape') escape();
  });
  window.addEventListener('message', (e) => {
    if (
      e.origin !== location.origin ||
      e.source !== $('viewer').contentWindow ||
      e.data?.channel !== 'atom-editor'
    )
      return;
    if (e.data.type === 'escape') escape();
    if (e.data.type === 'elements') {
      colors.replaceChildren();
      for (const [element, color] of e.data.colors) {
        const item = make('span', null, element);
        const dot = make('i');
        dot.style.backgroundColor = color;
        item.prepend(dot);
        colors.append(item);
      }
    }
  });
}
