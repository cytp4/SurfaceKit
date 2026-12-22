import { CSSProperties, useEffect, useMemo, useState } from 'react';
import {
  AimOutlined,
  ArrowsAltOutlined,
  BranchesOutlined,
  BuildOutlined,
  CheckCircleOutlined,
  DownOutlined,
  DragOutlined,
  ExperimentOutlined,
  ExportOutlined,
  EyeOutlined,
  FileTextOutlined,
  FullscreenExitOutlined,
  FullscreenOutlined,
  HistoryOutlined,
  LeftOutlined,
  PlusOutlined,
  ReloadOutlined,
  RightOutlined,
  RotateRightOutlined,
  UpOutlined,
  ZoomInOutlined,
  ZoomOutOutlined,
} from '@ant-design/icons';

import Crystal, { geometry, initial, palette, View } from './Crystal';
import { Brand, Download } from './Shared';
import { Draft, groups, materials, Sample, poscar } from './model';

import { ScienceIcon } from './ScienceIcon';
const dockNames = ['原子列表', '结构文件', '计算任务', '操作日志'];
type Panel = 'left' | 'right' | 'bottom';
function defaults(sample: Sample) {
  return {
    view: initial(sample),
    group: sample === 'slab' ? 2 : 1,
    tool: 0,
    left: 222,
    right: 286,
    bottom: 182,
  };
}
function retrieve(key: string, sample: Sample) {
  try {
    const state = JSON.parse(localStorage.getItem(key) || 'null');
    if (
      state &&
      groups[state.group]?.tools[state.tool] &&
      state.view?.repeat?.length === 3 &&
      state.view.repeat.every((v: number) => Number.isInteger(v) && v > 0 && v <= 5)
    )
      return state as ReturnType<typeof defaults>;
  } catch {}
  return defaults(sample);
}
type Props = { sample: Sample; draft?: Draft; items: Draft[]; create: () => void };
export default function Workspace({ sample, draft, items, create }: Props) {
  const material = materials[sample];
  const key = 'surfacekit.preview.view.' + (draft?.id || sample);
  const [state, set] = useState(() => retrieve(key, sample));
  const [saved, save] = useState(true);
  const { group, view } = state,
    category = groups[group],
    tool = category.tools[state.tool];
  const [mode, change] = useState('旋转'),
    [selected, select] = useState<number[]>([]);
  const [history, showTree] = useState(true),
    [dock, open] = useState(-1);
  const [left, showLeft] = useState(innerWidth > 990),
    [right, showRight] = useState(innerWidth > 760),
    [full, max] = useState(false);
  const [log, record] = useState(['打开 ' + material.name]);
  const name = draft?.name || material.name;
  useEffect(() => {
    const compact = matchMedia('(max-width: 990px)'),
      phone = matchMedia('(max-width: 760px)');
    const layout = () => {
      showLeft(!compact.matches);
      showRight(!phone.matches);
    };
    compact.addEventListener('change', layout);
    phone.addEventListener('change', layout);
    return () => {
      compact.removeEventListener('change', layout);
      phone.removeEventListener('change', layout);
    };
  }, []);
  const revealTools = () => {
    showRight(true);
    if (innerWidth <= 760) showLeft(false);
  };
  useEffect(() => {
    document.title = name + ' · SurfaceKit';
  }, [name]);
  useEffect(() => {
    try {
      localStorage.setItem(key, JSON.stringify(state));
      save(true);
    } catch {
      save(false);
    }
  }, [key, state]);
  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      if (
        document.querySelector('dialog[open]') ||
        e.target instanceof HTMLInputElement ||
        e.target instanceof HTMLSelectElement ||
        e.metaKey ||
        e.ctrlKey ||
        e.altKey
      )
        return;
      if (e.key === 'Escape') {
        max(false);
        select([]);
        change('旋转');
      }
      if (e.key === 'f') max((v) => !v);
      if (e.key === '0')
        set((s) => ({ ...s, view: { ...s.view, rotation: initial(sample).rotation, zoom: 1, pan: [0, 0] } }));
    };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [sample]);
  const model = useMemo(() => geometry(sample, view.repeat), [sample, view.repeat.join(',')]);
  const { axes, atoms } = model;

  const counts = Array.from(new Set(material.data.elements)).map((el) => [
    el,
    material.data.elements.filter((e) => e === el).length,
  ]);
  const update = (patch: Partial<View>) => set((s) => ({ ...s, view: { ...s.view, ...patch } }));
  const pick = (n: number) =>
    select((old) => (n < 0 ? [] : mode === '测距' && old.length === 1 ? [old[0], n] : [n]));
  const resize = (panel: Panel) => (e: React.PointerEvent) => {
    const target = e.currentTarget;
    target.setPointerCapture(e.pointerId);
    const initialPos = panel === 'bottom' ? e.clientY : e.clientX;
    const move = (ev: PointerEvent) => {
      const delta =
        ((panel === 'bottom' ? ev.clientY : ev.clientX) - initialPos) * (panel === 'left' ? 1 : -1);
      const [min, limit] =
        panel === 'left' ? [182, 320] : panel === 'right' ? [246, 380] : [105, innerHeight * 0.45];
      set((s) => ({ ...s, [panel]: Math.max(min, Math.min(limit, state[panel] + delta)) }));
    };
    target.addEventListener('pointermove', move as EventListener);
    target.addEventListener(
      'lostpointercapture',
      () => target.removeEventListener('pointermove', move as EventListener),
      { once: true },
    );
  };
  const zoom = (factor: number) => update({ zoom: Math.min(5, Math.max(0.25, view.zoom * factor)) });
  const restore = () => {
    const { rotation, zoom, pan } = initial(sample);
    update({ rotation, zoom, pan });
  };
  const special = ['结构信息', '晶格参数', '表面信息', '元素组成', '显示设置', '超胞显示'].includes(tool);
  const parent = items.find((t) => t.id === draft?.parent);
  const children = items.filter((t) => t.parent === draft?.id && draft);
  return (
    <div
      className={'workspace' + (full ? ' maximized' : '')}
      style={
        {
          '--lw': state.left + 'px',
          '--rw': state.right + 'px',
          '--bh': state.bottom + 'px',
        } as CSSProperties
      }
    >
      <header className="row">
        <Brand />
        <div className="crumb">
          <a href="/">研究项目</a>
          <RightOutlined />
          <b title={name}>{name}</b>
          <span className="badge">{draft ? '本机任务' : '示例'}</span>
        </div>
        <div className="actions">
          <span className="save">
            {saved ? (
              <>
                <CheckCircleOutlined /> 视图已保存
              </>
            ) : (
              '视图未保存'
            )}
          </span>
          <a href="/?classic=08" target="_blank" rel="noopener" className="btn">
            作业管理 <ExportOutlined />
          </a>
          <button className="btn primary" onClick={create}>
            {draft ? <BranchesOutlined /> : <PlusOutlined />}
            {draft ? '新建分支' : '创建任务'}
          </button>
        </div>
      </header>
      <nav>
        {groups.map((g, i) => {
          return (
            <button
              key={g.name}
              className={i === group ? 'active' : ''}
              onClick={() => {
                set({ ...state, group: i, tool: 0 });
                revealTools();
                record((l) => [...l, '切换至 ' + g.name]);
              }}
            >
              <ScienceIcon index={i} />
              {g.name}
            </button>
          );
        })}
      </nav>
      <div className="tools">
        {category.tools.map((t, i) => (
          <button
            key={t}
            className={tool === t ? 'chosen' : ''}
            onClick={() => {
              set({ ...state, tool: i });
              revealTools();
              record((l) => [...l, '查看 ' + t]);
            }}
          >
            {t}
          </button>
        ))}
      </div>
      <main>
        {left && (
          <aside className="left">
            <div className="switch">
              <button className={history ? 'on' : ''} onClick={() => showTree(true)}>
                <HistoryOutlined />
                操作历史
              </button>
              <button className={!history ? 'on' : ''} onClick={() => showTree(false)}>
                <BranchesOutlined />
                分支
              </button>
            </div>
            {history ? (
              <div className="tree">
                <small>当前结构</small>
                <div className="node">
                  <i />
                  载入示例结构<p>{sample === 'cup2' ? 'mp-927 · CuP₂' : 'mp-30 · Cu'}</p>
                </div>
                {sample === 'slab' && (
                  <div className="node">
                    <i />
                    构建 (111) 表面<p>4 × 4 · 4 层 · 未弛豫</p>
                  </div>
                )}
                <div className="node focus">
                  <i />
                  {material.name}
                  <p>示例结构 · {material.data.elements.length} 个原子</p>
                </div>
              </div>
            ) : (
              <div className="tree">
                <small>研究分支</small>
                {parent && (
                  <a href={'/?draft=' + parent.id} target="_blank" rel="noopener">
                    上级 · {parent.name}
                  </a>
                )}
                <div className="focus">{name}</div>
                {children.map((t) => (
                  <a key={t.id} href={'/?draft=' + t.id} target="_blank" rel="noopener">
                    <BranchesOutlined /> {t.name}
                  </a>
                ))}
                <button className="btn" onClick={create}>
                  <PlusOutlined />
                  {draft ? '创建独立分支' : '保存为本机任务'}
                </button>
              </div>
            )}
            <div className="source">
              <small>结构来源</small>
              <p>{material.source}</p>
              <Download sample={sample} />
            </div>
            <div className="handle" onPointerDown={resize('left')} />
          </aside>
        )}
        <section className="viewport">
          <Crystal sample={sample} view={view} mode={mode} update={update} selected={selected} pick={pick} />
          {!full && (
            <>
              <button
                className="edge west"
                title={left ? '收起左栏' : '展开左栏'}
                onClick={() => {
                  showLeft(!left);
                  if (innerWidth <= 760) showRight(false);
                }}
              >
                {left ? <LeftOutlined /> : <RightOutlined />}
              </button>
              <button
                className="edge east"
                title={right ? '收起右栏' : '展开右栏'}
                onClick={() => {
                  showRight(!right);
                  if (innerWidth <= 760) showLeft(false);
                }}
              >
                {right ? <RightOutlined /> : <LeftOutlined />}
              </button>
            </>
          )}
          <div className="floating">
            {['旋转', '平移', '测距'].map((m, i) => (
              <button
                key={m}
                className={mode === m ? 'chosen' : ''}
                onClick={() => {
                  change(m);
                  select([]);
                }}
                title={m}
              >
                {i === 0 ? <RotateRightOutlined /> : i === 1 ? <DragOutlined /> : <ArrowsAltOutlined />}
                <span>{m}</span>
              </button>
            ))}
            <em />
            <button className="icon" title="缩小" onClick={() => zoom(0.85)}>
              <ZoomOutOutlined />
            </button>
            <button className="icon" title="放大" onClick={() => zoom(1.18)}>
              <ZoomInOutlined />
            </button>
            <button className="icon" title="复位视角 (0)" onClick={restore}>
              <AimOutlined />
            </button>
            <button
              className="icon"
              title={full ? '退出最大化 (F)' : '最大化 (F)'}
              onClick={() => max(!full)}
            >
              {full ? <FullscreenExitOutlined /> : <FullscreenOutlined />}
            </button>
          </div>
          <div className="legend">
            {Array.from(new Set(material.data.elements)).map((el) => (
              <span key={el}>
                <i style={{ background: palette[el as keyof typeof palette] }} />
                {el}
              </span>
            ))}
          </div>
          <div className={'hint' + (selected.length ? ' measurement' : '')}>
            {selected.length === 2 ? (
              <b>直线距离 {atoms[selected[0]].p.distanceTo(atoms[selected[1]].p).toFixed(3)} Å</b>
            ) : selected.length === 1 ? (
              '已选 ' +
              atoms[selected[0]].element +
              ' #' +
              (atoms[selected[0]].index + 1) +
              (mode === '测距' ? ' · 请选择第二个原子' : '')
            ) : mode === '测距' ? (
              '依次点选两个原子测量显示位置间距'
            ) : (
              '拖动' + mode + ' · 滚轮缩放 · 点击选取原子'
            )}
          </div>
        </section>
        {right && (
          <aside className="right" key={tool}>
            <div className="handle" onPointerDown={resize('right')} />
            <div className="panel-heading">
              <h2>{tool}</h2>
              <button title="收起参数" className="icon" onClick={() => showRight(false)}>
                <RightOutlined />
              </button>
            </div>
            {!special ? (
              <div className="notice">
                <ExperimentOutlined />
                <h3>{tool}</h3>
                <p>
                  该工具尚未接入新版。可在经典版的「{category.name}
                  」模块中选择服务器项目，当前示例不会自动传入。
                </p>
                <a className="btn" href={'/?classic=' + category.classic} target="_blank" rel="noopener">
                  打开经典版模块 <ExportOutlined />
                </a>
              </div>
            ) : (
              <>
                <div className="facts">
                  <div>
                    化学式<b>{material.formula}</b>
                  </div>
                  <div>
                    元素计数<b>{counts.map((c) => c.join(' × ')).join(' / ')}</b>
                  </div>
                  <div>
                    原子数<b>{material.data.elements.length}</b>
                  </div>
                  <div>
                    结构类型<b>{material.type}</b>
                  </div>
                  {sample === 'slab' && (
                    <>
                      <div>
                        晶面指数<b>(111)</b>
                      </div>
                      <div>
                        原子层数<b>4</b>
                      </div>
                      <div>
                        真空总厚度<b>12.00 Å</b>
                      </div>
                    </>
                  )}
                </div>
                <div className="lattice">
                  <strong>晶胞参数</strong>
                  <div className="values">
                    {axes.map((axis, i) => (
                      <div key={i}>
                        {'abc'[i]} <b>{axis.length().toFixed(3)}</b> Å
                      </div>
                    ))}
                    {axes.map((_, i) => (
                      <div key={i}>
                        {'αβγ'[i]}{' '}
                        <b>{((axes[(i + 1) % 3].angleTo(axes[(i + 2) % 3]) * 180) / Math.PI).toFixed(1)}</b> °
                      </div>
                    ))}
                  </div>
                </div>
              </>
            )}
            <div className="display">
              <div className="row">
                <strong>
                  <EyeOutlined /> 显示设置
                </strong>
                <button
                  className="icon"
                  title="重置显示设置"
                  onClick={() => {
                    update(initial(sample));
                    select([]);
                  }}
                >
                  <ReloadOutlined />
                </button>
              </div>
              <label>
                晶胞边框
                <input type="checkbox" checked={view.cell} onChange={() => update({ cell: !view.cell })} />
              </label>
              <label>
                几何连键
                <input type="checkbox" checked={view.bonds} onChange={() => update({ bonds: !view.bonds })} />
              </label>
              <label>
                原子大小
                <input
                  type="range"
                  min=".45"
                  max="1.35"
                  step=".05"
                  value={view.size}
                  onChange={(e) => update({ size: +e.target.value })}
                />
              </label>
              <div className="row">
                显示周期
                <div className="repeat">
                  {view.repeat.map((n, i) => (
                    <select
                      key={i}
                      aria-label={'abc'[i] + ' 方向显示周期'}
                      value={n}
                      onChange={(e) => {
                        select([]);
                        update({ repeat: view.repeat.map((v, j) => (j === i ? +e.target.value : v)) });
                      }}
                    >
                      {Array.from({ length: sample === 'slab' ? 2 : 4 }, (_, j) => (
                        <option key={j}>{j + 1}</option>
                      ))}
                    </select>
                  ))}
                </div>
              </div>
              <p>显示周期只影响预览，导出保留原始结构。</p>
            </div>
          </aside>
        )}
      </main>
      <div className="status">
        <b>{material.formula}</b>
        <span>{atoms.length} 个显示原子</span>
        <span>{view.repeat.join(' × ')} 周期</span>
        <span>{Math.round(view.zoom * 100)}%</span>
        <small>本机预览 · 不提交计算</small>
      </div>
      <div className="dock">
        {dock >= 0 && <div className="handle" onPointerDown={resize('bottom')} />}
        <div className="dockbar">
          {dockNames.map((n, i) => (
            <button key={n} onClick={() => open(dock === i ? -1 : i)} className={dock === i ? 'active' : ''}>
              {i === 0 ? (
                <BuildOutlined />
              ) : i === 1 ? (
                <FileTextOutlined />
              ) : i === 2 ? (
                <ExperimentOutlined />
              ) : (
                <HistoryOutlined />
              )}
              {n}
            </button>
          ))}
          <button
            className="icon"
            title={dock < 0 ? '展开底栏' : '收起底栏'}
            onClick={() => open(dock < 0 ? 0 : -1)}
          >
            {dock < 0 ? <UpOutlined /> : <DownOutlined />}
          </button>
        </div>
        {dock >= 0 && (
          <div className="dockcontent">
            {dock === 0 ? (
              <table>
                <thead>
                  <tr>
                    {['编号', '元素', 'X (Å)', 'Y (Å)', 'Z (Å)'].map((s) => (
                      <th key={s}>{s}</th>
                    ))}
                  </tr>
                </thead>
                <tbody>
                  {material.data.positions.map((p, i) => (
                    <tr key={i} className={selected.includes(i) ? 'chosen' : ''} onClick={() => pick(i)}>
                      <td>{i + 1}</td>
                      <td>{material.data.elements[i]}</td>
                      {p.map((v, j) => (
                        <td key={j}>{v.toFixed(5)}</td>
                      ))}
                    </tr>
                  ))}
                </tbody>
              </table>
            ) : dock === 1 ? (
              <pre>{poscar(sample)}</pre>
            ) : dock === 2 ? (
              <p>
                本机示例没有计算任务。
                <a href="/?classic=08" target="_blank" rel="noopener">
                  前往经典版查看作业 ↗
                </a>
              </p>
            ) : (
              log.map((v, i) => (
                <p key={i}>
                  {i + 1}. {v}
                </p>
              ))
            )}
          </div>
        )}
      </div>
    </div>
  );
}
