import { useEffect, useRef, useState } from 'react';
import { Alert, Spin } from 'antd';
import { ApartmentOutlined, BranchesOutlined, ExperimentOutlined } from '@ant-design/icons';
import { api } from '../api';
import type { Preview } from './StructureStart';
import type { Source } from './Materials';

type Tool = 'input' | 'cut' | 'site';
type Candidate = { digest: string; title: string; distance: number; positions: number[][]; blocked: string };
type Query = { element: string; height: number; minimum: number };
export type Plan = {
  base: string;
  cut?: {
    basis: string;
    hkl: number[];
    layers: number;
    fixed: number;
    repeat: number[];
    vacuum: number;
    termination: number;
  };
  keep?: number;
  site?: Query & { digest: string };
};
export type Geometry = {
  kind: 'bulk' | 'slab' | 'adsorption' | 'cluster' | 'unknown';
  layers?: number;
  gap?: number;
  reason?: string;
};
const initial = {
  h: '1',
  k: '1',
  l: '1',
  a: '2',
  b: '2',
  layers: '3',
  fixed: '1',
  vacuum: '12',
  termination: '1',
  basis: 'conventional',
  element: 'P',
  height: '2',
  minimum: '1.5',
};
const names = {
  bulk: '体相 Bulk',
  slab: '表面 Slab',
  adsorption: '吸附结构',
  cluster: '团簇',
  unknown: '待核对',
};
function numeric(x: string, integer = false) {
  const value = Number(x);
  if (!x.trim() || !Number.isFinite(value) || (integer && !Number.isInteger(value)))
    throw Error('请完整填写数值，晶面指数、层数与扩胞倍数须为整数。');
  return value;
}
export function useDeskSurface(
  base: Preview | undefined,
  endpoint: string,
  clearSelection: () => void,
  showModel: () => void,
  onModel: boolean,
) {
  const [tool, setTool] = useState<Tool>('input');
  const [params, set] = useState(initial);
  const [surface, setSurface] = useState<Preview>();
  const [ads, setAds] = useState<Preview>();
  const [list, show] = useState<Candidate[]>([]);
  const [pending, wait] = useState(false);
  const [error, report] = useState('');
  const serial = useRef(0);
  const kind = base?.geometry?.kind;
  const imported = kind === 'slab';
  const clean = surface || (imported ? base : undefined);
  const result = tool === 'input' ? base : tool === 'cut' ? surface || base : ads || clean;
  const originalLayers = base?.geometry?.layers || 0;
  function resetSites() {
    setAds(undefined);
    show([]);
  }
  useEffect(() => {
    serial.current++;
    wait(false);
    report('');
    setTool('input');
    setSurface(undefined);
    resetSites();
    set({ ...initial, layers: imported ? String(Math.min(3, Math.max(2, originalLayers - 1))) : '3' });
  }, [base]);
  function switchTool(next: Tool) {
    if (pending) return;
    showModel();
    setTool(next);
    report('');
    clearSelection();
    const area = document.querySelector('.desk-home .crystal-form');
    if (area) area.scrollTop = 0;
  }
  function update(key: keyof typeof initial, value: string) {
    set((old) => ({
      ...old,
      [key]: value,
      ...(['h', 'k', 'l', 'basis'].includes(key) ? { termination: '1' } : {}),
    }));
    report('');
    clearSelection();
    resetSites();
    if (tool === 'cut') setSurface(undefined);
  }
  function query(): Query {
    const element = params.element.trim();
    if (!element) throw Error('请填写吸附元素。');
    const height = numeric(params.height),
      minimum = numeric(params.minimum);
    if (height <= 0 || height > 30 || minimum <= 0 || minimum > 10)
      throw Error('高度和间距须大于零，高度最多 30 Å，间距最多 10 Å。');
    return { element, height, minimum };
  }
  async function perform(op: 'cut' | 'search' | 'choose', row?: Candidate) {
    if (pending || !base) return;
    const request = ++serial.current;
    report('');
    wait(true);
    clearSelection();
    try {
      if (op === 'search') {
        if (!clean) return;
        resetSites();
        const data = await api(endpoint, {
          action: 'preview',
          source: clean.source,
          site_query: query(),
          base_digest: clean.structure,
        });
        if (!data.rows) throw Error('请在服务器运行环境中安装或修复新版工作模块。');
        if (request === serial.current) show(data.rows);
        return;
      }
      const plan: Plan = { base: base.structure };
      if (op === 'cut') {
        const layers = numeric(params.layers, true);
        if (imported) {
          if (layers < 2 || layers >= originalLayers || layers > 64)
            throw Error('请保留 2 至 ' + Math.min(64, originalLayers - 1) + ' 层。增层请从体相切割。');
          plan.keep = layers;
        } else {
          const fixed = numeric(params.fixed, true),
            vacuum = numeric(params.vacuum);
          const repeat = [numeric(params.a, true), numeric(params.b, true)];
          if (layers < 2 || layers > 64 || fixed < 0 || fixed >= layers)
            throw Error('总层数为 2 至 64，底部固定层数应小于总层数。');
          if (vacuum < 6 || vacuum > 100 || repeat.some((n) => n < 1 || n > 10))
            throw Error('真空取 6 至 100 Å，面内扩胞倍数取 1 至 10。');
          if (
            numeric(params.termination, true) < 1 ||
            [params.h, params.k, params.l].some((v) => Math.abs(numeric(v, true)) > 12)
          )
            throw Error('终止面编号从 1 开始，晶面指数范围为 −12 至 12。');
          plan.cut = {
            layers,
            fixed,
            vacuum,
            repeat,
            hkl: [params.h, params.k, params.l].map((x) => numeric(x, true)),
            termination: numeric(params.termination, true),
            basis: params.basis,
          };
        }
      } else if (row && clean) {
        Object.assign(plan, clean.source.plan, { site: { ...query(), digest: row.digest } });
      }
      const source: Source = { ...base.source, plan };
      const data = await api(endpoint, { action: 'preview', source });
      if (request !== serial.current) return;
      if (op === 'cut') {
        setSurface({ ...data, source });
        resetSites();
      } else setAds({ ...data, source });
    } catch (e) {
      if (request === serial.current) report(e instanceof Error ? e.message : String(e));
    } finally {
      if (request === serial.current) wait(false);
    }
  }
  const input = (k: keyof typeof initial, label: string, step = '1') => (
    <label>
      {label}
      <input
        aria-label={label}
        type={k === 'element' ? 'text' : 'number'}
        step={step}
        value={params[k]}
        onChange={(e) => update(k, e.target.value)}
      />
    </label>
  );
  const controls = (
    <div className="desk-steps" aria-label="结构建模">
      <button
        aria-pressed={onModel && tool === 'input'}
        disabled={pending}
        onClick={() => switchTool('input')}
      >
        <ApartmentOutlined />
        原始结构
      </button>
      <button
        aria-pressed={onModel && tool === 'cut'}
        disabled={pending || !(kind === 'bulk' || (imported && originalLayers > 2))}
        onClick={() => switchTool('cut')}
      >
        <BranchesOutlined />
        {imported ? '调整层数' : '构建 Slab'}
      </button>
      <button
        aria-pressed={onModel && tool === 'site'}
        disabled={pending || !clean}
        title={clean ? '在当前清洁表面放置原子' : '先构建或导入清洁 Slab'}
        onClick={() => switchTool('site')}
      >
        <ExperimentOutlined />
        吸附位点
      </button>
    </div>
  );
  const status = result?.geometry;
  const summary = status && (
    <span className="surface-kind">
      {names[status.kind]}
      {status.layers ? ' · ' + status.layers + ' 层' : ''}
      {status.gap !== undefined
        ? ' · ' +
          (status.kind === 'adsorption' ? '剩余' : '') +
          '真空 ' +
          Number(status.gap.toFixed(2)) +
          ' Å'
        : ''}
    </span>
  );
  const options = surface?.trace.desk_model?.terms;
  const panel =
    tool === 'input' ? null : (
      <div className="surface-form" inert={pending}>
        {tool === 'cut' ? (
          <>
            <h3>{imported ? '调整 Slab 层数' : '从体相切割表面'}</h3>
            {imported ? (
              <>
                <small>
                  当前按 z 高度识别为 {originalLayers}{' '}
                  层。仅用于清洁表面，从底部移除原子层，保留上表面、剩余约束和真空。增层请从体相重新切割。
                </small>
                {input('layers', '保留上部层数')}
              </>
            ) : (
              <>
                <label>
                  晶面指数基于
                  <select value={params.basis} onChange={(e) => update('basis', e.target.value)}>
                    <option value="conventional">标准惯用晶胞</option>
                    <option value="input">输入晶胞</option>
                  </select>
                </label>
                <div className="surface-grid three">
                  {input('h', 'h')}
                  {input('k', 'k')}
                  {input('l', 'l')}
                </div>
                <div className="surface-grid">
                  {input('layers', '总层数')}
                  {input('fixed', '底部固定层数')}
                  {input('a', 'a 向扩胞')}
                  {input('b', 'b 向扩胞')}
                  {input('vacuum', '真空 (Å)', 'any')}
                  {input('termination', '终止面编号')}
                </div>
                {options && (
                  <small>
                    {options.length} 种终止面 · 当前上表面{' '}
                    {options[Number(params.termination) - 1]?.top_formula}
                  </small>
                )}
              </>
            )}
            <button className="btn primary" onClick={() => void perform('cut')}>
              {imported ? '预览减层结果' : '生成 Slab'}
            </button>
            {surface && (
              <>
                <div className="surface-note">
                  {surface.formula} · {surface.geometry?.layers} 层 · 固定 {surface.fixed} 个原子
                </div>
                <button className="btn crystal-preview" onClick={() => switchTool('site')}>
                  在此表面添加吸附
                </button>
              </>
            )}
          </>
        ) : (
          <>
            <h3>单原子吸附</h3>
            <div className="surface-note">
              {clean?.formula} · {clean?.geometry?.layers} 层基底 · 上表面 +z
            </div>
            <small>请确认输入为清洁表面。候选按几何位置分类，稳定性需另行计算。</small>
            {input('element', '吸附元素')}
            <div className="surface-grid">
              {input('height', '离表面高度 (Å)', 'any')}
              {input('minimum', '最小间距 (Å)', 'any')}
            </div>
            <button className="btn primary" onClick={() => void perform('search')}>
              推荐吸附位点
            </button>
            {list.length > 0 && (
              <>
                <div className="row">
                  <b>候选位点 · {list.length}</b>
                  {ads && (
                    <button
                      className="back-clean"
                      onClick={() => {
                        setAds(undefined);
                        clearSelection();
                        report('');
                      }}
                    >
                      恢复清洁表面
                    </button>
                  )}
                </div>
                <small>{ads ? '切换位点只移动这一个吸附原子。' : '点击模型上的编号或下方位点预览。'}</small>
                <div className="surface-candidates">
                  {list.map((row) => (
                    <button
                      key={row.digest}
                      disabled={!!row.blocked}
                      aria-pressed={ads?.structure === row.digest}
                      onClick={() => void perform('choose', row)}
                    >
                      <strong>{row.title}</strong>
                      <small>
                        {row.blocked ||
                          '最近距离 ' +
                            row.distance.toFixed(3) +
                            ' Å · 面内分数坐标 ' +
                            row.positions[0].map((x) => +x.toFixed(3)).join(', ')}
                      </small>
                    </button>
                  ))}
                </div>
              </>
            )}
          </>
        )}
        {pending && <Spin size="small" />}
        {error && <Alert type="error" message={error} />}
      </div>
    );
  const reason =
    base && !base.geometry
      ? '请在服务器运行环境中安装或修复新版工作模块以启用 Slab 工具。'
      : base?.geometry?.reason;
  return {
    result,
    markers:
      tool === 'site' && !ads && list.length
        ? {
            rows: list,
            height: Number(params.height),
            choose: (i: number) => void perform('choose', list[i]),
          }
        : undefined,
    controls,
    summary,
    panel,
    pending,
    reason,
    reset: () => switchTool('input'),
    ready: tool !== 'cut' || !!surface,
  };
}
