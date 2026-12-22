import { useEffect, useRef, useState } from 'react';
import { Alert, Spin } from 'antd';
import { ApartmentOutlined, DeleteOutlined, PlusOutlined, UploadOutlined } from '@ant-design/icons';
import { api } from '../api';
import MaterialView from './MaterialView';
import type { Source } from './Materials';
import type { Scene } from './SurfaceLab';
import './materials.css';
import './structureStart.css';

const lattices = {
  fcc: '面心立方 FCC',
  bcc: '体心立方 BCC',
  sc: '简单立方 SC',
  hcp: '六方密堆积 HCP',
  diamond: '金刚石型',
  custom: '自定义晶胞与原子',
};
type Reference = { lattice: Exclude<keyof typeof lattices, 'custom'>; a: number; c?: number; ratio?: number };
type Table = { version: string; rows: Record<string, Reference> };
const normalize = (input: string) =>
  input
    .trim()
    .toLowerCase()
    .replace(/^./, (first) => first.toUpperCase());
function referenceFields(element: string, row: Reference) {
  return { element, lattice: row.lattice, a: String(row.a), c: row.c ? String(row.c) : '', reference: true };
}
type Upload = { kind: 'upload'; path: string; data: string };
export type Preview = {
  source: Source;
  structure: string;
  geometry?: import('./DeskSurface').Geometry;
  fixed?: number;
  trace: {
    desk_model?: { substrate?: string; terms?: { top_formula: string }[] };
    label: string;
    entry_name?: string;
    sample?: string;
  };
  digest: string;
  formula: string;
  atoms: number;
  group?: string;
  lattice: number[];
  angles: number[];
  volume: number;
  scene: Scene;
  counts: Record<string, number>;
};
const origin = () => ['', '0', '0', '0'];
const initial = {
  lattice: 'fcc',
  reference: false,
  byLength: false,
  parameters: ['4', '4', '4', '90', '90', '90'],
  element: '',
  a: '',
  c: '',
  vectors: [
    ['4', '0', '0'],
    ['0', '4', '0'],
    ['0', '0', '4'],
  ],
  coordinates: 'direct',
  sites: [origin()],
  file: undefined as File | undefined,
};
function numberOf(x: string) {
  if (!x.trim() || !Number.isFinite(Number(x))) throw Error('请完整填写晶格参数和原子坐标。');
  return Number(x);
}
function crystal(d: typeof initial) {
  const { lattice, coordinates } = d;
  if (lattice === 'custom')
    return {
      lattice,
      coordinates,
      ...(d.byLength
        ? { parameters: d.parameters.map(numberOf) }
        : { vectors: d.vectors.map((row) => row.map(numberOf)) }),
      sites: d.sites.map(([element, ...xyz]) => ({ element, xyz: xyz.map(numberOf) })),
    };
  return {
    lattice,
    element: d.element,
    reference: d.reference,
    a: numberOf(d.a),
    ...(lattice === 'hcp' ? { c: numberOf(d.c) } : {}),
  };
}
function readFile(file?: File) {
  if (!file || !file.size || file.size > 16 * 1024 * 1024)
    throw Error('请选择非空且不超过 16 MiB 的结构文件。');
  return new Promise<Upload>((resolve, reject) => {
    const reader = new FileReader();
    reader.onload = () =>
      resolve({ kind: 'upload', path: file.name, data: String(reader.result).split(',')[1] });
    reader.onerror = () => reject(Error('本机文件读取失败。'));
    reader.readAsDataURL(file);
  });
}
export function useStructureStart(space: string, seed = false, active = true) {
  const [table, setTable] = useState<Table>();
  const [referenceError, unavailable] = useState(false);
  useEffect(() => {
    if (!active) return;
    let live = true;
    api('/studio/lattice-references')
      .then((data: Table) => {
        if (!live) return;
        setTable(data);
        if (seed && serial.current === 0 && data.rows.Ag) {
          const model = { ...initial, ...referenceFields('Ag', data.rows.Ag) };
          setDraft(model);
          void preview(true, model);
        }
      })
      .catch(() => {
        if (live) unavailable(true);
      });
    return () => {
      live = false;
    };
  }, [active]);
  const [draft, setDraft] = useState(initial);
  const [result, show] = useState<Preview>();
  const [error, report] = useState('');
  const [loading, wait] = useState(false);
  const [selected, selectAtom] = useState(-1);
  const pickAtom = (i: number) => selectAtom((old) => (i === old ? -1 : i));
  const serial = useRef(0);
  function reset() {
    selectAtom(-1);
    serial.current++;
    show(undefined);
    report('');
    wait(false);
  }
  function change(patch: Partial<typeof initial>) {
    reset();
    setDraft((old) => {
      const changedMaterial = patch.lattice !== undefined || patch.element !== undefined;
      const clearReference = changedMaterial && old.reference ? { a: '', c: '' } : {};
      return { ...old, ...clearReference, reference: false, ...patch };
    });
  }
  async function preview(build: boolean | Source, model = draft) {
    reset();
    const request = serial.current;
    wait(true);
    try {
      const source: Source =
        typeof build !== 'boolean'
          ? build
          : build
            ? await api('/studio/build-crystal/preview', crystal(model))
            : await readFile(draft.file);
      if (request !== serial.current) return;
      const info = await api('/studio/' + space + '/materials', { action: 'preview', source });
      if (request === serial.current) show({ ...info, source });
    } catch (e) {
      if (request === serial.current) report(e instanceof Error ? e.message : String(e));
    } finally {
      if (request === serial.current) wait(false);
    }
  }
  return {
    adopt: show,
    selected,
    pickAtom,
    draft,
    change,
    result,
    error,
    loading,
    preview,
    reset,
    table,
    referenceError,
  };
}

export function StructureStart({
  state,
  build,
  remote,
  picker,
  studio = false,
  canvas,
  heading,
}: {
  state: ReturnType<typeof useStructureStart>;
  build: boolean;
  remote: boolean;
  picker?: React.ReactNode;
  studio?: boolean;
  canvas?: React.ReactNode;
  heading?: React.ReactNode;
}) {
  const { draft: d, change, result, error, loading, preview } = state;
  const element = normalize(d.element);
  const ref = state.table?.rows[element];
  const matches = ref && ref.lattice === d.lattice;
  const field = (name: string, value: string, set: (x: string) => void, symbol = false) => (
    <input
      aria-label={name}
      type={symbol ? 'text' : 'number'}
      step={symbol ? undefined : 'any'}
      maxLength={symbol ? 3 : undefined}
      placeholder={symbol ? 'Ag' : '0'}
      value={value}
      onChange={(e) => set(e.target.value)}
    />
  );
  function row(which: 'vectors' | 'sites', index: number) {
    const vector = which === 'vectors';
    const title = vector ? 'abc'[index] : '原子 ' + (index + 1);
    return (
      <div className={'crystal-row ' + which} key={index}>
        <span>{vector ? title : index + 1}</span>
        {d[which][index].map((v, j) => (
          <div key={j}>
            {field(
              title + ' ' + (vector ? ['x', 'y', 'z'] : ['元素', 'x', 'y', 'z'])[j],
              v,
              (value) =>
                change({
                  [which]: d[which].map((r, i) => (i === index ? r.map((x, k) => (k === j ? value : x)) : r)),
                }),
              !vector && j === 0,
            )}
          </div>
        ))}
        {!vector && (
          <button
            aria-label={'删除' + title}
            disabled={d.sites.length === 1}
            onClick={() => change({ sites: d.sites.filter((_, i) => i !== index) })}
          >
            <DeleteOutlined />
          </button>
        )}
      </div>
    );
  }
  return (
    <div className="structure-start">
      <div className="crystal-form">
        {heading}
        {picker ||
          (build ? (
            <>
              <label>
                晶体类型
                <select value={d.lattice} onChange={(e) => change({ lattice: e.target.value })}>
                  {Object.entries(lattices).map(([value, label]) => (
                    <option key={value} value={value}>
                      {label}
                    </option>
                  ))}
                </select>
              </label>
              {d.lattice === 'custom' ? (
                <>
                  <label>
                    晶胞输入
                    <select
                      value={d.byLength ? 'parameters' : 'vectors'}
                      onChange={(e) => change({ byLength: e.target.value === 'parameters' })}
                    >
                      <option value="vectors">晶格矢量 · x / y / z（Å）</option>
                      <option value="parameters">边长与夹角 · Å / °</option>
                    </select>
                  </label>
                  {d.byLength ? (
                    <div className="cell-six">
                      {['a', 'b', 'c', 'α', 'β', 'γ'].map((param, i) => (
                        <label key={param}>
                          {param}（{i < 3 ? 'Å' : '°'}）
                          {field('晶胞 ' + param, d.parameters[i], (v) =>
                            change({ parameters: d.parameters.map((old, k) => (i === k ? v : old)) }),
                          )}
                        </label>
                      ))}
                    </div>
                  ) : (
                    <div>{d.vectors.map((_, i) => row('vectors', i))}</div>
                  )}
                  {d.byLength && (
                    <small>沿 x 轴放置 a，b 在 xy 平面内。两种输入方式分别保留，不自动换算。</small>
                  )}
                  <label>
                    原子坐标
                    <select value={d.coordinates} onChange={(e) => change({ coordinates: e.target.value })}>
                      <option value="direct">分数坐标 · Direct</option>
                      <option value="cartesian">笛卡尔坐标 · Å</option>
                    </select>
                  </label>
                  <small>逐个填写晶胞内的原子。切换坐标系会按新单位解释输入值，原点为 (0, 0, 0)。</small>
                  <div className="crystal-row sites">
                    <span>#</span>
                    <span>元素</span>
                    <span>x</span>
                    <span>y</span>
                    <span>z</span>
                  </div>
                  <div className="site-list">{d.sites.map((_, i) => row('sites', i))}</div>
                  <button
                    className="btn"
                    disabled={d.sites.length >= 256}
                    onClick={() => {
                      change({ sites: [...d.sites, origin()] });
                      requestAnimationFrame(() =>
                        document
                          .querySelector<HTMLInputElement>('.site-list .crystal-row:last-child input')
                          ?.focus(),
                      );
                    }}
                  >
                    <PlusOutlined />
                    添加原子
                  </button>
                </>
              ) : (
                <>
                  <label>
                    元素符号{field('元素符号', d.element, (element) => change({ element }), true)}
                  </label>
                  <div className="lattice-fields">
                    <label>晶格常数 a（Å）{field('晶格常数 a', d.a, (a) => change({ a }))}</label>
                    {d.lattice === 'hcp' && (
                      <label>晶格常数 c（Å）{field('晶格常数 c', d.c, (c) => change({ c }))}</label>
                    )}
                  </div>
                  <div className="lattice-ref" aria-live="polite">
                    {ref ? (
                      <>
                        <div className="row">
                          <b>
                            {element} · {lattices[ref.lattice]}
                          </b>
                          <button
                            type="button"
                            disabled={d.reference}
                            onClick={() => change(referenceFields(element, ref))}
                          >
                            {d.reference ? '已采用' : matches ? '采用参考值' : '切换并采用'}
                          </button>
                        </div>
                        <div>
                          a = {ref.a} Å{ref.c && <>　c ≈ {Number(ref.c.toFixed(4))} Å</>}
                        </div>
                        {!matches && <small className="ref-warning">当前晶型与参考晶型不同，未套用。</small>}
                        <small>
                          ASE {state.table?.version} · 建模参考值{ref.ratio ? ' · c/a = ' + ref.ratio : ''}
                          ，未弛豫
                        </small>
                      </>
                    ) : (
                      <small>
                        {state.referenceError
                          ? '参考表暂不可用，可手动输入。'
                          : !element
                            ? '输入元素符号后查看对应晶型的晶格参考值。'
                            : !state.table
                              ? '正在读取参考值…'
                              : '当前晶型库没有 ' + element + ' 的参考值，请手动输入或查材料库。'}
                      </small>
                    )}
                  </div>
                  <small>
                    {d.lattice === 'hcp' ? '生成含 2 个原子的六方晶胞。' : '常规立方晶胞。'}
                    多元素请选自定义晶胞。
                  </small>
                </>
              )}
            </>
          ) : (
            <>
              <label className="crystal-file">
                <UploadOutlined />
                {d.file?.name || '选择本机结构文件'}
                <input
                  type="file"
                  aria-label="选择本机结构文件"
                  onChange={(e) => change({ file: e.target.files?.[0] })}
                />
              </label>
              <small>支持 POSCAR、CONTCAR、.vasp、.cif，最大 16 MiB。保留原文件。</small>
            </>
          ))}
        {!picker && (
          <>
            {remote && <small>点击预览会将结构发送到当前服务器解析。</small>}
            <button className="btn crystal-preview" disabled={loading} onClick={() => preview(build)}>
              预览结构
            </button>
          </>
        )}
        {error && <Alert type="error" message={error} />}
        {studio && result && (
          <div className="desk-data">
            <h3>晶胞属性</h3>
            <dl>
              <dt>空间群</dt>
              <dd>{result.group || '未识别'}</dd>
              <dt>体积</dt>
              <dd>{result.volume.toFixed(3)} Å³</dd>
            </dl>
            <div className="cell-values">
              {[...result.lattice, ...result.angles].map((v, i) => (
                <span key={i}>
                  {['a', 'b', 'c', 'α', 'β', 'γ'][i]}
                  <b>
                    {+v.toFixed(4)} {i < 3 ? 'Å' : '°'}
                  </b>
                </span>
              ))}
            </div>
            {result.source.kind === 'mp' && <small>MP 返回晶胞可能与惯用晶胞不同，此处保留原始晶胞。</small>}
          </div>
        )}
      </div>
      <section className="crystal-scene" aria-live="polite">
        {canvas ??
          (result ? (
            <>
              <MaterialView
                key={result.source.plan?.site ? result.trace.desk_model?.substrate : result.structure}
                scene={result.scene}
                counts={result.counts}
                compact={false}
                studio={studio}
                adsorbed={!!result.source.plan?.site}
                slab={studio && (result.geometry?.kind === 'slab' || result.geometry?.kind === 'adsorption')}
                selected={state.selected}
                onPick={studio ? state.pickAtom : undefined}
              />
              <div className="crystal-caption">
                <b>
                  {result.formula} · {result.atoms} 个原子
                </b>
                {result.group && <span className="crystal-group">空间群 {result.group}</span>}
                {!studio && <div>a / b / c　{result.lattice.map((x) => x.toFixed(3)).join(' / ')} Å</div>}
                {studio && result.source.kind === 'mp' && (
                  <span className="crystal-group">Materials Project · {result.source.mp_id}</span>
                )}
                {result.atoms > 2000 && <small>仅预览前 2000 个原子，创建时保留完整结构。</small>}
              </div>
            </>
          ) : (
            <div className="empty-cell">
              {loading ? <Spin /> : <ApartmentOutlined />}
              <b>{loading ? '正在解析结构…' : '结构预览'}</b>
              <span>
                {picker
                  ? '选择一个结构查看晶胞和原子坐标'
                  : build
                    ? '填写晶胞参数后点击「预览结构」'
                    : '选择文件后点击「预览结构」'}
              </span>
            </div>
          ))}
      </section>
    </div>
  );
}
