import { useEffect, useRef, useState } from 'react';
import { Alert, App, Modal, Spin } from 'antd';
import {
  BarChartOutlined,
  CloudServerOutlined,
  DatabaseOutlined,
  ExportOutlined,
  FolderOpenOutlined,
  GlobalOutlined,
  PlusOutlined,
  ReloadOutlined,
  SearchOutlined,
  StarFilled,
  StarOutlined,
  UploadOutlined,
} from '@ant-design/icons';
import { api } from '../api';
import { sendToDesk } from './deskTransfer';
import { MPKeyEditor } from '../MPParameters';
import type { Server } from '../ServerSettings';
import { Picker, type Space } from './Research';
import type { Scene } from './SurfaceLab';
import { Brand } from './Shared';
import MaterialView from './MaterialView';
import './materials.css';

export type Source = {
  plan?: import('./DeskSurface').Plan;
  kind: 'sample' | 'mp' | 'file' | 'upload' | 'personal' | 'version';
  sample?: string;
  id?: string;
  version?: number;
  mp_id?: string;
  library?: string;
  path?: string;
  data?: string;
};
type Trace = {
  label: string;
  entry_name?: string;
  task?: string;
  version?: number;
  path?: string;
  run?: string;
  sample?: string;
  converted?: boolean;
  mp_id?: string;
  input_digest?: string;
};
type Settings = {
  values: Record<string, number | null>;
  auto: boolean;
  locks: string[];
  thresholds: { encut: number; kpoints: number };
};
type Info = {
  formula: string;
  atoms: number;
  fixed: number;
  group?: string;
  volume: number;
  lattice: number[];
  angles: number[];
  scene: Scene;
  counts: Record<string, number>;
  digest: string;
  structure: string;
  trace: Trace;
  settings: Settings;
  saved?: Settings;
  message?: string;
  suggested?: number;
};
type Entry = {
  id: string;
  name: string;
  favorite: boolean;
  note: string;
  formula: string;
  atoms: number;
  created: number;
  trace: Trace;
};
type Version = { id: string; version: number; title?: string; name: string; formula: string };
export type Catalog = {
  projects: { id: string; name: string; revision: number }[];
  entries: Entry[];
  versions: Version[];
};
type Hit = { id: string; formula: string; atoms: number; hull?: number };
const examples = [
  ['ag_bulk', 'Ag 体相', 'FCC · 4 个原子'],
  ['ag111', 'Ag(111) 清洁表面', '表面 · 64 个原子'],
  ['pag111', 'P / Ag(111) 吸附', '吸附 · 65 个原子'],
  ['p4', 'P₄ 自由团簇', '正四面体 · 4 个原子'],
];
const query = new URLSearchParams(location.search);
const messageOf = (e: unknown) => (e instanceof Error ? e.message : String(e));
const tabs = [
  ['public', '公共材料库', GlobalOutlined],
  ['personal', '个人材料库', StarOutlined],
  ['files', '结构文件', FolderOpenOutlined],
] as const;
type Tab = (typeof tabs)[number][0];
function libraryLink(space: string) {
  return '/?' + new URLSearchParams({ materials: '1', space });
}

export function SearchMP({
  space,
  select,
  source,
  reset,
}: {
  space: string;
  select: (s: Source) => void;
  source?: Source;
  reset?: () => void;
}) {
  const [mode, setMode] = useState('system'),
    [term, setTerm] = useState('Ag-P'),
    [energy, setEnergy] = useState('0.2'),
    [sites, setSites] = useState('200');
  const [hits, setHits] = useState<Hit[]>(),
    [error, fail] = useState(''),
    [busy, load] = useState(false),
    [key, show] = useState(false);
  const mounted = useRef(false);
  useEffect(() => {
    mounted.current = true;
    return () => {
      mounted.current = false;
    };
  }, []);
  const selected = useRef<Source | undefined>(source);
  useEffect(() => {
    selected.current = source;
    return () => {
      selected.current = undefined;
    };
  }, [source]);
  async function search() {
    reset?.();
    load(true);
    fail('');
    setHits(undefined);
    try {
      const data = await api('/studio/' + space + '/materials', {
        action: 'search',
        mode,
        query: term,
        energy: mode === 'id' ? 0.2 : Number(energy),
        sites: mode === 'id' ? 200 : Number(sites),
      });
      setHits(data.results);
      if (
        mounted.current &&
        data.results.length &&
        (reset ? !selected.current || source === selected.current : source === selected.current)
      )
        select({ kind: 'mp', mp_id: data.results[0].id });
    } catch (e) {
      fail(messageOf(e));
    } finally {
      load(false);
    }
  }
  return (
    <>
      <div className="ml-line">
        <b>Materials Project</b>
        <button className="ml-link" onClick={() => show(true)}>
          MP 密钥
        </button>
      </div>
      <small>
        {space === 'offline' ? '通过本机联网，无需连接集群。' : '通过当前服务器联网，沿用项目密钥。'}
      </small>
      <form
        className="ml-query"
        onSubmit={(e) => {
          e.preventDefault();
          if (!busy) void search();
        }}
      >
        <select
          aria-label="检索方式"
          disabled={busy}
          value={mode}
          onChange={(e) => {
            setMode(e.target.value);
            setTerm('');
            setHits(undefined);
            fail('');
          }}
        >
          <option value="system">元素体系</option>
          <option value="formula">化学式</option>
          <option value="id">MP 编号</option>
        </select>
        <input
          aria-label="检索材料"
          required
          maxLength={80}
          disabled={busy}
          value={term}
          onChange={(e) => setTerm(e.target.value)}
          placeholder={mode === 'system' ? 'Ag 或 Ag-P' : mode === 'formula' ? 'Ag3P' : 'mp-…'}
        />
        {mode !== 'id' && (
          <div className="ml-pair">
            <label>
              凸包能上限 (eV/atom)
              <input
                type="number"
                required
                step="any"
                min="0"
                max=".5"
                disabled={busy}
                value={energy}
                onChange={(e) => setEnergy(e.target.value)}
              />
            </label>
            <label>
              原子数上限
              <input
                type="number"
                required
                min="1"
                max="200"
                disabled={busy}
                value={sites}
                onChange={(e) => setSites(e.target.value)}
              />
            </label>
          </div>
        )}
        <button className="btn primary" disabled={busy}>
          {busy ? <Spin size="small" /> : <SearchOutlined />}
          {busy ? '查询中…' : '在线检索'}
        </button>
      </form>
      {error && <Alert type="warning" message={error} />}
      {hits && (
        <>
          <p>{hits.length === 50 ? '仅列出前 50 条，可缩小范围' : hits.length + ' 条检索结果'}</p>
          <div className="ml-list">
            {hits.map((h) => (
              <button
                key={h.id}
                className="ml-item"
                aria-pressed={source?.mp_id === h.id}
                onClick={() => select({ kind: 'mp', mp_id: h.id })}
              >
                <b>
                  {h.formula} · {h.id}
                </b>
                <small>
                  {h.atoms} 个原子 · {h.hull == null ? '凸包能未知' : h.hull.toFixed(4) + ' eV/atom'}
                </small>
              </button>
            ))}
          </div>
        </>
      )}
      <Modal
        open={key}
        title={space === 'offline' ? 'Materials Project 本机工作区密钥' : 'Materials Project 项目密钥'}
        onCancel={() => show(false)}
        footer={null}
        destroyOnHidden
      >
        <p>
          在{' '}
          <a
            style={{ display: 'inline-flex' }}
            href="https://next-gen.materialsproject.org/api"
            target="_blank"
            rel="noopener noreferrer"
          >
            Materials Project <ExportOutlined />
          </a>{' '}
          获取个人 API Key。
        </p>
        {key && <MPKeyEditor projectId={space} />}
      </Modal>
    </>
  );
}

function Properties({ info, space }: { info: Info; space: string }) {
  const { trace, settings, counts } = info;
  const values = Object.entries(settings.values).filter(([k, v]) => v != null || k === 'encut');
  return (
    <div className="ml-info">
      <h3>结构信息</h3>
      <dl>
        {[
          [
            '元素组成',
            Object.entries(counts)
              .map(([el, n]) => el + ' × ' + n)
              .join('　'),
          ],
          ['空间群', info.group || '未识别'],
          ['晶胞体积', info.volume.toFixed(2) + ' Å³'],
          ['含固定自由度', info.fixed + ' 个原子'],
        ].map(([k, v]) => (
          <div key={k}>
            <dt>{k}</dt>
            <dd>{v}</dd>
          </div>
        ))}
      </dl>
      <small>按三维周期晶胞识别，容差 0.01 Å</small>
      <div className="ml-cell">
        {['a', 'b', 'c', 'α', 'β', 'γ'].map((k, i) => (
          <div key={k}>
            <small>{k}</small>
            <b>{i < 3 ? info.lattice[i].toFixed(3) + ' Å' : info.angles[i - 3].toFixed(2) + '°'}</b>
          </div>
        ))}
      </div>
      <h3>任务初始参数</h3>
      <dl>
        {values.map(([k, v]) => (
          <div key={k}>
            <dt>
              {k.toUpperCase()} {settings.locks.includes(k) && '· 锁定'}
            </dt>
            <dd>
              {k === 'encut' && settings.auto && '自动 · '}
              {v ?? '待读取'}
              {v != null && k === 'encut' ? ' eV' : ''}
            </dd>
          </div>
        ))}
      </dl>
      {info.saved?.values.encut != null && info.saved.values.encut !== settings.values.encut && (
        <p>来源 ENCUT 为 {info.saved.values.encut} eV，已按当前赝势重新核对。</p>
      )}
      {info.message && <p>{info.message}</p>}
      <details>
        <summary>收敛标准与来源</summary>
        <p>
          ENCUT {settings.thresholds.encut} · KPOINTS {settings.thresholds.kpoints} meV/atom
        </p>
        <p>{trace.label}</p>
        {trace.task && (
          <a href={'/?space=' + space + '&node=' + trace.task} target="_blank" rel="noopener">
            打开来源任务 <ExportOutlined />
          </a>
        )}
        {trace.path && <code>{trace.path}</code>}
        {trace.run && <code>来源算例 {trace.run}</code>}
        {trace.input_digest && <code>输入 SHA-256 {trace.input_digest}</code>}
        <code>POSCAR SHA-256 {info.structure}</code>
      </details>
    </div>
  );
}

function Library({ space, locked }: { space: string; locked: (b: boolean) => void }) {
  const offline = space === 'offline',
    endpoint = '/studio/' + space + '/materials';
  const deep = query.get('space') === space ? query.get('task') : null;
  const [tab, show] = useState<Tab>(deep ? 'personal' : 'public');
  const [mode, setMode] = useState(deep ? 'version' : 'personal');
  const [source, pick] = useState<Source | undefined>(
    deep
      ? { kind: 'version', id: deep, version: Number(query.get('version')) }
      : { kind: 'sample', sample: 'pag111' },
  );
  const [values, store] = useState<Catalog>({ projects: [], entries: [], versions: [] });
  const [info, display] = useState<Info>(),
    [error, fail] = useState(''),
    [busy, load] = useState(false),
    [revision, refresh] = useState(0),
    [catalogRevision, refreshCatalog] = useState(0);
  const [text, filter] = useState(''),
    [stars, onlyStars] = useState(false),
    [folder, setFolder] = useState('project');
  const [dialog, open] = useState<'create' | 'save'>(),
    [name, rename] = useState(''),
    [note, memo] = useState(''),
    [project, choose] = useState(''),
    [newProject, newName] = useState(''),
    [problem, report] = useState(''),
    [saving, save] = useState(false);
  const [created, link] = useState('');
  const upload = useRef<HTMLInputElement>(null);
  const { message } = App.useApp();
  useEffect(() => {
    let active = true;
    api(endpoint, { action: 'catalog' })
      .then((c) => {
        if (active) store(c);
      })
      .catch((e) => {
        if (active) message.error(messageOf(e));
      });
    return () => {
      active = false;
    };
  }, [endpoint, revision, catalogRevision]);
  useEffect(() => {
    let active = true;
    display(undefined);
    fail('');
    load(!!source);
    if (source)
      api(endpoint, { action: 'preview', source })
        .then((d) => {
          if (active) display(d);
        })
        .catch((e) => {
          if (active) fail(messageOf(e));
        })
        .finally(() => {
          if (active) load(false);
        });
    return () => {
      active = false;
    };
  }, [source, revision, endpoint]);
  function select(src?: Source) {
    pick(src);
    display(undefined);
    fail('');
    link('');
  }
  const matching = (...xs: unknown[]) => xs.join(' ').toLowerCase().includes(text.toLowerCase().trim());
  const entries = values.entries.filter(
    (v) => (!stars || v.favorite) && matching(v.name, v.note, v.formula, v.trace.label),
  );
  const versions = values.versions.filter((v) => matching(v.name, v.title, v.formula));
  function personal(which: string) {
    filter('');
    onlyStars(false);
    setMode(which);
    const v = values.versions[0],
      s = values.entries[0];
    select(
      which === 'version'
        ? v
          ? { kind: 'version', id: v.id, version: v.version }
          : undefined
        : s
          ? { kind: 'personal', id: s.id }
          : undefined,
    );
  }
  function change(t: Tab) {
    if (t === tab) return;
    show(t);
    if (t === 'personal') personal('personal');
    else select(t === 'public' ? { kind: 'sample', sample: 'pag111' } : undefined);
  }
  function start(action: 'save' | 'create') {
    rename((info!.trace.entry_name || info!.trace.label.replace(/^示例 · /, '')).slice(0, 100));
    memo('');
    report('');
    choose(values.projects.find((p) => p.id === query.get('project'))?.id || values.projects[0]?.id || '');
    newName('');
    open(action);
  }
  async function commit() {
    if (!dialog || !info || !source || saving) return;
    const target = values.projects.find((p) => p.id === project);
    const popup = dialog === 'create' ? window.open('about:blank', '_blank') : null;
    if (popup) {
      popup.opener = null;
      popup.document.body.textContent = '正在创建研究任务…';
    }
    save(true);
    locked(true);
    report('');
    try {
      const data = await api(endpoint, {
        action: dialog,
        source,
        digest: info.digest,
        name,
        note,
        ...(dialog === 'create'
          ? target
            ? { target: target.id, expected: target.revision }
            : { project_name: newProject }
          : {}),
      });
      if (dialog === 'create') {
        const url = '/?space=' + space + '&node=' + data.changed;
        link(url);
        if (popup) popup.location.replace(url);
        localStorage.setItem('surfacekit.tree.' + space, crypto.randomUUID());
        refreshCatalog((r) => r + 1);
      } else {
        store((c) => ({ ...c, entries: data.entries }));
        show('personal');
        setMode('personal');
        filter('');
        onlyStars(false);
        select({ kind: 'personal', id: data.changed });
        message.success('已保存结构和来源，已加入收藏。');
      }
      open(undefined);
    } catch (e) {
      popup?.close();
      report(messageOf(e));
    } finally {
      save(false);
      locked(false);
    }
  }
  async function star(v: Entry) {
    try {
      const data = await api(endpoint, {
        action: 'favorite',
        source: { kind: 'personal', id: v.id },
        favorite: !v.favorite,
      });
      store((c) => ({ ...c, entries: data.entries }));
    } catch (e) {
      message.error(messageOf(e));
    }
  }
  function local(file?: File) {
    if (!file) return;
    if (!file.size || file.size > 16 * 1024 * 1024) {
      message.error('请选择非空且不超过 16 MiB 的文件。');
      return;
    }
    const reader = new FileReader();
    const input = upload.current;
    reader.onload = () => {
      if (input && input === upload.current)
        select({ kind: 'upload', path: file.name, data: String(reader.result).split(',')[1] });
    };
    reader.onerror = () => message.error('本机文件读取失败。');
    reader.readAsDataURL(file);
  }
  const current = source?.kind === 'personal' ? values.entries.find((r) => r.id === source.id) : undefined;
  return (
    <>
      <div className="ml-tabs">
        {tabs.map(([k, title, Icon]) => (
          <button key={k} aria-pressed={tab === k} onClick={() => change(k)}>
            <Icon />
            {k === 'files' ? (offline ? '本机文件' : '服务器文件') : title}
          </button>
        ))}
        <button className="ml-link" disabled={busy} onClick={() => refresh((n) => n + 1)}>
          <ReloadOutlined />
          刷新
        </button>
      </div>
      {created && (
        <a className="ml-tip" href={created} target="_blank" rel="noopener">
          已创建独立任务 · 打开任务 <ExportOutlined />
        </a>
      )}
      <div className="ml-grid">
        <aside className="ml-card ml-side">
          {tab === 'public' ? (
            <>
              <SearchMP {...{ space, select, source }} />
              <div className="ml-line">
                <h3>示例结构</h3>
                <small>仅供建模演示</small>
              </div>
              <div className="ml-list">
                {examples.map(([key, label, desc]) => (
                  <button
                    key={key}
                    className="ml-item"
                    aria-pressed={source?.sample === key}
                    onClick={() => select({ kind: 'sample', sample: key })}
                  >
                    <b>{label}</b>
                    <small>{desc}</small>
                  </button>
                ))}
              </div>
            </>
          ) : tab === 'personal' ? (
            <>
              <div className="ml-switch">
                <button aria-pressed={mode === 'personal'} onClick={() => personal('personal')}>
                  已存材料
                </button>
                <button aria-pressed={mode === 'version'} onClick={() => personal('version')}>
                  从研究版本选取
                </button>
              </div>
              <input
                aria-label="筛选材料"
                placeholder="搜索名称、组成或来源"
                value={text}
                onChange={(e) => filter(e.target.value)}
              />
              {mode === 'personal' ? (
                <>
                  <div className="ml-line">
                    <small>{entries.length} 份材料</small>
                    <label>
                      <input type="checkbox" checked={stars} onChange={(e) => onlyStars(e.target.checked)} />{' '}
                      只看收藏
                    </label>
                  </div>
                  <div className="ml-list">
                    {entries.map((r) => (
                      <div key={r.id} className="ml-stored">
                        <button
                          className="ml-item"
                          aria-pressed={source?.id === r.id}
                          onClick={() => select({ kind: 'personal', id: r.id })}
                        >
                          <b>{r.name}</b>
                          <small>
                            {r.formula} · {r.atoms} 个原子
                          </small>
                          <small>{r.trace.label}</small>
                        </button>
                        <button
                          className="ml-star"
                          aria-label={(r.favorite ? '取消收藏 ' : '收藏 ') + r.name}
                          onClick={() => star(r)}
                        >
                          {r.favorite ? <StarFilled /> : <StarOutlined />}
                        </button>
                      </div>
                    ))}
                  </div>
                  {!entries.length && (
                    <p className="ml-tip">
                      {values.entries.length
                        ? '没有匹配的材料。'
                        : '可从研究版本、公共材料库或文件中选取结构，再点「存入个人库」。'}
                    </p>
                  )}
                  <p>个人库按工作目录和系统账号保存。取消收藏会保留副本。</p>
                </>
              ) : (
                <>
                  <div className="ml-list">
                    {versions.map((v) => (
                      <button
                        key={v.id + v.version}
                        className="ml-item"
                        aria-pressed={source?.id === v.id && source.version === v.version}
                        onClick={() => select({ kind: 'version', id: v.id, version: v.version })}
                      >
                        <b>
                          {v.name} · V{v.version}
                        </b>
                        <small>
                          {v.formula}　{v.title}
                        </small>
                      </button>
                    ))}
                  </div>
                  <p>
                    {versions.length
                      ? '选取的是已保存版本。未保存的编辑不会进入材料库。'
                      : '没有匹配的已保存版本。'}
                  </p>
                </>
              )}
            </>
          ) : (
            <>
              <h3>{offline ? '本机导入' : '从本机导入'}</h3>
              <input
                ref={upload}
                type="file"
                hidden
                aria-label="本机结构文件"
                onChange={(e) => {
                  local(e.target.files?.[0]);
                  e.target.value = '';
                }}
              />
              <button className="btn" onClick={() => upload.current?.click()}>
                <UploadOutlined />
                选择本机文件
              </button>
              <p>
                支持 POSCAR、CONTCAR、.vasp 和 .cif，最大 16 MiB。
                {offline ? '文件由本机解析。' : '所选文件将发送到当前服务器进行预览。'}
              </p>
              <h3>{offline ? '草稿目录' : '服务器目录'}</h3>
              {!offline && (
                <select
                  aria-label="文件位置"
                  value={folder}
                  onChange={(e) => {
                    setFolder(e.target.value);
                    select();
                  }}
                >
                  <option value="project">当前工作目录</option>
                  <option value="mp">MP 下载库</option>
                  <option value="inputs">体相输入与优化结果</option>
                  <option value="imported">已导入的 MP 结构</option>
                  <option value="archive">优化体相库</option>
                  <option value="slabs">已生成表面</option>
                </select>
              )}
              <Picker
                key={folder}
                cif
                space={space}
                library={folder}
                path={source?.path || ''}
                onSelect={(path) => select({ kind: 'file', library: folder, path })}
              />
            </>
          )}
        </aside>
        {info && source ? (
          <section className="ml-card ml-main">
            <div className="ml-line ml-top">
              <div>
                <h2>{info.trace.entry_name || info.trace.label.replace(/^示例 · /, '')}</h2>
                <p>
                  {info.formula} · {info.atoms} 个原子 {info.trace.sample && ' · 示例来源'}
                  {info.trace.converted && ' · CIF 转换'}
                </p>
              </div>
              <div className="ml-actions">
                <button
                  className="btn"
                  onClick={() => {
                    if (!sendToDesk(space, { input: { ...info, source } }, query.get('project') || ''))
                      message.error('请允许打开新的结构工作台标签页。');
                  }}
                >
                  在结构工作台打开 <ExportOutlined />
                </button>
                {source.kind !== 'personal' && (
                  <button className="btn" onClick={() => start('save')}>
                    <StarOutlined />
                    存入个人库
                  </button>
                )}
                <button className="btn primary" onClick={() => start('create')}>
                  <PlusOutlined />
                  新建研究任务
                </button>
              </div>
            </div>
            <div className="ml-detail">
              <MaterialView scene={info.scene} counts={info.counts} compact={info.trace.sample === 'p4'} />
              <Properties info={info} space={space} />
            </div>
            <div className="ml-footer">
              {info.atoms > info.scene.sites.length && <p>预览仅显示前 2000 个原子，保存时使用完整结构。</p>}
              {info.trace.converted && (
                <p>CIF 按文件中的晶胞展开，按元素分组后生成 POSCAR。请核对占位和原子数。</p>
              )}
              {current?.note && <p>{current.note}</p>}
              <p>
                {info.trace.sample ? '此结构源自示例，未提供真实计算结论。' : info.trace.label}
                　新任务会复制结构及适用参数，保留原始记录。
              </p>
            </div>
          </section>
        ) : (
          <div className="ml-card ml-empty">
            {busy ? (
              <>
                <Spin />
                正在解析晶胞和原子坐标…
              </>
            ) : error ? (
              <Alert type="error" message={error} />
            ) : (
              <>
                <DatabaseOutlined />
                选择一份结构，查看晶胞与初始参数。
              </>
            )}
          </div>
        )}
      </div>
      <Modal
        open={!!dialog}
        title={dialog === 'save' ? '存入个人材料库' : '从材料新建研究任务'}
        onCancel={() => !saving && open(undefined)}
        onOk={commit}
        confirmLoading={saving}
        okText={dialog === 'save' ? '保存并收藏' : '创建并打开'}
        cancelText="取消"
        okButtonProps={{
          disabled: !name.trim() || (dialog === 'create' && !project && !newProject.trim()),
        }}
      >
        <div className="ml-form">
          <p>
            {info?.trace.label} · {info?.formula}
          </p>
          {dialog === 'create' && (
            <>
              <label>
                所属课题
                <select value={project} onChange={(e) => choose(e.target.value)}>
                  {values.projects.map((p) => (
                    <option key={p.id} value={p.id}>
                      {p.name}
                    </option>
                  ))}
                  <option value="">新建课题</option>
                </select>
              </label>
              {!project && (
                <label>
                  新课题名称
                  <input value={newProject} maxLength={100} onChange={(e) => newName(e.target.value)} />
                </label>
              )}
            </>
          )}
          <label>
            {dialog === 'save' ? '材料名称' : '任务名称'}
            <input value={name} maxLength={100} onChange={(e) => rename(e.target.value)} />
          </label>
          <label>
            备注
            <textarea value={note} rows={2} maxLength={1000} onChange={(e) => memo(e.target.value)} />
          </label>
          <small>
            {offline ? '保存到本机离线工作区。' : '保存到当前服务器工作目录。'}{' '}
            {dialog === 'create' ? '新任务从 V1 开始，不提交计算。' : '材料独立存放，保留结构、参数和来源。'}
          </small>
          {problem && <Alert type="error" message={problem} />}
        </div>
      </Modal>
    </>
  );
}

export default function Materials() {
  const [space, pick] = useState(query.get('space') || 'offline'),
    [dirs, store] = useState<{ id: string; label: string }[]>([]);
  const [error, fail] = useState(''),
    [ready, init] = useState(false),
    [busy, lock] = useState(false);
  useEffect(() => {
    document.title = '材料库与结构输入 · SurfaceKit';
    Promise.all([api('/projects'), api('/servers'), api('/health')])
      .then(([projects, servers, h]: [Space[], Server[], { studio_version: string }]) => {
        if (h.studio_version !== '0.2.21') throw Error('请用启动脚本打开新版工作台。');
        store(
          projects.flatMap((p) => {
            const s = servers.find((s) => s.id === p.server_id);
            return s ? [{ id: p.id, label: s.name + ' · ' + p.root }] : [];
          }),
        );
        init(true);
      })
      .catch((e) => fail(messageOf(e)));
  }, []);
  return (
    <div className="ml">
      <header>
        <div className="ml-shell">
          <Brand />
          <nav>
            <a href={'/?space=' + space}>
              <FolderOpenOutlined />
              研究项目
            </a>
            <a className="current" href={libraryLink(space)}>
              <DatabaseOutlined />
              材料库
            </a>
            <a href={'/?analysis=1&space=' + space} target="_blank" rel="noopener">
              <BarChartOutlined />
              数据分析
            </a>
            <a href={'/?jobs=1&space=' + space} target="_blank" rel="noopener">
              <CloudServerOutlined />
              作业管理
            </a>
          </nav>
          <a className="btn" target="_blank" rel="noopener" href={'/?classic=02&space=' + space}>
            经典版材料库 <ExportOutlined />
          </a>
        </div>
      </header>
      <main className="ml-shell">
        <div className="ml-line ml-title">
          <div>
            <h1>材料库与结构输入</h1>
            <p>查找材料，预览结构，创建独立的研究任务。</p>
          </div>
          <select
            aria-label="工作目录"
            disabled={busy}
            value={space}
            onChange={(e) => {
              const id = e.target.value;
              pick(id);
              history.replaceState(null, '', libraryLink(id));
            }}
          >
            <option value="offline">离线 · 本机工作区</option>
            {dirs.map((d) => (
              <option key={d.id} value={d.id}>
                {d.label}
              </option>
            ))}
          </select>
        </div>
        {error ? (
          <Alert type="error" message={error} />
        ) : !ready ? (
          <Spin />
        ) : space === 'offline' || dirs.some((d) => d.id === space) ? (
          <Library key={space} space={space} locked={lock} />
        ) : (
          <Alert type="warning" message="未登记该目录，请重新选择。" />
        )}
      </main>
    </div>
  );
}
