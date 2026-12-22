import { useEffect, useRef, useState } from 'react';
import { Alert, App, Modal, Spin } from 'antd';
import {
  CloudServerOutlined,
  UploadOutlined,
  GlobalOutlined,
  HistoryOutlined,
  ExperimentOutlined,
  BuildOutlined,
  DatabaseOutlined,
  EditOutlined,
  ExportOutlined,
  FolderOpenOutlined,
  LaptopOutlined,
  LeftOutlined,
  RightOutlined,
  AimOutlined,
  EyeOutlined,
  StarOutlined,
} from '@ant-design/icons';
import { api } from '../api';
import { receiveInDesk, type Transfer } from './deskTransfer';
import { Brand } from './Shared';
import { Picker } from './Research';
import { StructureStart, useStructureStart, type Preview } from './StructureStart';
import { SearchMP, type Catalog, type Source } from './Materials';
import { useDeskSurface } from './DeskSurface';
import './structureDesk.css';

const query = new URLSearchParams(location.search);
const space = query.get('space') || 'offline';
const offline = space === 'offline';
const endpoint = '/studio/' + encodeURIComponent(space) + '/materials';
const editor = '/projects/' + encodeURIComponent(space) + '/structure-editor/';
const messageOf = (e: unknown) => (e instanceof Error ? e.message : String(e));
const modes = {
  build: '从零建结构',
  upload: '导入结构',
  mp: 'Materials Project',
  personal: '个人材料库',
  version: '研究版本',
  file: offline ? '草稿目录' : '服务器文件',
  sample: '示例结构',
};
type Mode = keyof typeof modes;
const icons = {
  build: BuildOutlined,
  upload: UploadOutlined,
  mp: GlobalOutlined,
  personal: StarOutlined,
  version: HistoryOutlined,
  file: FolderOpenOutlined,
  sample: ExperimentOutlined,
};
const headings = {
  build: '晶体构建',
  upload: '本机文件',
  mp: '',
  personal: '已保存的结构',
  version: '从历史版本打开',
  file: '浏览工作目录',
  sample: '选择示例',
};
const samples = [
  ['ag_bulk', 'Ag 体相 · FCC'],
  ['ag111', 'Ag(111) 清洁表面'],
  ['pag111', 'P / Ag(111)'],
  ['p4', 'P₄ 团簇'],
];
const tools = [
  ['selection', '选择', AimOutlined],
  ['edit', '编辑', EditOutlined],
  ['passivation', '钝化', ExperimentOutlined],
  ['crystal', '晶胞', BuildOutlined],
  ['display', '显示', EyeOutlined],
] as const;
type Panel = 'model' | (typeof tools)[number][0];
type Draft = {
  keepCamera: boolean;
  defaults?: Transfer;
  session: string;
  initial: number;
  input: Preview;
  label: string;
};
type Status = { revision: number; atoms: number; changed: boolean; busy: boolean; derived: boolean };
type SaveSpec = {
  action: 'save' | 'create';
  source: Source;
  edited?: string;
  base_digest?: string;
  info: Preview;
  revision: number;
};
const initialKind = query.get('kind');
const linked: Source | undefined =
  initialKind === 'version'
    ? { kind: 'version', id: query.get('id') || '', version: Number(query.get('version')) }
    : initialKind === 'personal'
      ? { kind: 'personal', id: query.get('id') || '' }
      : initialKind === 'sample'
        ? { kind: 'sample', sample: query.get('id') || '' }
        : undefined;

function Commit({
  defaults,
  spec,
  catalog,
  done,
  close,
}: {
  defaults?: Transfer;
  spec: SaveSpec;
  catalog: Catalog;
  done: (id: string) => void;
  close: () => void;
}) {
  const create = spec.action === 'create';
  const [project, choose] = useState(
    catalog.projects.find((p) => p.id === query.get('project'))?.id || catalog.projects[0]?.id || '',
  );
  const [newName, setNew] = useState(defaults?.projectName || ''),
    [name, rename] = useState(defaults?.name || spec.info.formula.slice(0, 100)),
    [note, memo] = useState(defaults?.note || '');
  const [busy, wait] = useState(false),
    [error, fail] = useState('');
  const { modal } = App.useApp();
  async function submit() {
    if (busy) return;
    const target = catalog.projects.find((p) => p.id === project);
    const popup = create ? window.open('about:blank', '_blank') : null;
    if (popup) {
      popup.opener = null;
      popup.document.body.textContent = '正在创建研究任务…';
    }
    wait(true);
    fail('');
    try {
      const { source, action, edited, base_digest, info } = spec;
      const result = await api(endpoint, {
        source,
        action,
        edited,
        base_digest,
        digest: info.digest,
        name,
        note,
        ...(create
          ? target
            ? { target: target.id, expected: target.revision }
            : { project_name: newName }
          : {}),
      });
      if (create) {
        const url = '/?' + new URLSearchParams({ space, node: result.changed });
        if (popup && !popup.closed) popup.location.replace(url);
        else
          modal.info({
            title: '任务已创建',
            content: (
              <a href={url} target="_blank" rel="noopener">
                打开新任务 <ExportOutlined />
              </a>
            ),
          });
        localStorage.setItem('surfacekit.tree.' + space, crypto.randomUUID());
      }
      done(result.changed);
    } catch (e) {
      popup?.close();
      fail(messageOf(e));
      wait(false);
    }
  }
  return (
    <Modal
      open
      title={create ? '用当前结构新建任务' : '存入个人材料库'}
      okText={create ? '创建并打开' : '保存副本'}
      cancelText="取消"
      onCancel={() => !busy && close()}
      onOk={submit}
      confirmLoading={busy}
      okButtonProps={{ disabled: !name.trim() || (create && !project && !newName.trim()) }}
    >
      <div className="edit-study">
        <div className="r-hint">
          {spec.info.formula} · {spec.info.atoms} 个原子 · {offline ? '本机离线草稿' : '当前服务器目录'}
          {create ? ' · 新任务从 V1 开始' : ''}
        </div>
        {create && (
          <>
            <label>
              所属课题
              <select value={project} onChange={(e) => choose(e.target.value)}>
                {catalog.projects.map((p) => (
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
                <input value={newName} onChange={(e) => setNew(e.target.value)} maxLength={100} />
              </label>
            )}
          </>
        )}
        <label>
          {create ? '任务名称' : '材料名称'}
          <input value={name} onChange={(e) => rename(e.target.value)} maxLength={100} />
        </label>
        <label>
          备注
          <textarea rows={2} maxLength={1000} value={note} onChange={(e) => memo(e.target.value)} />
        </label>
        <small>保存当前晶胞，忽略仅用于显示的周期镜像。原始结构与历史版本保留。</small>
        {error && <Alert type="error" message={error} />}
      </div>
    </Modal>
  );
}
export default function StructureDesk() {
  const { message, modal } = App.useApp();
  const [catalog, store] = useState<Catalog>({ projects: [], entries: [], versions: [] });
  const [locationName, setLocation] = useState(offline ? '本机 · 离线草稿' : '服务器工作目录');
  const [mode, setMode] = useState<Mode>(linked ? (initialKind as Mode) : 'build');
  const start = useStructureStart(space, offline && !linked && !query.has('handoff'));
  const [panel, setPanel] = useState<Panel>('model');
  const [collapsed, fold] = useState(false);
  const [leftHidden, hideLeft] = useState(false);
  function displayPanel(name: Panel) {
    setPanel(name);
    fold(false);
  }
  const model = useDeskSurface(
    start.result,
    endpoint,
    () => start.pickAtom(-1),
    () => displayPanel('model'),
    panel === 'model' && !collapsed,
  );
  const [selected, select] = useState<number[]>([]);
  const [live, updateAtoms] = useState<Pick<Preview, 'counts' | 'scene'>>();
  const [savedEntry, remember] = useState('');
  const handoffData = useRef<Transfer | undefined>(undefined);
  const attempted = useRef<Preview | undefined>(undefined);
  const camera = useRef<unknown>(null);
  const [images, setImages] = useState(0);
  const [connected, connect] = useState('');
  const [failed, connectionFailed] = useState(false);
  const [desk, open] = useState<Draft>(),
    [status, setStatus] = useState<Status>(),
    [saved, mark] = useState<number>();
  const [busy, wait] = useState(false),
    [full, maximize] = useState(false);
  const [error, fail] = useState(''),
    [spec, dialog] = useState<SaveSpec>();
  const frame = useRef<HTMLIFrameElement>(null);
  const unsaved = !!status && (saved === undefined ? status.changed : status.revision !== saved);
  const frozen = !status || status.busy || status.derived || busy || model.pending || start.loading || !!spec;
  const loadCatalog = async () => {
    const c = await api(endpoint, { action: 'catalog' });
    store(c);
    return c as Catalog;
  };
  useEffect(() => {
    document.title = '结构工作台 · SurfaceKit';
    void loadCatalog().catch((e) => fail(messageOf(e)));
    if (!offline)
      api('/projects')
        .then((rows) => {
          const row = rows.find((r: { id: string }) => r.id === space);
          if (row) setLocation(row.name + ' · ' + row.root);
        })
        .catch((e) => fail(messageOf(e)));
    const handoff = query.get('handoff');
    if (handoff) {
      const url = new URL(location.href);
      url.searchParams.delete('handoff');
      history.replaceState(null, '', url);
      return receiveInDesk(
        handoff,
        (data) => {
          handoffData.current = data;
          const source = data.input.source;
          setMode(source.kind === 'upload' ? 'upload' : source.kind);
          start.adopt(data.input);
          displayPanel('edit');
        },
        () => fail('未收到预览结构，请从原页面重新打开。'),
      );
    }
    if (linked) void start.preview(linked);
  }, []);
  useEffect(() => {
    if (!desk) return;
    const receive = (event: MessageEvent) => {
      const d = event.data;
      if (
        event.origin !== location.origin ||
        event.source !== frame.current?.contentWindow ||
        d?.channel !== 'surfacekit-editor'
      )
        return;
      if (d.type === 'maximize') maximize(d.active === true);
      if (d.session !== desk.session) return;
      if (d.type === 'desk-ready') {
        if (desk.keepCamera && camera.current) control('camera', { camera: camera.current });
        connect(d.session);
      }
      if (d.type === 'image-count') setImages(d.count);
      if (d.type === 'tab' && d.name === 'edit') displayPanel('edit');
      if (d.type === 'camera') camera.current = d.camera;
      if (d.type === 'desk-error') {
        connectionFailed(true);
        fail(d.message);
      }
      if (d.type === 'desk-atoms')
        updateAtoms({ counts: d.counts, scene: { sites: d.sites, cell: desk.input.scene.cell } });
      if (d.type === 'desk-selection') select(d.indices);
      if (d.type === 'site' && d.key === markerKey.current) markerAction.current?.(d.index);
      if (d.type === 'desk') setStatus(d);
      if (d.type === 'downloaded') message.success('已发起下载，请在浏览器中确认文件已保存。');
    };
    window.addEventListener('message', receive);
    return () => window.removeEventListener('message', receive);
  }, [desk]);
  useEffect(() => {
    if (!unsaved) return;
    const warn = (e: BeforeUnloadEvent) => {
      e.preventDefault();
      e.returnValue = '';
    };
    window.addEventListener('beforeunload', warn);
    return () => window.removeEventListener('beforeunload', warn);
  }, [unsaved]);
  useEffect(() => {
    if (!desk) return;
    const release = () => {
      void fetch('/api' + editor + 'close', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ session: desk.session, revision: status?.revision ?? desk.initial }),
        keepalive: true,
      }).catch(() => {});
    };
    const hide = (e: PageTransitionEvent) => {
      if (!e.persisted) release();
    };
    window.addEventListener('pagehide', hide);
    return () => window.removeEventListener('pagehide', hide);
  }, [desk, status?.revision]);
  function change(next: Mode) {
    if (model.pending) return;
    displayPanel('model');
    if (next === mode) {
      model.reset();
      return;
    }
    start.reset();
    setMode(next);
    fail('');
  }
  function pick(source: Source) {
    fail('');
    void start.preview(source);
  }
  async function loadModel(input: Preview) {
    if (busy) return;
    const defaults = handoffData.current?.input === input ? handoffData.current : undefined;
    if (
      unsaved &&
      !(await modal.confirm({
        title: '替换当前编辑中的结构？',
        content: '未保存的修改会丢失。可以先取消，存入材料库后再打开。',
        okText: '放弃修改并打开',
        cancelText: '取消',
      }))
    )
      return;
    wait(true);
    fail('');
    try {
      const { state } = await api(endpoint, {
        action: 'editor_copy',
        source: input.source,
        base_digest: input.structure,
      });
      if (desk)
        void api(editor + 'close', {
          session: desk.session,
          revision: status?.revision ?? desk.initial,
        }).catch(() => {});
      const substrate = (p: Preview) => (p.source.plan?.site ? p.trace.desk_model?.substrate : p.structure);
      const keepCamera = !!desk && !!substrate(input) && substrate(input) === substrate(desk.input);
      if (!keepCamera) camera.current = null;
      setImages(0);
      open({
        keepCamera,
        session: state.session,
        initial: state.revision,
        input,
        defaults,
        label:
          (input.source.plan ? undefined : input.trace.entry_name) ||
          input.trace.label.replace(/^本机文件 · 从零建结构 · (.*)\.vasp$/, '$1'),
      });
      setStatus(undefined);
      mark(undefined);
      updateAtoms(undefined);
      select([]);
      remember('');
      connectionFailed(false);
      maximize(false);
    } catch (e) {
      fail(messageOf(e));
    } finally {
      wait(false);
    }
  }
  async function prepare(action: 'save' | 'create') {
    if (!desk || frozen || !status) return;
    wait(true);
    fail('');
    try {
      const { revision, changed } = status;
      const { input } = desk;
      let source = input.source;
      let edits: { edited?: string; base_digest?: string } = {};
      if (changed) {
        const { base64 } = await api(editor + 'export', { session: desk.session, revision });
        if (source.kind === 'upload' && !source.plan) {
          source = {
            kind: 'upload',
            path: '独立编辑 · ' + (source.path || 'POSCAR').replace(/\.(cif|vasp)$/i, '') + '.vasp',
            data: base64,
          };
        } else edits = { edited: base64, base_digest: input.structure };
      }
      const [info] = await Promise.all([
        api(endpoint, { action: 'preview', source, ...edits }),
        loadCatalog(),
      ]);
      if (!changed && info.structure !== input.structure)
        throw Error('来源文件已变化，请导出当前 POSCAR 后重新打开。');
      dialog({ action, source, ...edits, info, revision });
    } catch (e) {
      fail(messageOf(e));
    } finally {
      wait(false);
    }
  }
  const url = desk
    ? '/structure-editor/editor.html?' +
      new URLSearchParams({
        project: space,
        workflow: '02',
        desk: '1',
        inline: '1',
        bulk: desk.input.geometry?.kind === 'bulk' ? '1' : '0',
        path: 'POSCAR',
        session: desk.session,
        revision: String(desk.initial),
      })
    : '';
  // Model parameters may be incomplete while typing. Keep the last usable document mounted.
  const target = model.ready ? model.result : undefined;
  const pending = target && target !== desk?.input ? target : undefined;
  // Also protect redo history after undoing back to the original bytes.
  const replacing = !!pending && !!status && (status.changed || status.revision !== desk?.initial);
  useEffect(() => {
    if (
      !pending ||
      busy ||
      model.pending ||
      spec ||
      replacing ||
      status?.busy ||
      status?.derived ||
      (desk && !status && !failed) ||
      attempted.current === pending
    )
      return;
    attempted.current = pending;
    void loadModel(pending);
  }, [pending, busy, model.pending, spec, replacing, status, desk, failed]);
  function control(type: string, data: object = {}) {
    if (desk)
      frame.current?.contentWindow?.postMessage(
        { channel: 'desk-control', type, session: desk.session, ...data },
        location.origin,
      );
  }
  const markers = model.markers;
  const markerKey = useRef('');
  const markerAction = useRef(markers?.choose);
  markerAction.current = markers?.choose;
  const showSites =
    !!markers && target === desk?.input && !status?.changed && !status?.derived && panel === 'model';
  const markerData = showSites ? JSON.stringify({ height: markers.height, rows: markers.rows }) : '';
  useEffect(() => {
    if (!desk || connected !== desk.session) return;
    control('panel', { name: collapsed ? 'hidden' : panel });
  }, [desk, connected, collapsed, panel]);
  useEffect(() => {
    if (!desk || connected !== desk.session) return;
    const key = crypto.randomUUID();
    markerKey.current = key;
    control('sites', {
      items: showSites
        ? markers.rows.map((row) => ({
            xy: row.positions[0],
            title: row.title,
            blocked: row.blocked,
            height: markers.height,
            key,
          }))
        : [],
    });
  }, [desk, connected, markerData]);
  const current = desk?.input;
  const formula = live
    ? Object.entries(live.counts)
        .map(([el, n]) => el + (n > 1 ? n : ''))
        .join('')
    : current?.formula;
  const result =
    current && live
      ? { ...current, ...live, atoms: status?.atoms ?? current.atoms, formula: formula! }
      : current;
  const canvas =
    desk && result ? (
      <div className="desk-viewer">
        <iframe
          key={desk.session}
          ref={frame}
          src={url}
          className={full ? 'canvas-expanded' : ''}
          title="三维结构编辑器"
        />
        <div className="crystal-caption">
          <b>
            {result.formula} · {result.atoms} 个原子
          </b>
          {status?.derived ? (
            <span>晶胞预览，切回输入晶胞可保存</span>
          ) : status?.changed ? (
            <span>{unsaved ? '有未保存修改' : '已保存副本'}</span>
          ) : (
            <>
              {result.group && <span>空间群 {result.group}</span>}
              {result.source.mp_id && <span>Materials Project · {result.source.mp_id}</span>}
            </>
          )}
          {images > 0 && <span title="周期像仅用于显示，不写入 POSCAR">另显 {images} 个周期像</span>}
          <span className="desk-label" title={desk.label}>
            {desk.label}
          </span>
        </div>
        {busy && (
          <div className="desk-wait">
            <Spin />
          </div>
        )}
      </div>
    ) : (
      <div className="empty-cell">{busy || start.loading ? <Spin /> : '选择或构建结构后即可直接编辑'}</div>
    );
  const tree = useRef<HTMLDivElement>(null);
  useEffect(() => {
    const active = tree.current?.querySelector('button[aria-pressed=true]');
    const group = active?.closest('details');
    if (group && active) {
      group.open = true;
      active.scrollIntoView({ block: 'nearest' });
    }
  }, [selected]);
  const picker =
    mode === 'build' || mode === 'upload' ? undefined : mode === 'mp' ? (
      <SearchMP space={space} select={pick} source={start.result?.source} reset={start.reset} />
    ) : (
      <>
        {mode === 'file' ? (
          <Picker
            library="project"
            space={space}
            path={start.result?.source.path || ''}
            cif
            onSelect={(path) => pick({ kind: 'file', path })}
          />
        ) : (
          <div className="desk-list">
            {mode === 'personal' &&
              catalog.entries.map((x) => (
                <button key={x.id} onClick={() => pick({ kind: 'personal', id: x.id })}>
                  <b>{x.name}</b>
                  <small>
                    {x.formula} · {x.atoms} 个原子
                  </small>
                </button>
              ))}
            {mode === 'version' &&
              catalog.versions.map((x) => (
                <button
                  key={x.id + x.version}
                  onClick={() => pick({ kind: 'version', id: x.id, version: x.version })}
                >
                  <b>
                    {x.name} · V{x.version}
                  </b>
                  <small>
                    {x.formula} {x.title}
                  </small>
                </button>
              ))}
            {mode === 'sample' &&
              samples.map(([sample, label]) => (
                <button key={sample} onClick={() => pick({ kind: 'sample', sample })}>
                  <b>{label}</b>
                  <small>示例 · 未经弛豫</small>
                </button>
              ))}
            {((mode === 'personal' && !catalog.entries.length) ||
              (mode === 'version' && !catalog.versions.length)) && (
              <p>这里还没有结构。可先从零建模或导入本机文件。</p>
            )}
          </div>
        )}
        {start.result && <small>已选择 {start.result.trace.entry_name || start.result.trace.label}</small>}
      </>
    );
  return (
    <div className="structure-desk">
      <header>
        <Brand />
        <h2>结构工作台</h2>
        <span className="desk-location" title={locationName}>
          {offline ? <LaptopOutlined /> : <CloudServerOutlined />} {locationName}
        </span>
        <div className="actions">
          <a className="btn" target="_blank" rel="noopener" href={'/?space=' + space}>
            <FolderOpenOutlined />
            研究项目
          </a>
          <a className="btn" target="_blank" rel="noopener" href={'/?materials=1&space=' + space}>
            <DatabaseOutlined />
            材料库
          </a>
          <button
            className="btn"
            disabled={
              frozen ||
              (desk?.input.source.kind === 'personal' && !desk.input.source.plan && !status?.changed)
            }
            onClick={() => prepare('save')}
          >
            <StarOutlined />
            存入个人材料库
          </button>
          <button className="btn primary" disabled={frozen} onClick={() => prepare('create')}>
            新建研究任务
            <ExportOutlined />
          </button>
        </div>
      </header>
      {error && <Alert type="error" closable onClose={() => fail('')} message={error} />}
      <main
        className={
          'desk-home edit-study' +
          (leftHidden ? ' no-tree' : '') +
          (panel !== 'model' || collapsed ? ' no-form' : '') +
          (panel !== 'model' && !collapsed ? ' with-tools' : '')
        }
        inert={busy || !!spec}
      >
        <div className="desk-command">
          <button
            className="desk-fold left-fold"
            aria-label={leftHidden ? '展开结构来源' : '收起结构来源'}
            onClick={() => hideLeft(!leftHidden)}
          >
            {leftHidden ? <RightOutlined /> : <LeftOutlined />}
          </button>
          {model.controls}
          <div className="desk-steps editor-steps" aria-label="三维工具">
            {tools.map(([key, name, Icon]) => (
              <button
                key={key}
                disabled={!desk || failed || model.pending}
                aria-pressed={!collapsed && panel === key}
                onClick={() => displayPanel(key)}
              >
                <Icon />
                {name}
              </button>
            ))}
          </div>
          {panel !== 'model' && (
            <button className="back-model" onClick={() => displayPanel('model')}>
              返回建模
            </button>
          )}
          {!pending && target && !status?.changed && model.summary}
          <button
            className="desk-fold"
            aria-label={collapsed ? '展开功能栏' : '收起功能栏'}
            onClick={() => fold(!collapsed)}
          >
            {collapsed ? <LeftOutlined /> : <RightOutlined />}
          </button>
        </div>
        {pending && !busy && (replacing || attempted.current === pending || status?.derived) && (
          <div className="desk-notice">
            <span>
              画布仍为 {formula}，待载入 {pending.formula}。{unsaved ? '切换前可先存入个人材料库。' : ''}
            </span>
            <button
              className="btn"
              disabled={!!status?.busy || !!status?.derived}
              onClick={() => void loadModel(pending)}
            >
              切换到预览结构
            </button>
          </div>
        )}
        {status?.changed && panel === 'model' && !pending && (
          <div className="desk-notice">
            {savedEntry && !unsaved ? (
              <>
                <span>已保存编辑副本。</span>
                <button
                  className="btn"
                  onClick={() => {
                    setMode('personal');
                    pick({ kind: 'personal', id: savedEntry });
                  }}
                >
                  用已保存副本建模
                </button>
              </>
            ) : (
              <span>画布保留手动编辑。切面和位点基于原输入，如需沿用修改，请先存入个人材料库。</span>
            )}
          </div>
        )}
        <div className="desk-split" inert={model.pending}>
          <aside className="source-tree">
            <h3>结构来源</h3>
            <nav aria-label="结构来源">
              {(Object.keys(modes) as Mode[]).map((k) => {
                const Icon = icons[k];
                return (
                  <button key={k} aria-pressed={mode === k} onClick={() => change(k)}>
                    <Icon />
                    {modes[k]}
                  </button>
                );
              })}
            </nav>
            {result && (
              <div className="site-tree" ref={tree} key={result.structure}>
                <h3>模型组成</h3>
                <b>
                  <BuildOutlined /> {result.formula}
                </b>
                {Object.entries(result.counts).map(([el, n]) => (
                  <details key={el}>
                    <summary>
                      {el} <span>× {n}</span>
                    </summary>
                    <small>笛卡尔坐标 · Å</small>
                    {result.scene.sites.map(
                      ([symbol, x, y, z], i) =>
                        el === symbol && (
                          <button
                            key={i}
                            aria-pressed={selected.includes(i)}
                            disabled={!!status?.derived}
                            onClick={(e) =>
                              control('pick', { index: i, toggle: e.metaKey || e.ctrlKey || e.shiftKey })
                            }
                          >
                            <b>
                              {el} {i + 1}
                            </b>
                            <br />
                            {[x, y, z].map((v) => +v.toFixed(4)).join(' · ')}
                          </button>
                        ),
                    )}
                  </details>
                ))}
                {result.atoms > 2000 && <small>坐标仅列出前 2000 个原子</small>}
              </div>
            )}
          </aside>
          <StructureStart
            state={{ ...start, result: status?.changed ? undefined : model.result }}
            build={mode === 'build'}
            remote={!offline}
            canvas={canvas}
            picker={model.panel || picker}
            studio
            heading={
              !model.panel && (
                <>
                  {headings[mode] && <h3>{headings[mode]}</h3>}
                  {model.reason && <small>{model.reason}</small>}
                </>
              )
            }
          />
        </div>
      </main>
      {spec && (
        <Commit
          spec={spec}
          defaults={desk?.defaults}
          catalog={catalog}
          close={() => dialog(undefined)}
          done={(id) => {
            remember(spec.action === 'save' ? id : '');
            if (spec.action === 'save') void loadCatalog().catch((e) => fail(messageOf(e)));
            mark(spec.revision);
            dialog(undefined);
            message.success(spec.action === 'save' ? '已保存到个人材料库' : '已创建独立研究任务');
          }}
        />
      )}
    </div>
  );
}
