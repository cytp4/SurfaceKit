import { useEffect, useMemo, useRef, useState } from 'react';
import { App as AntApp, ConfigProvider, Modal, Dropdown, Select, Alert, Spin } from 'antd';
import zhCN from 'antd/locale/zh_CN';
import {
  ArrowLeftOutlined,
  BranchesOutlined,
  CloudServerOutlined,
  DatabaseOutlined,
  DeleteOutlined,
  DownOutlined,
  EditOutlined,
  EllipsisOutlined,
  ExportOutlined,
  FolderOpenOutlined,
  FolderOutlined,
  HistoryOutlined,
  InboxOutlined,
  LaptopOutlined,
  PlusOutlined,
  ReloadOutlined,
  RightOutlined,
  SearchOutlined,
  StarFilled,
  StarOutlined,
  ApartmentOutlined,
  AppstoreOutlined,
  FileOutlined,
  SettingOutlined,
  BarChartOutlined,
  MenuFoldOutlined,
  MenuUnfoldOutlined,
} from '@ant-design/icons';
import { api } from '../api';
import ServerSettings, { Server } from '../ServerSettings';
import RemoteDirectoryPicker from '../RemoteDirectoryPicker';
import StructureEditor from '../StructureEditor';
import { lazy, Suspense } from 'react';
import { Brand } from './Shared';
import { Draft, drafts, groups, ids, materials, Sample } from './model';
import { ScienceIcon } from './ScienceIcon';
import './research.css';
import { sendToDesk } from './deskTransfer';
import { StructureStart, useStructureStart } from './StructureStart';
import { Cells, type BulkStart } from './Bulk';
import { PatternLab, transferSite, stages, type Memory } from './PatternLab';
import { SurfaceLab, tools, type Tool, type Batch } from './SurfaceLab';
import { VaspRuns } from './VaspRuns';
import { StudyFlow, Transfer, type FlowAction, analysisLink } from './StudyFlow';
import { ExperimentOutlined } from '@ant-design/icons';
import { Parameters, Demo, demos, ResearchHistory, versionName } from './Parameters';

const AnalysisCenter = lazy(() => import('./AnalysisCenter'));
const StructureDesk = lazy(() => import('./StructureDesk'));
const Materials = lazy(() => import('./Materials'));
const JobCenter = lazy(() => import('./JobCenter'));
export type Space = { id: string; server_id: string; name: string; root: string };
type Version = ResearchHistory & {
  number: number;
  path: string;
  atoms: number;
  formula: string;
  created: number;
  source: string | null;
  sample?: Sample | Demo;
  digest: string;
  origin?: { id: string; version: number; offline?: boolean };
};
type Status = 'active' | 'archived' | 'trash';
export type Item = {
  id: string;
  parent: string | null;
  name: string;
  note: string;
  favorite: boolean;
  status: Status;
  created: number;
  updated: number;
  revision: number;
  versions: Version[];
  thumbnail?: [number, number, string][];
};
type Result = { root: string; records: Item[]; changed?: string };
type Dialog = {
  start?: 'build' | 'upload';
  mode: 'project' | 'task' | 'branch' | 'edit';
  target?: Item;
  version?: number;
};
type Save = (values: Record<string, unknown>, target?: Item) => Promise<Result>;
const query = new URLSearchParams(location.search);
const node = query.get('node');
const workspaceKey = 'surfacekit.active.space';
const taskUrl = (space: string, id: string) => '/?space=' + encodeURIComponent(space) + '&node=' + id;
const time = (n: number) =>
  new Date(n).toLocaleString('zh-CN', {
    month: 'numeric',
    day: 'numeric',
    hour: '2-digit',
    minute: '2-digit',
    hour12: false,
  });
const latest = (item: Item) => item.versions.at(-1);
const statusNames = { active: '进行中', archived: '已归档', trash: '回收站' };
const errorText = (e: unknown) => (e instanceof Error ? e.message : String(e));

export function Picker({
  space,
  library,
  path,
  onSelect,
  cif = false,
}: {
  cif?: boolean;
  space: string;
  path: string;
  library: string;
  onSelect: (value: string) => void;
}) {
  const [dir, setDir] = useState('.'),
    [offset, page] = useState(0);
  const [list, setList] = useState<{
    entries: { name: string; path: string; directory: boolean }[];
    total: number;
  }>();
  const [error, setError] = useState('');
  useEffect(() => {
    let live = true;
    setList(undefined);
    setError('');
    api(
      '/projects/' +
        space +
        (library === 'project' || library === 'slabs' ? '/files?' : '/bulk-files?') +
        new URLSearchParams({ source: library, path: dir, offset: String(offset) }),
    )
      .then((r) => {
        if (live) setList(r);
      })
      .catch((e) => {
        if (live) setError(errorText(e));
      });
    return () => {
      live = false;
    };
  }, [space, library, dir, offset]);
  const enter = (p: string) => {
    setDir(p);
    page(0);
  };
  const entries =
    list?.entries.filter(
      (f) => f.directory || /^(POSCAR|CONTCAR)|\.vasp$/i.test(f.name) || (cif && /\.cif$/i.test(f.name)),
    ) || [];
  return (
    <div className="filepick">
      <div className="row">
        <button
          type="button"
          disabled={dir === '.'}
          onClick={() => enter(dir.split('/').slice(0, -1).join('/') || '.')}
        >
          ↑ 上一级
        </button>
        <code>{dir === '.' ? '工作目录' : dir}</code>
      </div>
      <div className="pick-list">
        {error ? (
          <p role="alert">{error}</p>
        ) : !list ? (
          <Spin />
        ) : !entries.length ? (
          <p>本页没有子目录或结构文件</p>
        ) : (
          entries.map((f) => (
            <button
              key={f.path}
              type="button"
              className={f.path === path ? 'chosen' : ''}
              onClick={() => (f.directory ? enter(f.path) : onSelect(f.path))}
            >
              {f.directory ? <FolderOutlined /> : <FileOutlined />}
              {f.name}
            </button>
          ))
        )}
      </div>
      {list && list.total > 150 && (
        <div className="row">
          <button type="button" disabled={!offset} onClick={() => page(offset - 150)}>
            上一页
          </button>
          <span>
            {offset + 1}–{Math.min(offset + 150, list.total)} / {list.total}
          </span>
          <button type="button" disabled={offset + 150 >= list.total} onClick={() => page(offset + 150)}>
            下一页
          </button>
        </div>
      )}
    </div>
  );
}

function EditDialog({
  spec,
  space,
  projects,
  save,
  close,
}: {
  spec: Dialog;
  space: string;
  projects: Item[];
  save: Save;
  close: () => void;
}) {
  const { mode, target, version } = spec;
  const { modal } = AntApp.useApp();
  const [name, setName] = useState(
    mode === 'edit' ? target!.name : mode === 'branch' ? target!.name + ' · 分支' : '',
  );
  const [note, setNote] = useState(mode === 'edit' ? target!.note : '');
  const [parent, choose] = useState(target?.id ?? projects[0]?.id);
  const [source, pick] = useState('');
  const [library, setLibrary] = useState('project');
  const [sample, setSample] = useState<Sample | Demo>('pag111');
  const [kind, setKind] = useState<string>(spec.start || 'build');
  const [projectName, setProjectName] = useState('');
  const start = useStructureStart(space, false, mode === 'task');
  const starting = mode === 'task' && (kind === 'build' || kind === 'upload');
  const defaultName =
    starting && start.result
      ? kind === 'build'
        ? start.result.formula +
          ' · ' +
          (start.draft.lattice === 'custom' ? '自定义晶胞' : start.draft.lattice.toUpperCase())
        : start.result.source.path?.slice(0, 100) || ''
      : '';
  function change(next: string) {
    if (next === kind) return;
    start.reset();
    fail('');
    setKind(next);
  }
  const [problem, fail] = useState(''),
    [saving, busy] = useState(false);
  const [previous] = useState<Draft[]>(drafts);
  const [local, setLocal] = useState<Item[]>([]);
  const [draftId, setDraft] = useState('');
  const [number, selectVersion] = useState(1);
  const draft = local.find((t) => t.id === draftId);
  const chooseDraft = (d: Item) => {
    setDraft(d.id);
    selectVersion(latest(d)!.number);
    setName(d.name);
  };
  useEffect(() => {
    if (space === 'offline' || mode !== 'task') return;
    api('/studio/offline', { action: 'list' })
      .then((r: Result) =>
        setLocal(
          r.records.filter((t) => t.status === 'active' && latest(t)).sort((a, b) => b.updated - a.updated),
        ),
      )
      .catch(() => fail('离线草稿暂时无法读取，仍可从服务器选择文件。'));
  }, [space, mode]);
  const title = { project: '新建课题', task: '新建研究任务', branch: '新建分支', edit: '编辑名称与备注' }[
    mode
  ];
  const owner = mode === 'task' ? projects.find((p) => p.id === parent) : target;
  const submit = async () => {
    if (saving) return;
    const demoName =
      mode === 'task' &&
      kind === 'sample' &&
      (sample === 'ag111' || sample === 'pag111' || sample === 'ag_bulk' || sample === 'p4')
        ? demos[sample]
        : '';
    if (starting && note.length > 1000) return fail('研究备注请控制在 1000 字以内。');
    if (starting && !start.result) return fail('请先预览结构。');
    if (starting && !owner && !projectName.trim()) {
      document.getElementById('new-crystal-project')?.focus();
      return fail('请填写课题名称。');
    }
    if (!name.trim() && !demoName && !defaultName) return fail('请填写名称。');
    if (mode === 'task' && !starting && !owner) return fail('请先新建或恢复一个课题。');
    if (mode === 'task' && kind === 'file' && !source.trim()) return fail('请选择结构文件。');
    busy(true);
    fail('');
    const popup = mode === 'branch' || mode === 'task' ? window.open('about:blank', '_blank') : null;
    if (popup) {
      popup.opener = null;
      popup.document.body.textContent = '正在创建独立任务…';
    }
    try {
      const result = starting
        ? await save(
            {
              action: 'material',
              source: start.result!.source,
              digest: start.result!.digest,
              name: name.trim() || defaultName.slice(0, 100),
              note,
              ...(owner ? {} : { project_name: projectName.trim() }),
            },
            owner,
          )
        : await save(
            {
              action: mode === 'edit' ? 'edit' : mode === 'branch' ? 'branch' : 'create',
              name: name.trim() || demoName,
              note,
              version,
              ...(mode === 'task'
                ? kind === 'file'
                  ? { source: source.trim(), library }
                  : kind === 'draft'
                    ? { offline_task: draftId, version: number }
                    : { sample }
                : {}),
            },
            owner,
          );
      close();
      if (mode === 'task' || mode === 'branch') {
        const url = taskUrl(space, result.changed!);
        if (popup && !popup.closed) popup.location.replace(url);
        else
          modal.info({
            title: '已创建独立任务',
            content: (
              <a href={url} target="_blank" rel="noopener">
                点击在新标签页打开「{name || defaultName || demoName}」 <ExportOutlined />
              </a>
            ),
            okText: '留在当前页面',
          });
      }
    } catch (e) {
      popup?.close();
      fail(errorText(e));
    } finally {
      busy(false);
    }
  };
  return (
    <Modal
      open
      title={title}
      onCancel={() => !saving && close()}
      okText={['branch', 'task'].includes(mode) ? '创建并打开' : '保存'}
      cancelText="取消"
      onOk={submit}
      confirmLoading={saving}
      width={mode === 'task' ? 840 : 550}
      style={mode === 'task' ? { top: 16 } : undefined}
      styles={starting ? { body: { maxHeight: 'calc(100dvh - 156px)', overflowY: 'auto' } } : undefined}
      footer={
        starting
          ? (_, { OkBtn, CancelBtn }) => (
              <div className="desk-modal-footer">
                <button
                  className="btn"
                  disabled={!start.result || saving}
                  onClick={() => {
                    if (!start.result) return;
                    if (!sendToDesk(space, { input: start.result, projectName, name, note }, owner?.id))
                      fail('请允许此站点打开新的结构工作台标签页。');
                  }}
                >
                  <EditOutlined />
                  在结构工作台编辑 <ExportOutlined />
                </button>
                <CancelBtn />
                <OkBtn />
              </div>
            )
          : undefined
      }
      okButtonProps={{ disabled: starting && !start.result }}
    >
      <div className={starting ? 'edit-study new-structure' : 'edit-study'} inert={saving}>
        <div className={mode === 'task' ? 'task-identity' : ''}>
          {mode === 'task' &&
            (!projects.length ? (
              <label>
                新课题名称
                <input
                  id="new-crystal-project"
                  value={projectName}
                  maxLength={100}
                  placeholder="例如 P–Ag 表面研究"
                  onChange={(e) => setProjectName(e.target.value)}
                />
              </label>
            ) : (
              <label>
                所属课题
                <select value={parent} onChange={(e) => choose(e.target.value)}>
                  {projects.map((p) => (
                    <option key={p.id} value={p.id}>
                      {p.name}
                    </option>
                  ))}
                </select>
              </label>
            ))}
          {mode === 'branch' && (
            <div className="r-hint">
              从「{target!.name}」的 V{version} 创建分支。继承该版本的结构、参数和锁定状态，原任务不变。
            </div>
          )}
          <label>
            {mode === 'project' ? '课题名称' : mode === 'task' ? '任务名称' : '名称'}
            <input
              autoFocus
              placeholder={
                mode === 'project'
                  ? '例如 P–Ag 表面物理研究'
                  : starting
                    ? defaultName || '可选，默认使用预览结构名称'
                    : mode === 'task' &&
                        kind === 'sample' &&
                        (sample === 'ag111' || sample === 'pag111' || sample === 'ag_bulk' || sample === 'p4')
                      ? demos[sample]
                      : '输入名称'
              }
              maxLength={100}
              value={name}
              onChange={(e) => setName(e.target.value)}
            />
          </label>
        </div>
        {mode === 'task' && (
          <>
            <div className="tabs-r task-sources">
              <button className={kind === 'build' ? 'sel' : ''} onClick={() => change('build')}>
                从零建结构
              </button>
              <button className={kind === 'upload' ? 'sel' : ''} onClick={() => change('upload')}>
                导入结构
              </button>
              {projects.length > 0 && (
                <>
                  <button className={kind === 'file' ? 'sel' : ''} onClick={() => change('file')}>
                    {space === 'offline' ? '草稿目录' : '服务器文件'}
                  </button>
                  <button className={kind === 'sample' ? 'sel' : ''} onClick={() => change('sample')}>
                    测试模板与示例
                  </button>
                  {local.length > 0 && (
                    <button
                      className={kind === 'draft' ? 'sel' : ''}
                      onClick={() => {
                        change('draft');
                        chooseDraft(local[0]);
                      }}
                    >
                      离线草稿
                    </button>
                  )}
                  {previous.length > 0 && (
                    <button
                      className={kind === 'old' ? 'sel' : ''}
                      onClick={() => {
                        change('old');
                        setName(previous[0].name);
                        setSample(previous[0].sample);
                      }}
                    >
                      旧版预览任务
                    </button>
                  )}
                </>
              )}
              <a
                className="open-materials"
                target="_blank"
                rel="noopener"
                href={'/?materials=1&space=' + space + '&project=' + (parent || '')}
              >
                <DatabaseOutlined /> 材料库 <ExportOutlined />
              </a>
            </div>
            {starting ? (
              <StructureStart state={start} build={kind === 'build'} remote={space !== 'offline'} />
            ) : kind === 'file' ? (
              <>
                {space !== 'offline' && (
                  <select
                    aria-label="结构来源"
                    value={library}
                    onChange={(e) => {
                      setLibrary(e.target.value);
                      pick('');
                    }}
                  >
                    <option value="project">当前工作目录</option>
                    <option value="mp">MP 下载库</option>
                    <option value="inputs">体相输入与优化结果</option>
                    <option value="archive">优化体相库</option>
                    <option value="slabs">已生成表面</option>
                  </select>
                )}
                <Picker
                  key={library}
                  library={library}
                  space={space}
                  path={source}
                  onSelect={(path) => {
                    pick(path);
                    if (!name) setName(path.split('/').pop()!);
                  }}
                />
                <input
                  aria-label="结构文件路径"
                  placeholder="选择结构或输入所选目录内的 POSCAR、CONTCAR 或 .vasp 路径"
                  value={source}
                  onChange={(e) => pick(e.target.value)}
                />
              </>
            ) : kind === 'draft' ? (
              <>
                <select
                  aria-label="离线任务"
                  value={draftId}
                  onChange={(e) => chooseDraft(local.find((t) => t.id === e.target.value)!)}
                >
                  {local.map((d) => (
                    <option key={d.id} value={d.id}>
                      {d.name} · {time(d.updated)}
                    </option>
                  ))}
                </select>
                <select aria-label="草稿版本" value={number} onChange={(e) => selectVersion(+e.target.value)}>
                  {draft?.versions
                    .slice()
                    .reverse()
                    .map((v) => (
                      <option key={v.number} value={v.number}>
                        V{v.number} · {v.formula} · {v.atoms} 个原子
                      </option>
                    ))}
                </select>
                <small>将选定的结构、参数和锁定状态保存到服务器。本机草稿及历史版本保留。</small>
              </>
            ) : kind === 'sample' ? (
              <>
                {' '}
                <select
                  aria-label="示例结构"
                  value={sample}
                  onChange={(e) => setSample(e.target.value as Sample | Demo)}
                >
                  <optgroup label="测试模板 · 示例参数，未经弛豫">
                    {Object.entries(demos).map(([key, label]) => (
                      <option key={key} value={key}>
                        {label} · 演示
                      </option>
                    ))}
                  </optgroup>
                  {ids.map((id) => (
                    <option key={id} value={id}>
                      {materials[id].name} · {materials[id].data.positions.length} 原子
                    </option>
                  ))}
                </select>
                {sample === 'p4' && <p>4 个 P · 正四面体初猜 · 边长 2.2 Å · 仅用于演示</p>}
                {sample === 'ag_bulk' && (
                  <small>面心立方 Ag · 4 个原子 · 初始晶格常数 4.10 Å，仅用于演示。</small>
                )}
                {(sample === 'ag111' || sample === 'pag111') && (
                  <small>
                    4 × 4 · 四层 Ag (111){sample === 'pag111' ? ' · P 顶位初始高度 2 Å' : ''}
                    。附演示参数，未经弛豫与收敛测试。
                  </small>
                )}
              </>
            ) : (
              <>
                <select
                  aria-label="旧版预览任务"
                  onChange={(e) => {
                    const d = previous[+e.target.value];
                    setName(d.name);
                    setSample(d.sample);
                  }}
                >
                  {previous.map((d, i) => (
                    <option key={d.id} value={i}>
                      {d.name}
                    </option>
                  ))}
                </select>
                <small>沿用名称和原始示例。浏览器中的原预览与视图设置会保留。</small>
              </>
            )}
          </>
        )}
        <div className={starting ? 'crystal-notes' : ''}>
          <label>
            研究备注
            <textarea
              rows={starting ? 1 : 2}
              placeholder="可选，记录研究目的或参数选择"
              value={note}
              maxLength={starting ? 1000 : 3000}
              onChange={(e) => setNote(e.target.value)}
            />
          </label>
          <div className="r-hint">
            {space === 'offline' ? '仅保存在这台电脑的离线草稿区。' : '保存在选定的服务器工作目录。'}
            {mode === 'task' && '原结构和已有计算文件保持不变。'}
          </div>
        </div>
        {problem && <Alert type="error" showIcon message={problem} />}
      </div>
    </Modal>
  );
}

function Tree({ records, space, current }: { records: Item[]; space: string; current?: string }) {
  const [fold, collapse] = useState<Set<string>>(new Set());
  const children = new Map<string | null, Item[]>();
  const ids = new Set(records.map((r) => r.id));
  for (const item of records) {
    const parent = item.parent && ids.has(item.parent) ? item.parent : null;
    if (!children.has(parent)) children.set(parent, []);
    children.get(parent)!.push(item);
  }
  const render = (parent: string | null): React.ReactNode =>
    children.get(parent)?.map((t) => {
      const closed = fold.has(t.id),
        has = children.has(t.id);
      const toggle = () => {
        const v = new Set(fold);
        closed ? v.delete(t.id) : v.add(t.id);
        collapse(v);
      };
      return (
        <li key={t.id}>
          <div className={t.id === current ? 'sel' : ''}>
            <button title={closed ? '展开' : '收起'} onClick={toggle} disabled={!has}>
              {has && (closed ? <RightOutlined /> : <DownOutlined />)}
            </button>
            {t.parent ? (
              <a href={taskUrl(space, t.id)} target="_blank" rel="noopener">
                <BranchesOutlined />
                {t.name}
              </a>
            ) : (
              <button onClick={toggle}>
                <FolderOutlined />
                {t.name}
              </button>
            )}
            {t.status !== 'active' && <small>{statusNames[t.status]}</small>}
          </div>
          {has && !closed && <ul>{render(t.id)}</ul>}
        </li>
      );
    });
  return <ul className="research-tree">{render(null)}</ul>;
}

function Task({
  item,
  spaces,
  space,
  root,
  records,
  dialog,
  save,
  onSaved,
  onBranches,
}: {
  item: Item;
  spaces: (Space & { label: string })[];
  space: string;
  root: string;
  records: Item[];
  dialog: (d: Dialog) => void;
  save: Save;
  onSaved: (i: Item) => void;
  onBranches: (branches: Item[]) => void;
}) {
  const [tree, toggle] = useState(false),
    [show, side] = useState(innerWidth > 840);
  const [fromCluster, setFromCluster] = useState(() => query.get('cluster') ?? '');
  const [group, setGroup] = useState(fromCluster ? 5 : 0);
  const [linkedRun, linkRun] = useState(query.get('run') || '');
  const [runs, showRuns] = useState<BulkStart | undefined>(linkedRun ? 'history' : undefined);
  const [flow, openFlow] = useState(query.has('flow') && !linkedRun);
  const [transfer, openTransfer] = useState(false);
  const [seedVersion, setSeedVersion] = useState<number>();
  const [stage, openStage] = useState<number>();
  const memory = useRef<Memory>({});
  const [model, openModel] = useState<Tool | undefined>(fromCluster ? 'supported' : undefined);
  const [batch, setBatch] = useState<Batch>();
  const [cells, showCells] = useState(false);
  const [panel, openPanel] = useState<{
    version: Version;
    edit: boolean;
    target: Item;
    suggestion?: { encut: number; memo: string };
  }>();
  const [dirty, setDirty] = useState(false);
  const [error, fail] = useState('');
  const current = latest(item)!;
  const editorTitle = useRef(item.name);
  const category = groups[group];
  function proceed(action: FlowAction) {
    openFlow(false);
    if (action === 'transfer') openTransfer(true);
    else if (action === 'parameters') openPanel({ version: current, edit: true, target: item });
    else if (action === 'patterns') {
      setGroup(3);
      openStage(-1);
    } else if ('tool' in action) {
      setGroup(action.tool === 'sites' ? 3 : ['cluster', 'supported'].includes(action.tool) ? 5 : 2);
      openModel(action.tool);
    } else {
      setGroup(action.group);
      linkRun(action.run || '');
      showRuns(action.start);
    }
  }
  useEffect(() => setDirty(false), [current.path]);
  const { modal } = AntApp.useApp();
  useEffect(() => {
    document.title = item.name + ' · SurfaceKit';
  }, [item.name]);
  const restore = (v: Version) =>
    modal.confirm({
      title: '将 V' + v.number + ' 恢复为新的当前版本？',
      content: '恢复该版本的结构、参数和锁定状态。现有版本全部保留。',
      okText: '恢复',
      cancelText: '取消',
      onOk: async () => {
        try {
          await save({ action: 'restore', version: v.number }, item);
        } catch (e) {
          fail(errorText(e));
        }
      },
    });
  const parent = records.find((r) => r.id === item.parent);
  const closeModel = () => {
    openModel(undefined);
    if (fromCluster) {
      setFromCluster('');
      const page = new URL(location.href);
      page.searchParams.delete('cluster');
      history.replaceState(null, '', page);
    }
    openStage(undefined);
    setSeedVersion(undefined);
  };
  const modelProps = {
    item,
    space,
    dirty,
    close: closeModel,
    saved: onSaved,
    created: (items: Item[]) => {
      onBranches(items);
      toggle(true);
      side(true);
    },
    calculate: (data: Batch) => {
      closeModel();
      setBatch(data);
      showRuns('surface');
    },
  };
  return (
    <div className="research-task">
      <header className="row">
        <Brand />
        <div className="crumb">
          <a href={'/?space=' + space}>研究项目</a>
          <RightOutlined />
          <b>{item.name}</b>
          <button
            className="icon"
            title="编辑名称与备注"
            onClick={() => dialog({ mode: 'edit', target: item })}
          >
            <EditOutlined />
          </button>
          <span className="badge">
            {space === 'offline' ? '离线草稿' : '服务器'} · V{current.number}
          </span>
        </div>
        <button className="btn" onClick={() => openFlow(true)}>
          <ApartmentOutlined />
          研究流程
        </button>
        {space === 'offline' ? (
          <button
            className="btn"
            disabled={dirty || item.status !== 'active'}
            onClick={() => openTransfer(true)}
          >
            <CloudServerOutlined />
            转到服务器
          </button>
        ) : (
          <>
            <a
              className="btn"
              href={'/?jobs=1&space=' + space + '&task=' + item.id}
              target="_blank"
              rel="noopener"
            >
              <CloudServerOutlined />
              作业管理
            </a>
            <a
              className="btn"
              href={analysisLink(space, item.id, current.number)}
              target="_blank"
              rel="noopener"
            >
              <BarChartOutlined />
              数据分析
            </a>
          </>
        )}
        <button className="btn" onClick={() => showRuns('default')}>
          <ExperimentOutlined />
          VASP 计算
        </button>
        <button className="btn" onClick={() => openPanel({ version: current, edit: true, target: item })}>
          <SettingOutlined />
          计算参数
        </button>
        <button
          className="btn primary"
          disabled={item.status !== 'active'}
          onClick={() => dialog({ mode: 'branch', target: item, version: current.number })}
        >
          <BranchesOutlined />
          新建分支
        </button>
      </header>
      <nav>
        <button onClick={() => side(!show)} title={show ? '隐藏研究历史' : '显示研究历史'}>
          {show ? <MenuFoldOutlined /> : <MenuUnfoldOutlined />}
        </button>
        {groups.map((g, i) => (
          <button key={g.name} onClick={() => setGroup(i)} className={i === group ? 'active' : ''}>
            <ScienceIcon index={i} />
            {g.name}
          </button>
        ))}
      </nav>
      {group === 1 && (
        <div className="context-bar bulk-actions">
          <button onClick={() => showCells(true)}>晶体分析与转换</button>
          {(
            [
              ['encut', 'ENCUT 收敛'],
              ['kpoints', 'KPOINTS 收敛'],
              ['relax', '直接弛豫'],
              ['eos', '晶格扫描与 EOS'],
              ['static', '静态参考能'],
              ['history', '计算记录'],
            ] as const
          ).map(([key, text]) => (
            <button key={key} onClick={() => showRuns(key)}>
              {text}
            </button>
          ))}
          {space !== 'offline' && (
            <a href={'/?classic=02&space=' + space} target="_blank" rel="noopener">
              经典版体相研究 <ExportOutlined />
            </a>
          )}
        </div>
      )}
      {group >= 2 && group <= 4 && (
        <div className="context-bar bulk-actions">
          {((group === 2 ? ['slab', 'layers', 'vacuum'] : group === 3 ? ['sites'] : []) as Tool[]).map(
            (key) => (
              <button key={key} onClick={() => openModel(key)}>
                {tools[key]}
              </button>
            ),
          )}
          {group === 3 && <button onClick={() => openStage(-1)}>多原子与共吸附</button>}
          {group === 4 &&
            stages.map((name, i) => (
              <button key={name} onClick={() => openStage(i)}>
                {name}
              </button>
            ))}
          {group !== 4 && (
            <>
              <button onClick={() => showRuns('default')}>{group === 2 ? '表面弛豫' : '吸附弛豫'}</button>
              <button
                onClick={() => showRuns(current.model_kind === 'adsorption' ? 'adsorption' : 'surface')}
              >
                {current.model_kind === 'adsorption'
                  ? '吸附静态能量'
                  : group === 2
                    ? '静态与表面能'
                    : '清洁表面静态能'}
              </button>
              {group === 3 && current.model_kind !== 'adsorption' && (
                <button onClick={() => showRuns('adsorption')}>吸附静态能量</button>
              )}
              {space !== 'offline' && (
                <a
                  href={analysisLink(space, item.id, current.number, undefined, true)}
                  target="_blank"
                  rel="noopener"
                >
                  关联表面相图 ↗
                </a>
              )}
            </>
          )}
          <button onClick={() => showRuns('history')}>计算记录</button>
          {space !== 'offline' && (
            <a href={'/?classic=' + category.classic + '&space=' + space} target="_blank" rel="noopener">
              经典版{category.name} <ExportOutlined />
            </a>
          )}
        </div>
      )}
      {group === 5 && (
        <div className="context-bar bulk-actions">
          <button onClick={() => openModel('cluster')}>自由团簇建模</button>
          <button onClick={() => openModel('supported')}>团簇放到表面</button>
          <button onClick={() => showRuns('default')}>
            {current.model_kind === 'adsorption'
              ? '吸附弛豫'
              : current.model_kind === 'surface'
                ? '表面弛豫'
                : '团簇弛豫'}
          </button>
          <button onClick={() => showRuns('history')}>计算记录</button>
          {current.model_kind === 'cluster' && <span>自由团簇 · 单 Γ 点</span>}
          {space !== 'offline' && (
            <a href={'/?classic=07&space=' + space} target="_blank" rel="noopener">
              经典版团簇 <ExportOutlined />
            </a>
          )}
        </div>
      )}
      {error && <Alert type="error" message={error} closable onClose={() => fail('')} />}
      {item.status !== 'active' && (
        <Alert type="warning" message="此任务已归档或移入回收站，请先返回首页恢复后再保存。" />
      )}
      <main>
        {show && (
          <aside className="version-side">
            <div className="tabs-r">
              <button className={!tree ? 'sel' : ''} onClick={() => toggle(false)}>
                <HistoryOutlined />
                版本
              </button>
              <button className={tree ? 'sel' : ''} onClick={() => toggle(true)}>
                <ApartmentOutlined />
                研究树
              </button>
            </div>
            {tree ? (
              <Tree space={space} records={records} current={item.id} />
            ) : (
              <>
                <div className="origin">
                  {parent && <small>{parent.parent ? '上级任务' : '所属课题'}</small>}
                  {parent?.parent ? (
                    <a href={taskUrl(space, parent.id)} target="_blank" rel="noopener">
                      {parent.name} · V{item.versions[0].origin?.version}
                      <ExportOutlined />
                    </a>
                  ) : (
                    <b>{parent?.name}</b>
                  )}
                  {item.note && <p>{item.note}</p>}
                </div>
                {[...item.versions].reverse().map((v) => (
                  <div className={'version' + (v === current ? ' latest' : '')} key={v.number}>
                    <b>
                      V{v.number}　{v.formula}
                    </b>
                    <button
                      className="version-detail"
                      title={'查看 V' + v.number + ' 版本详情'}
                      onClick={() => openPanel({ version: v, edit: false, target: item })}
                    >
                      {versionName(v)} ↗
                    </button>
                    {v.settings && (
                      <small
                        className={
                          v.settings.values.encut &&
                          v.guidance?.suggested &&
                          v.settings.values.encut < v.guidance.suggested
                            ? 'low'
                            : ''
                        }
                      >
                        ENCUT {v.settings.values.encut ? v.settings.values.encut + ' eV' : '待读取'}
                        {v.settings.locks.includes('encut') ? ' · 已锁定' : ''}
                        {v.settings.values.encut &&
                        v.guidance?.suggested &&
                        v.settings.values.encut < v.guidance.suggested
                          ? ' · 请核对'
                          : ''}
                      </small>
                    )}
                    {v.reference && (
                      <small>
                        体相参考 · {v.reference.formula} {v.reference.per_atom.toFixed(5)} eV/atom
                      </small>
                    )}
                    <p>
                      {v.atoms} 个原子　{time(v.created)}
                    </p>
                    <small>
                      {v.material
                        ? v.material.label.replace(/^本机文件 · 从零建结构 · (.*)\.vasp$/, '从零建结构 · $1')
                        : v.origin
                          ? (v.origin.offline ? '离线草稿 V' : '源自 V') + v.origin.version
                          : v.sample
                            ? '示例 · ' +
                              (v.sample === 'pag111' ||
                              v.sample === 'ag111' ||
                              v.sample === 'ag_bulk' ||
                              v.sample === 'p4'
                                ? demos[v.sample]
                                : materials[v.sample].name)
                            : v.source}
                    </small>
                    <div>
                      <button
                        disabled={item.status !== 'active'}
                        onClick={() => dialog({ mode: 'branch', target: item, version: v.number })}
                      >
                        从此分支 ↗
                      </button>
                      <a
                        title={'预览已保存的 V' + v.number + '，可存入个人库'}
                        href={'/?materials=1&space=' + space + '&task=' + item.id + '&version=' + v.number}
                        target="_blank"
                        rel="noopener"
                      >
                        存入材料库 ↗
                      </a>
                      <a
                        title="打开已保存结构的独立副本"
                        href={
                          '/?structures=1&space=' +
                          space +
                          '&kind=version&id=' +
                          item.id +
                          '&version=' +
                          v.number
                        }
                        target="_blank"
                        rel="noopener"
                      >
                        独立编辑 ↗
                      </a>
                      {v !== current && (
                        <button
                          title={dirty ? '请先保存当前结构' : undefined}
                          disabled={item.status !== 'active' || dirty}
                          onClick={() => restore(v)}
                        >
                          恢复
                        </button>
                      )}
                    </div>
                  </div>
                ))}
              </>
            )}
          </aside>
        )}
        <section className="editor-box">
          <button
            className="version-switch"
            aria-label={show ? '收起版本栏' : '展开版本栏'}
            title={show ? '收起版本栏' : '展开版本栏'}
            aria-expanded={show}
            onClick={() => side(!show)}
          >
            <RightOutlined rotate={show ? 180 : 0} />
          </button>
          <StructureEditor
            key={current.path}
            projectId={space}
            projectName={editorTitle.current}
            path={current.path}
            onDirty={setDirty}
            expectedDigest={current.digest}
            researchId={item.id}
            workflow="02"
            viewportHeight="100%"
            onSaved={(r) => {
              if (r.record) onSaved(r.record);
            }}
          />
        </section>
      </main>
      {flow && (
        <StudyFlow item={item} space={space} dirty={dirty} go={proceed} close={() => openFlow(false)} />
      )}
      {transfer && <Transfer item={item} spaces={spaces} dirty={dirty} close={() => openTransfer(false)} />}
      {cells && (
        <Cells item={item} space={space} dirty={dirty} saved={onSaved} close={() => showCells(false)} />
      )}
      {model && (
        <SurfaceLab
          {...modelProps}
          kind={model}
          records={records}
          fromCluster={fromCluster}
          transfer={(v, el, h, min, xy) => {
            transferSite(item, memory.current, v, el, h, min, xy);
            setSeedVersion(v);
            openModel(undefined);
            setGroup(4);
            openStage(4);
          }}
        />
      )}
      {stage !== undefined && (
        <PatternLab {...modelProps} start={stage} initial={seedVersion} memory={memory.current} />
      )}
      {runs && (
        <VaspRuns
          batch={batch}
          startAt={runs}
          linkedRun={linkedRun}
          linkedIndex={Number(query.get('point') ?? 0)}
          space={space}
          item={item}
          group={group}
          root={root}
          dirty={dirty}
          close={() => {
            showRuns(undefined);
            if (linkedRun) {
              linkRun('');
              const page = new URL(location.href);
              page.searchParams.delete('run');
              page.searchParams.delete('point');
              history.replaceState(null, '', page);
            }
            setBatch(undefined);
          }}
          applied={onSaved}
          suggest={(suggestion) => {
            showRuns(undefined);
            linkRun('');
            setBatch(undefined);
            openPanel({ version: current, edit: true, target: item, suggestion });
          }}
          created={modelProps.created}
        />
      )}
      {panel && (
        <Parameters
          version={panel.version}
          suggestion={panel.suggestion}
          edit={panel.edit}
          id={item.id}
          space={space}
          revision={panel.target.revision}
          dirty={dirty}
          active={item.status === 'active'}
          close={() => openPanel(undefined)}
          save={(req) => save(req, panel.target)}
        />
      )}
      <div className="task-path">
        <span title={root + '/' + current.path}>
          {root}/{current.path}
        </span>
        <b>编辑后点击「保存结构」→「保存为新版本」</b>
      </div>
    </div>
  );
}

type Filter = Status | 'favorite';
function Board({
  records,
  space,
  dialog,
  save,
}: {
  records: Item[];
  space: string;
  dialog: (d: Dialog) => void;
  save: Save;
}) {
  const { message, modal } = AntApp.useApp();
  const [filter, choose] = useState<Filter>('active'),
    [view, layout] = useState<'cards' | 'tree'>('cards'),
    [find, search] = useState('');
  const [folder, enter] = useState('');
  const map = useMemo(() => new Map(records.map((t) => [t.id, t])), [records]);
  const parentOf = (t: Item) => (t.parent ? map.get(t.parent) : undefined);
  const lineage = (t: Item) => {
    const path: Item[] = [];
    let next = parentOf(t);
    while (next && !path.includes(next)) {
      path.unshift(next);
      next = parentOf(next);
    }
    return path;
  };
  const edit = (t: Item, patch: Partial<Item>) =>
    save({ action: 'edit', ...patch }, t).catch((e) => message.error(errorText(e)));
  const visible = records
    .filter(
      (t) =>
        (filter === 'favorite' ? t.favorite && t.status !== 'trash' : t.status === filter) &&
        (!folder || lineage(t).some((p) => p.id === folder)) &&
        (t.name + ' ' + t.note + ' ' + (latest(t)?.formula || ''))
          .toLowerCase()
          .includes(find.trim().toLowerCase()),
    )
    .sort((a, b) => b.updated - a.updated);
  const active = records.filter((t) => t.status === 'active' && !t.parent);
  const visibleIds = new Set(visible.map((t) => t.id));
  const project = folder ? map.get(folder) : undefined;
  const emptyProject = project?.status === 'active' && filter === 'active' && !find.trim() && !visible.length;
  const showTree = view === 'tree' && visible.length > 0;
  const select = (v: Filter) => {
    choose(v);
    enter('');
    search('');
  };
  const menu = (t: Item) => {
    const options = [
      {
        key: 'edit',
        label: '重命名与备注',
        icon: <EditOutlined />,
        onClick: () => dialog({ mode: 'edit', target: t }),
      },
    ];
    if (t.status === 'active' && t.parent)
      options.push({
        key: 'branch',
        label: '创建独立分支',
        icon: <BranchesOutlined />,
        onClick: () => dialog({ mode: 'branch', target: t, version: latest(t)!.number }),
      });
    if (t.status !== 'active')
      options.push({
        key: 'restore',
        label: '恢复到进行中',
        icon: <ReloadOutlined />,
        onClick: () => void edit(t, { status: 'active' }),
      });
    else
      options.push({
        key: 'archive',
        label: '归档',
        icon: <InboxOutlined />,
        onClick: () => void edit(t, { status: 'archived' }),
      });
    if (t.status !== 'trash')
      options.push({
        key: 'trash',
        label: '移入回收站',
        icon: <DeleteOutlined />,
        onClick: () => {
          modal.confirm({
            title: '移入回收站？',
            content: '仅移动「' + t.name + '」这一项。子任务、结构文件和计算结果均会保留。',
            okText: '移入回收站',
            cancelText: '取消',
            onOk: () => edit(t, { status: 'trash' }),
          });
        },
      });
    return options;
  };
  const newTask = (start: Dialog['start'] = 'build') => {
    if (filter !== 'active') select('active');
    dialog({
      mode: 'task',
      start,
      target: project?.status === 'active' ? project : active[0],
    });
  };
  return (
    <>
      <div className="board-head row">
        <div>
          <h1>{project?.name || '研究项目'}</h1>
          <p>
            {project ? (
              <button
                onClick={() => {
                  enter('');
                  search('');
                }}
              >
                <ArrowLeftOutlined />
                返回全部课题
              </button>
            ) : space === 'offline' ? (
              '草稿保存在此电脑，可离线编辑结构。'
            ) : (
              '从零建模或导入结构，任务和版本保存在当前服务器目录。'
            )}
          </p>
        </div>
        <div className="actions">
          <button
            className="btn"
            onClick={() => {
              select('active');
              dialog({ mode: 'project' });
            }}
          >
            <PlusOutlined />
            新建课题
          </button>
          <button className="btn primary" onClick={() => newTask()}>
            <PlusOutlined />
            新建研究任务
          </button>
        </div>
      </div>
      <div className="board-tools row">
        <div className="tabs-r">
          {(
            [
              ['active', '进行中'],
              ['favorite', '收藏'],
              ['archived', '已归档'],
              ['trash', '回收站'],
            ] as const
          ).map(([f, n]) => (
            <button key={f} onClick={() => select(f)} className={filter === f ? 'sel' : ''}>
              {n}
            </button>
          ))}
        </div>
        <div className="actions">
          <label className="search">
            <SearchOutlined />
            <input
              type="search"
              placeholder="名称、化学式或备注"
              value={find}
              onChange={(e) => search(e.target.value)}
            />
          </label>
          <button
            title="卡片视图"
            className={'icon ' + (view === 'cards' ? 'sel' : '')}
            onClick={() => layout('cards')}
          >
            <AppstoreOutlined />
          </button>
          <button
            title="研究树"
            className={'icon ' + (view === 'tree' ? 'sel' : '')}
            onClick={() => layout('tree')}
          >
            <ApartmentOutlined />
          </button>
        </div>
      </div>
      {!visible.length ? (
        <div className="start-folder">
          <FolderOpenOutlined />
          <h3>
            {!records.length || emptyProject
              ? '从一个结构开始研究'
              : project
                ? '这个课题下没有匹配的任务'
                : '没有匹配的记录'}
          </h3>
          <p>
            {!records.length
              ? '预览初始结构，确认后一起创建课题和第一个研究任务。'
              : emptyProject
                ? '从零建模或选择已有结构，创建这个课题的首个任务。'
                : '切换分类或调整搜索词。'}
          </p>
          {(!records.length || emptyProject) && (
            <div className="first-structure">
              <button className="btn primary" onClick={() => newTask('build')}>
                从零建结构 <RightOutlined />
              </button>
              <button className="btn" onClick={() => newTask('upload')}>
                导入结构 <RightOutlined />
              </button>
            </div>
          )}
        </div>
      ) : showTree ? (
        <div className="treeboard">
          <Tree
            space={space}
            records={records.filter(
              (t) => visibleIds.has(t.id) || visible.some((v) => lineage(v).includes(t)),
            )}
          />
        </div>
      ) : (
        <div className="r-grid">
          {visible.map((t) => {
            const v = latest(t),
              parent = parentOf(t);
            return (
              <article key={t.id} className="r-card">
                <div className="row">
                  <span className={'r-type ' + (!v ? 'folder-type' : '')}>
                    {!v ? <FolderOutlined /> : <BranchesOutlined />}
                    {!v ? '课题' : parent?.parent ? '研究分支' : '研究任务'}
                  </span>
                  <div className="actions">
                    <button
                      className="icon"
                      title={t.favorite ? '取消收藏' : '收藏'}
                      onClick={() => void edit(t, { favorite: !t.favorite })}
                    >
                      {t.favorite ? <StarFilled style={{ color: '#cd8d19' }} /> : <StarOutlined />}
                    </button>
                    <Dropdown trigger={['click']} menu={{ items: menu(t) }}>
                      <button className="icon" aria-label={t.name + ' 更多操作'}>
                        <EllipsisOutlined />
                      </button>
                    </Dropdown>
                  </div>
                </div>
                {t.thumbnail?.length ? (
                  <svg viewBox="0 0 88 60" className="card-preview" role="img" aria-label="结构缩略示意图">
                    {t.thumbnail.map(([x, y, el], i) => (
                      <circle
                        key={i}
                        cx={x}
                        cy={y}
                        r={t.thumbnail!.length > 25 ? 3.8 : 5.6}
                        stroke="#fff"
                        strokeWidth=".7"
                        fill={
                          (
                            {
                              Cu: '#bd7044',
                              P: '#efac2c',
                              O: '#da554c',
                              H: '#c2d3e4',
                              N: '#547acc',
                              C: '#414e5e',
                            } as Record<string, string>
                          )[el] || '#209789'
                        }
                      />
                    ))}
                  </svg>
                ) : null}
                {v ? (
                  <a className="r-name" href={taskUrl(space, t.id)} target="_blank" rel="noopener">
                    {t.name}
                    <ExportOutlined />
                  </a>
                ) : (
                  <button
                    className="r-name"
                    onClick={() => {
                      select('active');
                      enter(t.id);
                    }}
                  >
                    {t.name}
                    <RightOutlined />
                  </button>
                )}
                <p title={t.note || parent?.name}>
                  {t.note ||
                    (v
                      ? '来自 ' + parent?.name
                      : records.filter((i) => i.parent === t.id).length + ' 个直属任务')}
                </p>
                <div className="row r-bottom">
                  {v ? (
                    <span>
                      {v.formula} · {v.atoms} 原子 · V{v.number}
                    </span>
                  ) : t.status === 'active' ? (
                    <button onClick={() => dialog({ mode: 'task', target: t })}>
                      <PlusOutlined />
                      添加任务
                    </button>
                  ) : (
                    <span>{statusNames[t.status]}</span>
                  )}
                  <time>{time(t.updated)}</time>
                </div>
              </article>
            );
          })}
        </div>
      )}
    </>
  );
}

function Manager({ examples }: { examples: React.ReactNode }) {
  const [servers, setServers] = useState<Server[]>([]),
    [spaces, setSpaces] = useState<Space[]>([]);
  const [space] = useState(() => query.get('space') || localStorage.getItem(workspaceKey) || 'offline');
  const [loaded, ready] = useState(false),
    [settings, configure] = useState(query.has('connect') && !node),
    [native, picker] = useState(false);
  const [data, setData] = useState<Result>(),
    [error, fail] = useState(''),
    [busy, wait] = useState(false);
  const [dialog, edit] = useState<Dialog>(),
    [folder, selectFolder] = useState('');
  const [choosing, choose] = useState(false);
  const server = spaces.find((s) => s.id === space);
  const profile = servers.find((p) => p.id === server?.server_id);
  const current = data?.records.find((t) => t.id === node);
  const serial = useRef(0);
  const { message } = AntApp.useApp();
  const changeSpace = (id: string) => {
    localStorage.setItem(workspaceKey, id);
    location.assign('/?space=' + id);
  };
  const activeItem = useRef(current);
  activeItem.current = current;
  const load = async () => {
    const request = ++serial.current;
    wait(true);
    fail('');
    try {
      const result = await api('/studio/' + space, { action: 'list' });
      if (request !== serial.current) return;
      const open = activeItem.current;
      if (open && result.records.find((t: Item) => t.id === open.id)?.revision !== open.revision) {
        message.warning('其他窗口已更新当前任务。请核对编辑内容后再刷新页面。');
        return;
      }
      setData(result);
    } catch (e) {
      if (request === serial.current) fail(errorText(e));
    } finally {
      if (request === serial.current) wait(false);
    }
  };
  useEffect(() => {
    Promise.all([api('/projects'), api('/servers'), api('/health')])
      .then(([p, s, h]: [Space[], Server[], any]) => {
        if (h.studio_version !== '0.2.21') {
          fail(
            '此窗口仍在使用旧版服务。请保留有未保存修改的任务页，使用「启动 SurfaceKit.command」打开新版。',
          );
          return;
        }
        setSpaces(p.filter((v) => v.server_id && s.some((a) => a.id === v.server_id)));
        setServers(s);
        picker(h.native_key_picker);
        ready(true);
      })
      .catch((e) => fail(errorText(e)));
  }, []);
  useEffect(() => {
    if (!loaded) return;
    if (space !== 'offline' && !server) {
      fail('此电脑尚未登记该工作目录，请连接相同的服务器并选择原目录。');
      return;
    }
    void load();
    const changed = (e: StorageEvent) => {
      if (e.key === 'surfacekit.tree.' + space) void load();
    };
    window.addEventListener('storage', changed);
    return () => window.removeEventListener('storage', changed);
  }, [loaded, space]);
  const notify = () => localStorage.setItem('surfacekit.tree.' + space, crypto.randomUUID());
  const save: Save = async (values, target) => {
    const { action, ...fields } = values;
    if (action === 'material') {
      const created = await api('/studio/' + space + '/materials', {
        ...fields,
        action: 'create',
        target: target?.id,
        expected: target?.revision,
      });
      notify();
      void load();
      return { ...data!, changed: created.changed };
    }
    const updated: Result = await api('/studio/' + space + (fields.offline_task ? '/from-draft' : ''), {
      ...fields,
      ...(fields.offline_task ? {} : { action }),
      target: target?.id,
      expected: target?.revision,
    });
    serial.current++;
    wait(false);
    setData(updated);
    fail('');
    notify();
    return updated;
  };
  const bind = async () => {
    if (!folder || !server) return;
    try {
      const known = spaces.find((s) => s.root === folder && s.server_id === server.server_id);
      const selected =
        known ||
        (await api('/projects', {
          root: folder,
          name: folder.split('/').pop() || folder,
          server_id: server.server_id,
        }));
      changeSpace(selected.id);
    } catch (e) {
      message.error(errorText(e));
    }
  };
  const controls = (
    <div className="actions">
      <button className="btn" onClick={() => configure(true)}>
        <CloudServerOutlined />
        服务器
      </button>
      <a className="btn" href={'/?classic&space=' + space}>
        经典版 <ExportOutlined />
      </a>
    </div>
  );
  const alerts = error && (
    <Alert
      type="error"
      showIcon
      message={error}
      description={
        space !== 'offline' ? '未切换到本机，也未更改服务器数据。请检查连接或更新远程工作模块。' : undefined
      }
      action={
        loaded && (
          <button className="btn" onClick={() => void load()}>
            重试
          </button>
        )
      }
    />
  );
  return (
    <>
      {node && current && latest(current) ? (
        <Task
          item={current}
          spaces={spaces.map((s) => ({
            ...s,
            label: (servers.find((v) => v.id === s.server_id)?.name || s.name) + ' · ' + s.root,
          }))}
          space={space}
          records={data!.records}
          root={data!.root}
          save={save}
          dialog={edit}
          onBranches={(items) => {
            serial.current++;
            wait(false);
            setData((old) => old && { ...old, records: [...old.records, ...items] });
            notify();
          }}
          onSaved={(r) => {
            serial.current++;
            wait(false);
            setData((old) => old && { ...old, records: old.records.map((t) => (t.id === r.id ? r : t)) });
            notify();
            message.success('已保存 V' + r.versions.length);
          }}
        />
      ) : (
        <div className="home research-home">
          <header>
            <div className="wrap row">
              <Brand />
              <nav>
                <a className="current" href="/">
                  <FolderOpenOutlined />
                  研究项目
                </a>
                <a href={'/?structures=1&space=' + space} target="_blank" rel="noopener">
                  <ExperimentOutlined />
                  结构工作台
                </a>
                <a href={'/?materials=1&space=' + space} target="_blank" rel="noopener">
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
                <a href={'/?classic=01&space=' + space}>
                  <SettingOutlined />
                  配置
                </a>
              </nav>
              {controls}
            </div>
          </header>
          <main className="wrap">
            <div className="row storage-bar">
              <div className="actions">
                <span className="store-mode">
                  {space === 'offline' ? <LaptopOutlined /> : <CloudServerOutlined />}存储位置
                </span>
                <Select
                  style={{ width: 'min(375px,49vw)' }}
                  aria-label="存储位置"
                  value={space}
                  onChange={changeSpace}
                  options={[
                    ...spaces.map((s) => ({
                      value: s.id,
                      label: (servers.find((v) => v.id === s.server_id)?.name || '') + ' · ' + s.root,
                    })),
                    { value: 'offline', label: '本机 · 离线草稿' },
                  ]}
                />
                <button className="icon" title="刷新项目" onClick={() => void load()} disabled={busy}>
                  <ReloadOutlined spin={busy} />
                </button>
              </div>
              {server && (
                <button
                  className="btn"
                  onClick={() => {
                    selectFolder(server.root);
                    choose(true);
                  }}
                >
                  选择服务器目录
                </button>
              )}
            </div>
            {server && (
              <div className="where">
                {profile?.username}@{profile?.host}　{server.root}
              </div>
            )}
            {alerts}
            {node ? (
              <div className="center">
                {!busy && loaded && !error && '找不到该任务'}
                <a href="/">返回首页</a>
              </div>
            ) : (
              <>
                {data && !error ? (
                  <Board records={data.records} space={space} dialog={edit} save={save} />
                ) : (
                  !error && <Spin />
                )}
                <details className="examples" open={!!data && !data.records.length && space === 'offline'}>
                  <summary>示例预览与旧版本机任务</summary>
                  {examples}
                </details>
                <footer>
                  SurfaceKit 0.2.21
                  <a href={'/?analysis=phase&space=' + space} target="_blank" rel="noopener">
                    表面热力学 ↗
                  </a>
                </footer>
              </>
            )}
          </main>
        </div>
      )}
      {settings && (
        <ServerSettings
          open
          onClose={() => configure(false)}
          servers={servers}
          onChange={setServers}
          nativeKeyPicker={native}
          project={server}
          onStarted={(r) => changeSpace(r.project.id)}
        />
      )}
      {choosing && server && (
        <Modal
          title="选择研究工作目录"
          open
          onCancel={() => choose(false)}
          onOk={bind}
          okText="使用此目录"
          cancelText="取消"
        >
          <p>已有课题会自动显示。新课题将保存在当前账号的所选目录内。</p>
          <RemoteDirectoryPicker serverId={server.server_id} value={folder} onChange={selectFolder} />
          <p>{folder}</p>
        </Modal>
      )}
      {dialog && data && (
        <EditDialog
          spec={dialog}
          space={space}
          projects={data.records.filter((t) => !t.parent && t.status === 'active')}
          close={() => edit(undefined)}
          save={save}
        />
      )}
    </>
  );
}
export default function Research({ children }: { children: React.ReactNode }) {
  return (
    <ConfigProvider locale={zhCN} theme={{ token: { colorPrimary: '#087f76', borderRadius: 8 } }}>
      <AntApp>
        {query.has('structures') || query.has('materials') || query.has('jobs') || query.has('analysis') ? (
          <Suspense
            fallback={
              <div className="center">
                <Spin />
              </div>
            }
          >
            {query.has('structures') ? (
              <StructureDesk />
            ) : query.has('materials') ? (
              <Materials />
            ) : query.has('analysis') ? (
              <AnalysisCenter />
            ) : (
              <JobCenter />
            )}
          </Suspense>
        ) : (
          <Manager examples={children} />
        )}
      </AntApp>
    </ConfigProvider>
  );
}
