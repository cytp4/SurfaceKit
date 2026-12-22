import { useEffect, useRef, useState } from 'react';
import { createRoot } from 'react-dom/client';
import {
  ArrowRightOutlined,
  DeleteOutlined,
  ExperimentOutlined,
  ExportOutlined,
  FolderOpenOutlined,
  PlusOutlined,
  SearchOutlined,
  CloseOutlined,
  BranchesOutlined,
} from '@ant-design/icons';
import { api } from '../api';
import { Brand } from './Shared';
import Crystal from './Crystal';
import { createDraft, discard, drafts, Draft, ids, materials, Sample } from './model';
import Workspace from './Workspace';
import './studio.css';
import Research from './Research';

const query = new URLSearchParams(location.search);
function NewTask({
  initial,
  parent,
  close,
  refresh,
}: {
  initial: Sample;
  parent?: Draft;
  close: () => void;
  refresh: () => void;
}) {
  const [sample, select] = useState(initial);
  const [name, setName] = useState(parent ? parent.name + ' · 分支' : materials[initial].name + '研究');
  const ref = useRef<HTMLDialogElement>(null);
  const [error, setError] = useState('');
  useEffect(() => {
    ref.current?.showModal();
  }, []);
  return (
    <dialog ref={ref} onCancel={close}>
      <form
        onSubmit={(e) => {
          e.preventDefault();
          try {
            const task = createDraft(name, sample, parent?.id);
            if (parent || query.get('sample') === sample) {
              const view = localStorage.getItem('surfacekit.preview.view.' + (parent?.id || sample));
              if (view) localStorage.setItem('surfacekit.preview.view.' + task.id, view);
            }
            refresh();
            close();
            window.open('/?draft=' + task.id, '_blank', 'noopener');
          } catch {
            setError('浏览器存储不可用，请检查此网站的存储权限。');
          }
        }}
      >
        <div className="row">
          <h2>{parent ? '新建研究分支' : '新建研究任务'}</h2>
          <button className="icon" type="button" onClick={close} aria-label="关闭">
            <CloseOutlined />
          </button>
        </div>
        <label>
          任务名称
          <input autoFocus required maxLength={64} value={name} onChange={(e) => setName(e.target.value)} />
        </label>
        {parent ? (
          <p>从「{parent.name}」复制示例结构和显示设置，原任务保持不变。</p>
        ) : (
          <>
            <strong>选择初始结构</strong>
            <div className="options">
              {ids.map((id) => (
                <button
                  type="button"
                  key={id}
                  className={id === sample ? 'chosen' : ''}
                  onClick={() => {
                    select(id);
                    if (name === materials[sample].name + '研究') setName(materials[id].name + '研究');
                  }}
                >
                  <div className={'scene ' + id}>
                    <Crystal sample={id} small />
                  </div>
                  {materials[id].name}
                </button>
              ))}
            </div>
          </>
        )}
        <p>
          预览任务保存在当前浏览器，暂不连接计算服务器。
          {!parent && (
            <>
              {' '}
              自有结构请用<a href="/?classic=02">经典版导入</a>。
            </>
          )}
        </p>
        {error && <p role="alert">{error}</p>}
        <div className="actions">
          <button className="btn" type="button" onClick={close}>
            取消
          </button>
          <button className="btn primary" disabled={!name.trim()}>
            创建并打开 <ExportOutlined />
          </button>
        </div>
      </form>
    </dialog>
  );
}

function Home({
  items,
  refresh,
  create,
}: {
  items: Draft[];
  refresh: () => void;
  create: (id: Sample) => void;
}) {
  const [search, setSearch] = useState('');
  const shown = items.filter((d) => d.name.toLowerCase().includes(search.trim().toLowerCase()));
  return (
    <div className="old-preview">
      <button className="btn" onClick={() => create('slab')}>
        新建浏览器预览
      </button>
      <div className="section-title">
        <h2>示例结构</h2>
        <span>点击在新标签页中预览</span>
      </div>
      <div className="cards">
        {ids.map((id) => {
          const m = materials[id];
          return (
            <a className="sample" key={id} href={'/?sample=' + id} target="_blank" rel="noopener">
              <div className={'scene ' + id}>
                <Crystal sample={id} small />
                <span className="kind">{m.type}</span>
                <span className="count">{m.data.positions.length} 个原子</span>
              </div>
              <div className="row caption">
                <div>
                  <h3>{m.name}</h3>
                  <p>{m.source}</p>
                </div>
                <ArrowRightOutlined />
              </div>
            </a>
          );
        })}
      </div>
      <div className="row tasks-head">
        <div className="section-title">
          <h2>旧版本机任务</h2>
          <span className="number">{items.length}</span>
        </div>
        {items.length > 0 && (
          <label className="search">
            <SearchOutlined />
            <input
              type="search"
              placeholder="搜索任务"
              value={search}
              onChange={(e) => setSearch(e.target.value)}
            />
          </label>
        )}
      </div>
      <div className="tasks">
        {shown.length ? (
          shown.map((t) => (
            <div className="task" key={t.id}>
              <a href={'/?draft=' + t.id} target="_blank" rel="noopener">
                {t.parent ? <BranchesOutlined /> : <ExperimentOutlined />}
                <b>{t.name}</b>
                <span>{materials[t.sample].name}</span>
                <time>{new Date(t.created).toLocaleString('zh-CN', { hour12: false })} 创建</time>
                <ArrowRightOutlined />
              </a>
              <button
                className="icon"
                title="删除本机任务"
                onClick={() => {
                  if (confirm('删除本机任务「' + t.name + '」？独立分支会保留。')) {
                    discard(t);
                    refresh();
                  }
                }}
              >
                <DeleteOutlined />
              </button>
            </div>
          ))
        ) : (
          <div className="empty">
            <span className="folder">
              <FolderOpenOutlined />
            </span>
            <div>
              <h3>{items.length ? '没有匹配的任务' : '还没有本机任务'}</h3>
              <p>
                {items.length ? '请换一个关键词搜索。' : '新建任务后，可以在这里重新打开结构和上次的视图。'}
              </p>
            </div>
            {!items.length && (
              <button className="btn" onClick={() => create('slab')}>
                <PlusOutlined />
                创建任务
              </button>
            )}
          </div>
        )}
      </div>
    </div>
  );
}
function Studio() {
  const [items, setItems] = useState(drafts);
  const [modal, setModal] = useState<Sample | null>(null);
  const refresh = () => setItems(drafts());
  useEffect(() => {
    window.addEventListener('storage', refresh);
    return () => window.removeEventListener('storage', refresh);
  }, []);
  const task = items.find((t) => t.id === query.get('draft'));
  const sample = task?.sample || ids.find((id) => id === query.get('sample'));
  if (!sample && (query.has('draft') || query.has('sample')))
    return (
      <div className="center">
        <p>在当前浏览器中找不到此任务。</p>
        <a href="/">返回研究项目</a>
      </div>
    );
  return (
    <>
      {sample ? (
        <Workspace sample={sample} draft={task} items={items} create={() => setModal(sample)} />
      ) : (
        <Research>
          <Home items={items} refresh={refresh} create={setModal} />
        </Research>
      )}
      {modal && <NewTask initial={modal} parent={task} close={() => setModal(null)} refresh={refresh} />}
    </>
  );
}
function Session() {
  const [status, setStatus] = useState('loading'),
    [key, setKey] = useState('');
  const connect = async (token: string | null) => {
    try {
      if (token) await api('/session', { token });
      await api('/projects');
      setStatus('ok');
    } catch {
      setStatus('login');
    }
  };
  useEffect(() => {
    const token = new URLSearchParams(location.hash.slice(1)).get('token');
    if (token) history.replaceState(null, '', location.pathname + location.search);
    void connect(token);
  }, []);
  if (status === 'ok') return <Studio />;
  return (
    <div className="center">
      <Brand />
      {status === 'loading' ? (
        <p>正在连接工作台…</p>
      ) : (
        <form
          onSubmit={(e) => {
            e.preventDefault();
            void connect(key);
            setKey('');
          }}
        >
          <h2>连接本机工作台</h2>
          <p>请使用启动时打开的链接，或输入本次访问令牌。</p>
          <input
            required
            type="password"
            placeholder="本地访问令牌"
            value={key}
            onChange={(e) => setKey(e.target.value)}
          />
          <button className="btn primary">进入工作台</button>
        </form>
      )}
    </div>
  );
}
createRoot(document.getElementById('root')!).render(<Session />);
