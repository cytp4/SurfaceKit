import { useEffect, useState } from 'react';
import { Alert, Modal, Spin } from 'antd';
import {
  ApartmentOutlined,
  ArrowRightOutlined,
  CloudServerOutlined,
  ExportOutlined,
  ReloadOutlined,
} from '@ant-design/icons';
import { api } from '../api';
import type { Item, Space } from './Research';
import type { BulkStart } from './Bulk';
import type { Tool } from './SurfaceLab';
import { versionName } from './Parameters';
import { Entry, titles } from './analysisData';
import './studyFlow.css';

export type FlowAction =
  | { start: BulkStart; group: number; run?: string }
  | { tool: Tool }
  | 'parameters'
  | 'patterns'
  | 'transfer';
export function analysisLink(space: string, task: string, version: number, run?: string, phase = false) {
  return (
    '/?' +
    new URLSearchParams({
      space,
      task,
      version: String(version),
      analysis: phase ? 'phase' : '1',
      ...(run ? { run, point: '0' } : {}),
    })
  );
}
const states: Record<string, string> = {
  running: '运行中',
  pending: '排队中',
  suspended: '挂起',
  stopping: '终止待确认',
  failed: '异常退出',
  alert: '需关注',
  unknown: '待核对',
  missing: '目录缺失',
  ready: '待提交',
  simulation: '模拟回执',
  ended: '调度结束',
  output: '有输出',
};
const explain = (e: unknown) => (e instanceof Error ? e.message : String(e));

export function StudyFlow({
  space,
  item,
  dirty,
  go,
  close,
}: {
  space: string;
  item: Item;
  dirty: boolean;
  go: (action: FlowAction) => void;
  close: () => void;
}) {
  const v = item.versions.at(-1)!;
  const [rows, setRows] = useState<Entry[]>([]);
  const [busy, load] = useState(false),
    [problem, fail] = useState(''),
    [refresh, bump] = useState(0);
  const offline = space === 'offline';
  const inactive = item.status !== 'active';
  const kind =
    v.model_kind ??
    (v.template === 'pag111'
      ? 'adsorption'
      : v.template === 'ag111' || v.sample === 'slab'
        ? 'surface'
        : v.template === 'p4'
          ? 'cluster'
          : undefined);
  const focus = kind === 'adsorption' ? 3 : kind === 'surface' ? 2 : kind === 'cluster' ? 5 : 1;
  const [stage, choose] = useState(focus);
  useEffect(() => {
    if (offline) return;
    let live = true;
    fail('');
    load(true);
    setRows([]);
    api('/studio/' + space + '/analysis', { action: 'catalog', task_filter: item.id })
      .then((data) => {
        if (!live) return;
        setRows(data.rows.filter((r: Entry) => r.key.task === item.id));
        fail([data.warning, data.errors?.length ? '部分计算记录无法读取' : ''].filter(Boolean).join(' · '));
      })
      .catch((e) => {
        if (live) fail(explain(e));
      })
      .finally(() => {
        if (live) load(false);
      });
    return () => {
      live = false;
    };
  }, [space, item.id, refresh]);
  const groups = new Map<string, Entry[]>();
  for (const row of rows) groups.set(row.key.run, [...(groups.get(row.key.run) || []), row]);
  const actions: Record<number, [string, FlowAction][]> = {
    1: [
      ['ENCUT 收敛', { group: 1, start: 'encut' }],
      ['KPOINTS 收敛', { group: 1, start: 'kpoints' }],
      ['体相弛豫', { group: 1, start: 'relax' }],
      ['静态参考能', { group: 1, start: 'static' }],
      ['层数收敛', { tool: 'layers' }],
      ['晶面切割', { tool: 'slab' }],
    ],
    2: [
      ['真空收敛', { tool: 'vacuum' }],
      ['表面弛豫', { group: 2, start: 'default' }],
      ['清洁表面静态能', { group: 2, start: 'surface' }],
      ['生成吸附位点', { tool: 'sites' }],
      ['多原子吸附', 'patterns'],
    ],
    3: [
      ['吸附弛豫', { group: 3, start: 'default' }],
      ['吸附静态能量', { group: 3, start: 'adsorption' }],
    ],
    5: [
      ['自由团簇建模', { tool: 'cluster' }],
      ['团簇弛豫', { group: 5, start: 'default' }],
      ['团簇放到表面', { tool: 'supported' }],
    ],
  };
  const hint: Record<number, string> = {
    1: '核对收敛参数，应用弛豫结果后计算并保存体相参考能，再从该版本切面。',
    2: '先应用弛豫结果并保存清洁表面静态能量，再从这个版本生成吸附分支。',
    3:
      v.event === 'adsorption_point'
        ? '已保存吸附静态能量。打开关联表面相图，核对清洁表面、同源构型和元素参考。'
        : '先应用弛豫后的 CONTCAR，再计算并保存吸附静态能量。相图会按版本来源查找清洁表面。',
    5: '从自由团簇保存弛豫结果。要研究负载，请在表面任务选择已保存的团簇版本。',
  };
  return (
    <Modal open title="研究流程" footer={null} width={760} onCancel={close}>
      <div className="sf-flow">
        <div className="sf-head">
          <div>
            <b>
              {item.name} · V{v.number}　{v.formula}
            </b>
            <p>
              {offline ? '本机离线草稿' : '服务器工作目录'} · {versionName(v)}
              {v.template || v.sample ? ' · 示例结构来源' : ''}
            </p>
          </div>
          <button className="btn" disabled={dirty || inactive} onClick={() => go('parameters')}>
            核对计算参数
          </button>
        </div>
        <div className="sf-values">
          <span>
            ENCUT　{v.settings?.values.encut ? v.settings.values.encut + ' eV' : '待读取'}{' '}
            {v.settings?.locks.includes('encut') ? '· 锁定' : v.settings?.auto ? '· 自动' : ''}
          </span>
          {v.reference && (
            <span>
              体相来源　{v.reference.formula} · {v.reference.per_atom.toFixed(5)} eV/atom
            </span>
          )}
          {v.surface_point && <span>表面静态 E₀　{v.surface_point.energy.toFixed(5)} eV</span>}
          {v.calculation && !v.surface_point && <span>本次 E₀　{v.calculation.energy.toFixed(5)} eV</span>}
        </div>
        {dirty && (
          <Alert type="warning" message="当前编辑尚未保存。请先保存为新版本，再继续计算或转入服务器。" />
        )}
        {offline && (
          <div className="sf-note">
            <p>离线可建模和预览输入。转入服务器后可提交计算、追踪作业和分析本任务的结果。</p>
            <button className="btn primary" disabled={dirty || inactive} onClick={() => go('transfer')}>
              <CloudServerOutlined />
              转到服务器
            </button>
          </div>
        )}
        <div className="sf-tabs">
          {[
            [1, '体相'],
            [2, '表面'],
            [3, '吸附'],
            [5, '团簇'],
          ].map(([n, label]) => (
            <button key={n} aria-pressed={stage === n} onClick={() => choose(+n)}>
              {label}
              {n === focus && kind ? ' · 当前' : ''}
            </button>
          ))}
        </div>
        <p>{hint[stage]}</p>
        <div className="sf-actions">
          {actions[stage].map(([label, a]) => (
            <button key={label} className="btn" disabled={dirty || inactive} onClick={() => go(a)}>
              {label}
              <ArrowRightOutlined />
            </button>
          ))}
        </div>
        {!offline && (
          <>
            <div className="sf-head">
              <b>本任务的计算</b>
              <button className="btn" onClick={() => bump(refresh + 1)} disabled={busy}>
                <ReloadOutlined />
                刷新
              </button>
            </div>
            {problem && <Alert type="warning" message={problem} />}
            {busy ? (
              <Spin />
            ) : (
              <div className="sf-runs">
                {Array.from(groups, ([run, batch]) => {
                  const r = batch[0];
                  const statesSeen = Array.from(new Set(batch.map((a) => states[a.state] ?? a.state)));
                  return (
                    <div key={run}>
                      <div>
                        <b>
                          V{r.version} · {r.formula} · {titles[r.kind || r.scan] || r.profile}
                        </b>
                        <p>
                          {batch.length > 1
                            ? batch.length + ' 个测试点'
                            : r.job_id
                              ? 'LSF ' + r.job_id
                              : run.slice(0, 8)}{' '}
                          · {statesSeen.join(' / ')}
                        </p>
                      </div>
                      <button onClick={() => go({ start: 'history', group: stage, run })}>核对结果</button>
                      <a href={analysisLink(space, item.id, r.version, run)} target="_blank" rel="noopener">
                        分析 ↗
                      </a>
                    </div>
                  );
                })}
                {!rows.length && !problem && (
                  <p>还没有计算记录。可从上方选择下一步，预览后再决定是否生成文件。</p>
                )}
              </div>
            )}
            <div className="sf-actions">
              <a
                className="btn"
                href={'/?jobs=1&space=' + space + '&task=' + item.id}
                target="_blank"
                rel="noopener"
              >
                本任务作业 <ExportOutlined />
              </a>
              <a
                className="btn"
                href={analysisLink(space, item.id, v.number, undefined, true)}
                target="_blank"
                rel="noopener"
              >
                关联表面相图 <ExportOutlined />
              </a>
            </div>
            <p>作业状态仅供定位。核对收敛和结果后，手动保存为新版本。提交计算需要单独确认。</p>
          </>
        )}
      </div>
    </Modal>
  );
}

export function Transfer({
  item,
  spaces,
  close,
  dirty,
}: {
  item: Item;
  spaces: (Space & { label: string })[];
  close: () => void;
  dirty: boolean;
}) {
  const version = item.versions.at(-1)!;
  const [target, pick] = useState('');
  const [projects, store] = useState<Item[]>([]);
  const [targets, setTargets] = useState(spaces);
  const [project, select] = useState(''),
    [name, rename] = useState(item.name);
  const [busy, load] = useState(false),
    [saving, save] = useState(false),
    [error, fail] = useState('');
  const [newName, setNewName] = useState('');
  const [link, created] = useState('');
  const selected = projects.find((p) => p.id === project);
  useEffect(() => {
    if (targets.length) return;
    let live = true;
    const reload = () =>
      Promise.all([api('/projects'), api('/servers')])
        .then(([all, servers]: [Space[], { id: string; name: string }[]]) => {
          if (live)
            setTargets(
              all.flatMap((p) => {
                const host = servers.find((s) => s.id === p.server_id);
                return host ? [{ ...p, label: host.name + ' · ' + p.root }] : [];
              }),
            );
        })
        .catch((e) => {
          if (live) fail(explain(e));
        });
    void reload();
    window.addEventListener('focus', reload);
    return () => {
      live = false;
      window.removeEventListener('focus', reload);
    };
  }, [targets.length]);
  useEffect(() => {
    if (!target) return;
    let live = true;
    load(true);
    fail('');
    api('/studio/' + target, { action: 'list' })
      .then((data) => {
        if (live) store(data.records.filter((p: Item) => p.status === 'active' && !p.parent));
      })
      .catch((e) => {
        if (live) fail(explain(e));
      })
      .finally(() => {
        if (live) load(false);
      });
    return () => {
      live = false;
    };
  }, [target]);
  const submit = async () => {
    if (
      !target ||
      !name.trim() ||
      busy ||
      saving ||
      dirty ||
      (!selected && !newName.trim()) ||
      item.status !== 'active' ||
      link
    )
      return;
    const popup = window.open('about:blank', '_blank');
    if (popup) {
      popup.opener = null;
      popup.document.body.textContent = '正在核对结构并创建服务器任务…';
    }
    fail('');
    save(true);
    try {
      const result = await api('/studio/' + target + '/from-draft', {
        offline_task: item.id,
        version: version.number,
        name: name.trim(),
        note: item.note,
        ...(selected
          ? { target: selected.id, expected: selected.revision }
          : { project_name: newName.trim() }),
      });
      const url = '/?' + new URLSearchParams({ space: target, node: result.changed, flow: '1' });
      created(url);
      if (popup && !popup.closed) popup.location.replace(url);
      localStorage.setItem('surfacekit.tree.' + target, crypto.randomUUID());
    } catch (e) {
      popup?.close();
      fail(explain(e));
    } finally {
      save(false);
    }
  };
  return (
    <Modal
      open
      title="转到服务器"
      width={530}
      onCancel={() => !saving && close()}
      footer={null}
      maskClosable={!saving}
    >
      <div className="sf-flow">
        <div className="sf-head">
          <b>
            <ApartmentOutlined /> {item.name} · V{version.number} · {version.formula}
          </b>
        </div>
        {link ? (
          <a className="btn primary" href={link} target="_blank" rel="noopener">
            已转入 · 打开服务器任务 ↗
          </a>
        ) : (
          <>
            <p>
              仅复制这个已保存版本的结构、计算设置和建模方案。原任务保留，服务器将重新核对赝势和自动
              ENCUT。此操作不提交作业。
            </p>
            {dirty && <Alert type="warning" message="请先保存编辑器中的结构。" />}
            {!targets.length ? (
              <a className="btn" target="_blank" rel="noopener" href="/?space=offline&connect=1">
                登记服务器工作目录 ↗
              </a>
            ) : (
              <>
                <label>
                  服务器工作目录
                  <select
                    disabled={busy || saving}
                    value={target}
                    onChange={(e) => {
                      pick(e.target.value);
                      select('');
                      store([]);
                      fail('');
                    }}
                  >
                    <option value="">请选择工作目录</option>
                    {targets.map((s) => (
                      <option key={s.id} value={s.id}>
                        {s.label}
                      </option>
                    ))}
                  </select>
                </label>
                {busy ? (
                  <Spin />
                ) : (
                  target && (
                    <>
                      <label>
                        所属课题
                        <select value={project} onChange={(e) => select(e.target.value)} disabled={saving}>
                          <option value="">新建课题</option>
                          {projects.map((p) => (
                            <option key={p.id} value={p.id}>
                              {p.name}
                            </option>
                          ))}
                        </select>
                      </label>
                      {!project && (
                        <label>
                          新课题名称
                          <input
                            disabled={saving}
                            maxLength={100}
                            value={newName}
                            onChange={(e) => setNewName(e.target.value)}
                          />
                        </label>
                      )}
                      <label>
                        服务器任务名称
                        <input
                          disabled={saving}
                          maxLength={100}
                          value={name}
                          onChange={(e) => rename(e.target.value)}
                        />
                      </label>
                      <button
                        className="btn primary"
                        disabled={saving || dirty || !name.trim() || (!selected && !newName.trim())}
                        onClick={submit}
                      >
                        {saving ? '转入中…' : '创建并打开服务器任务'}
                      </button>
                    </>
                  )
                )}
              </>
            )}
            {error && <Alert type="error" message={error} />}
          </>
        )}
      </div>
    </Modal>
  );
}
