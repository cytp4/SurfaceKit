import { useEffect, useState } from 'react';
import { Alert, Spin } from 'antd';
import {
  BarChartOutlined,
  CloudServerOutlined,
  DownloadOutlined,
  ExperimentOutlined,
  ExportOutlined,
  FolderOpenOutlined,
  LineChartOutlined,
  ReloadOutlined,
  SearchOutlined,
} from '@ant-design/icons';
import { api } from '../api';
import { Brand } from './Shared';
import type { Space } from './Research';
import type { Server } from '../ServerSettings';
import { AnalysisChart } from './AnalysisChart';
import { PhaseDiagram } from './PhaseDiagram';
import {
  Entry,
  Report,
  Result,
  csv,
  fmt,
  name,
  point,
  recordUrl,
  relative,
  save,
  titles,
  unitOf,
  valid,
} from './analysisData';
import './analysisCenter.css';

const params = new URLSearchParams(location.search);
const token = (row: Entry | Result) => row.key.token;
const type = (r: Entry) => r.kind || r.scan;
const comparable = (r: Entry) => ['single', 'sites', 'patterns'].includes(type(r));
const batch = (r: Entry) => r.scan !== 'single';
const states: Record<string, string> = {
  simulation: '模拟',
  running: '运行中',
  pending: '排队',
  ready: '待计算',
  ended: '调度结束',
  output: '有输出',
  failed: '异常退出',
  alert: '需关注',
  missing: '缺失',
  unknown: '待核对',
  suspended: '挂起',
  stopping: '终止待确认',
};
const message = (e: unknown) => (e instanceof Error ? e.message : String(e));
type Mode = 'compare' | 'scan';
function initial(rows: Entry[], mode: Mode, seed?: Entry) {
  const candidates = rows.filter(mode === 'compare' ? comparable : batch);
  const start =
    (seed && candidates.includes(seed) ? seed : null) ??
    candidates.find((r) => ['ended', 'output'].includes(r.state)) ??
    candidates[0];
  if (!start) return [];
  if (mode === 'scan')
    return candidates.filter((r) => r.key.run === start.key.run).sort((a, b) => a.key.index - b.key.index);
  return [
    start,
    ...candidates.filter(
      (r) =>
        r !== start &&
        r.project_id === start.project_id &&
        r.formula === start.formula &&
        r.profile === start.profile &&
        ['ended', 'output'].includes(r.state),
    ),
  ].slice(0, 8);
}

function Panel({
  report,
  space,
  directory,
  run,
  highlight,
}: {
  report: Report;
  space: string;
  directory: string;
  run: (limit?: number) => void;
  highlight?: string;
}) {
  const { rows, kind, tolerance, fit, adsorption } = report;
  const pool = rows.filter(valid);
  const ranked = [...pool].sort((a, b) => a.energy - b.energy);
  const best = ranked[0];
  const relativeOk = best?.relative != null;
  const [zero, choose] = useState('');
  const [selected, select] = useState(highlight || '');
  const [metric, change] = useState<Parameters<typeof AnalysisChart>[0]['metric']>(
    relativeOk ? 'relative' : tolerance && pool.some((r) => r.delta != null) ? 'delta' : 'energy',
  );
  const [atom, setAtom] = useState(false);
  const [limit, adjust] = useState(String(tolerance ?? 10));
  const focus = rows.find((r) => token(r) === selected) || best || rows[0];
  const ref = relativeOk ? (pool.find((r) => token(r) === zero) ?? best) : undefined;
  const notes = [report.warning, ...(report.notes || [])].filter(Boolean);
  const hasGamma = rows.some((r) => r.gamma != null);
  const title = kind === 'compare' ? '构型能量对比' : titles[kind];
  const feedback = report.converged
    ? '建议 ' +
      point(report.recommended) +
      (kind === 'encut' ? ' eV' : kind === 'vacuum' ? ' Å' : kind === 'layers' ? ' 层' : '')
    : report.complete === false
      ? '数据不完整'
      : kind === 'layers' && !report.bulk
        ? '缺少体相参考'
        : '未达到标准';
  return (
    <>
      <section className="ac-card ac-main">
        <div className="ac-line">
          <div>
            <h2>{title}</h2>
            <p>
              {kind === 'compare'
                ? '按首个通过核验的算例检查可比性'
                : rows[0].task + ' · V' + rows[0].version}{' '}
              · {pool.length} / {rows.length} 个有效点
            </p>
          </div>
          <button
            className="btn"
            onClick={() =>
              save(
                csv(report, directory, ref),
                (report.demo ? '示例-' : '') + titles[kind] + '.csv',
                'text/csv;charset=utf-8',
              )
            }
          >
            <DownloadOutlined />
            导出 CSV
          </button>
        </div>
        {notes.map((v, i) => (
          <Alert type="warning" key={i} message={v} />
        ))}
        {pool.length < rows.length && (
          <p className="ac-warning">
            {rows.length - pool.length} 条记录未参与绘图与计算，请在明细中核对原因。
          </p>
        )}
        {tolerance != null ? (
          <div className="ac-limits">
            <strong>{feedback}</strong>
            <span>
              判据为末尾连续两次变化 ≤ {tolerance} {unitOf(kind)}
            </span>
            <div className="ac-ref">
              <label>
                阈值{' '}
                <input
                  type="number"
                  min={0}
                  step="any"
                  aria-label="分析阈值"
                  value={limit}
                  onChange={(e) => adjust(e.target.value)}
                />
              </label>
              {[1, 10].map((n) => (
                <button className="btn" key={n} onClick={() => run(n)}>
                  {n === 1 ? '精确 1' : '宽松 10'}
                </button>
              ))}
              <button
                className="btn primary"
                disabled={!(Number(limit) > 0 && Number(limit) <= 1e6)}
                onClick={() => run(Number(limit))}
              >
                重新判断
              </button>
              <button onClick={() => run()}>原设置 {report.default_tolerance}</button>
            </div>
          </div>
        ) : fit ? (
          <div className="ac-stats">
            {fit.message ? (
              <p>{fit.message}</p>
            ) : (
              <>
                <div>
                  平衡体积<strong>{fmt(fit.v0, 3)} Å³</strong>
                </div>
                <div>
                  体模量<strong>{fmt(fit.b0, 2)} GPa</strong>
                </div>
                <div>
                  拟合误差<strong>{fmt(fit.rmse, 4)} meV/atom</strong>
                </div>
              </>
            )}
          </div>
        ) : (
          best && (
            <div className="ac-stats">
              <div>
                有效点中最低能量<strong title={name(best, kind)}>{name(best, kind)}</strong>
              </div>
              <div>
                最低 E₀<strong>{fmt(best.energy, 6)} eV</strong>
              </div>
              <div>
                与次低值之差
                <strong>
                  {ranked[1] ? fmt((ranked[1].energy - best.energy) * 1000, 3) + ' meV' : '—'}
                </strong>
              </div>
            </div>
          )
        )}
        {adsorption && (
          <p className="ac-warning">
            吸附能 = E₀ − 清洁表面能 ({adsorption.clean} eV) − 参考能 ({adsorption.chemical} eV) ·{' '}
            {adsorption.source} · {adsorption.path}
          </p>
        )}
        {report.bulk && (
          <p>
            体相参考 {report.bulk.per_atom} eV/atom · {report.bulk.run}
          </p>
        )}
        <AnalysisChart
          {...{ report, reference: ref, choose, metric, change, focus, atom, setAtom }}
          select={(r) => select(token(r))}
        />
        <p className="ac-help">
          {metric === 'history'
            ? '仅展示输出尾部可读取的最近 80 个离子步。'
            : metric === 'relative'
              ? '相对能 = 当前构型 E₀ − 所选基准 E₀。按能量从低到高排列。'
              : tolerance
                ? '调整阈值仅影响本页判断，保留原始参数。缺失点不会跨点比较。'
                : '点击数据点或表格行查看来源。'}
        </p>
      </section>
      <section className="ac-card ac-table">
        <div className="ac-line">
          <h2>数据明细</h2>
          <span>点击行查看来源与参数</span>
        </div>
        <div className="ac-scroll">
          <table>
            <thead>
              <tr>
                <th>#</th>
                <th>{kind === 'compare' ? '任务与版本' : '测试点'}</th>
                <th>E₀ (eV)</th>
                <th>eV/atom</th>
                {ref && <th>相对能 ({atom ? 'meV/atom' : 'meV'})</th>}
                {tolerance && <th>相邻变化 ({unitOf(kind)})</th>}
                {hasGamma && <th>表面能 (J/m²)</th>}
                {adsorption && <th>吸附能 (eV)</th>}
                {fit && <th>体积 (Å³)</th>}
                <th>核验</th>
              </tr>
            </thead>
            <tbody>
              {rows.map((r, i) => (
                <tr
                  key={token(r)}
                  className={focus === r ? 'ac-pick' : ''}
                  onClick={() => select(token(r))}
                >
                  <td>{i + 1}</td>
                  <td>
                    <button title={name(r, kind)}>{name(r, kind)}</button>
                    <small>
                      {r.formula} · V{r.version} {r.job_id && ' · ' + r.job_id}
                    </small>
                  </td>
                  <td>{fmt(r.energy, 7)}</td>
                  <td>{fmt(r.energy == null ? null : r.energy / r.atoms, 7)}</td>
                  {ref && <td>{fmt(relative(r, ref, atom), 4)}</td>}
                  {tolerance && (
                    <td>
                      {fmt(r.delta, 4)} {r.passed != null && (r.passed ? '✓' : '超限')}
                    </td>
                  )}
                  {hasGamma && <td>{fmt(r.gamma)}</td>}
                  {adsorption && <td>{fmt(r.adsorption, 6)}</td>}
                  {fit && <td>{fmt(r.volume, 4)}</td>}
                  <td>
                    <span className={r.reason ? 'ac-bad' : 'ac-good'}>
                      {r.reason || (report.demo ? '示例' : r.warning ? '文件核验' : '通过')}
                    </span>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <div className="ac-origin">
          <div className="ac-line">
            <h3>
              {name(focus, kind)} · V{focus.version}
            </h3>
            {!report.demo && (
              <a href={recordUrl(space, focus.key)} target="_blank" rel="noopener">
                查看计算记录 <ExportOutlined />
              </a>
            )}
          </div>
          <p>
            {focus.profile} · {focus.atoms} 个原子 · ENCUT {focus.encut || '—'} eV · K 点{' '}
            {point(focus.mesh)} · {focus.module}
          </p>
          <p>
            {[
              focus.reason,
              focus.warning,
              focus.energy_source,
              focus.convergence_source,
              focus.surface_note,
            ]
              .filter(Boolean)
              .join(' · ')}
          </p>
          <code>{focus.path}</code>
          <details>
            <summary>输入参数与结构来源</summary>
            <pre>
              {[
                focus.incar,
                focus.kpoints,
                focus.structure && '输入结构 SHA-256  ' + focus.structure,
                focus.result_structure && '结果结构 SHA-256  ' + focus.result_structure,
                focus.potcar && 'POTCAR SHA-256  ' + focus.potcar,
                focus.reference && '体相参考算例  ' + focus.reference,
              ]
                .filter(Boolean)
                .join('\n')}
            </pre>
          </details>
        </div>
      </section>
    </>
  );
}

function Workspace({ space, directory, refresh }: { space: string; directory: string; refresh: number }) {
  const [rows, setRows] = useState<Entry[]>([]),
    [mode, setMode] = useState<Mode>('compare'),
    [selection, setSelection] = useState<Entry[]>([]);
  const [project, setProject] = useState(''),
    [search, find] = useState(''),
    [only, taskFilter] = useState('');
  const [catalog, setCatalog] = useState(''),
    [busy, load] = useState(true),
    [error, fail] = useState(''),
    [report, show] = useState<Report>(),
    [reading, read] = useState(false);
  const [request, send] = useState<{ mode: Mode; selection: Entry[]; tolerance?: number }>();
  const path = '/studio/' + space + '/analysis';
  const deep = space === params.get('space') && space !== 'offline';
  const highlight = deep
    ? rows.find((r) => r.key.run === params.get('run') && r.key.index === Number(params.get('point')))
    : undefined;
  function run(action: Mode, items: Entry[], tolerance?: number) {
    setMode(action);
    setSelection(items);
    show(undefined);
    fail('');
    read(!!items.length);
    send(items.length ? { mode: action, selection: items, tolerance } : undefined);
  }
  useEffect(() => {
    let active = true;
    load(true);
    const previous = selection;
    const priorMode = mode;
    const limit = request?.tolerance;
    setRows([]);
    run(mode, []);
    setCatalog('');
    api(path, { action: 'catalog' })
      .then((data) => {
        if (!active) return;
        const all: Entry[] = data.rows;
        setRows(all);
        if (previous.length) {
          const restored = previous.flatMap((r) =>
            all.filter(
              (a) => a.key.task === r.key.task && a.key.run === r.key.run && a.key.index === r.key.index,
            ),
          );
          const missing = restored.length !== previous.length;
          setCatalog(
            [
              data.warning,
              data.errors?.length ? '部分算例无法读取' : '',
              missing ? '原选择中有算例缺失，请重新核对。' : '',
            ]
              .filter(Boolean)
              .join(' · '),
          );
          run(priorMode, missing && priorMode === 'scan' ? [] : restored, limit);
          return;
        }
        const task = deep ? params.get('task') || '' : '';
        const target = deep ? params.get('run') : null;
        const seed = target
          ? all.find((r) => r.key.run === target && r.key.index === Number(params.get('point')))
          : undefined;
        const filtered = task ? all.filter((r) => r.key.task === task) : all;
        const action: Mode = seed
          ? batch(seed)
            ? 'scan'
            : 'compare'
          : filtered.some(comparable)
            ? 'compare'
            : 'scan';
        taskFilter(task);
        setProject('');
        find('');
        setCatalog(
          [
            data.warning,
            data.errors?.length ? data.errors.length + ' 条记录不可读' : '',
            target && !seed ? '找不到指定算例，请重新选择。' : '',
          ]
            .filter(Boolean)
            .join(' · '),
        );
        run(action, target && !seed ? [] : initial(filtered, action, seed));
      })
      .catch((e) => {
        if (active) fail(message(e));
      })
      .finally(() => {
        if (active) load(false);
      });
    return () => {
      active = false;
    };
  }, [refresh, path]);
  useEffect(() => {
    if (!request) return;
    let active = true;
    const pending = setTimeout(
      () => {
        if (!active) return;
        api(path, {
          action: request.mode,
          tolerance: request.tolerance,
          selection: request.selection.map((r) => r.key),
        })
          .then((data) => {
            if (active) show(data);
          })
          .catch((e) => {
            if (active) fail(message(e));
          })
          .finally(() => {
            if (active) read(false);
          });
      },
      space === 'offline' ? 0 : 250,
    );
    return () => {
      active = false;
      clearTimeout(pending);
    };
  }, [request, path]);
  const focused = rows.filter(
    (r) => (!project || project === r.project_id) && (!only || r.key.task === only),
  );
  const filter = focused.filter((r) =>
    [r.task, r.formula, r.label, r.job_id, titles[type(r)], r.profile]
      .join(' ')
      .toLowerCase()
      .includes(search.trim().toLowerCase()),
  );
  const entries =
    mode === 'compare'
      ? filter.filter(comparable)
      : Array.from(new Map(filter.filter(batch).map((r) => [r.key.run, r])).values());
  const hidden = selection.filter((r) => !entries.includes(r)).length;
  return (
    <>
      {catalog && <Alert type="warning" message={catalog} />}
      <div className="ac-grid">
        <aside className="ac-card">
          <div className="ac-seg">
            {(['compare', 'scan'] as const).map((m) => (
              <button
                key={m}
                aria-pressed={mode === m}
                onClick={() => {
                  find('');
                  run(m, initial(focused, m));
                }}
              >
                {m === 'compare' ? <BarChartOutlined /> : <LineChartOutlined />}
                {m === 'compare' ? '构型对比' : '扫描分析'}
              </button>
            ))}
          </div>
          <select
            aria-label="筛选课题"
            value={project}
            onChange={(e) => {
              const p = e.target.value;
              setProject(p);
              taskFilter('');
              find('');
              run(
                mode,
                initial(
                  rows.filter((r) => !p || r.project_id === p),
                  mode,
                ),
              );
            }}
          >
            <option value="">全部课题</option>
            {Array.from(new Map(rows.map((r) => [r.project_id, r.project]))).map(([id, label]) => (
              <option key={id} value={id}>
                {label}
              </option>
            ))}
          </select>
          {only && (
            <button className="ac-clear" onClick={() => taskFilter('')}>
              仅当前任务 ×
            </button>
          )}
          <label className="ac-search">
            <SearchOutlined />
            <input
              aria-label="查找算例"
              placeholder="任务、体系或作业号"
              value={search}
              onChange={(e) => find(e.target.value)}
            />
          </label>
          <div className="ac-line">
            {mode === 'compare' ? (
              <>
                <span>
                  已选 {selection.length} / 24 {hidden > 0 && ' · 隐藏 ' + hidden}
                </span>
                <button onClick={() => run(mode, [])}>清空</button>
              </>
            ) : (
              <span>{entries.length} 组扫描 · 逐组分析</span>
            )}
          </div>
          <div className="ac-items">
            {entries.map((r) => {
              const on = mode === 'compare' ? selection.includes(r) : r.key.run === selection[0]?.key.run;
              const disabled = mode === 'compare' && !on && selection.length >= 24;
              return (
                <label key={token(r)} className={on ? 'ac-checked' : ''}>
                  <input
                    type={mode === 'compare' ? 'checkbox' : 'radio'}
                    checked={on}
                    disabled={disabled}
                    onChange={() =>
                      run(
                        mode,
                        mode === 'scan'
                          ? initial(rows, 'scan', r)
                          : on
                            ? selection.filter((t) => t !== r)
                            : [...selection, r],
                      )
                    }
                  />
                  <span>
                    <b>{mode === 'compare' ? r.label || r.task : titles[type(r)]}</b>
                    <small>{mode === 'compare' ? (r.label ? r.task : r.profile) : r.task}</small>
                    <small>
                      {r.formula} · V{r.version} ·{' '}
                      {mode === 'compare'
                        ? space === 'offline'
                          ? '示例'
                          : states[r.state] || r.state
                        : r.points + ' 个点'}
                      {r.job_id && mode === 'compare' ? ' · ' + r.job_id : ''}
                      {space !== 'offline' &&
                        (mode === 'scan' || !r.job_id) &&
                        ' · ' + r.key.run.slice(0, 7)}
                    </small>
                  </span>
                </label>
              );
            })}
            {!busy && !entries.length && (
              <p className="ac-empty">没有匹配的{mode === 'compare' ? '独立算例或吸附构型' : '扫描记录'}</p>
            )}
          </div>
          <p className="ac-help">
            {mode === 'compare'
              ? '可跨任务勾选。先选一个基准构型，再添加其他分支。'
              : '保留原始测试点顺序。可重新判断收敛，不改写原计算设置。'}
          </p>
        </aside>
        <div className="ac-output">
          {error && <Alert type="error" message={error} />}
          {busy || reading ? (
            <div className="ac-empty ac-card">
              <Spin />
              {busy ? '读取计算目录…' : '核对输入与输出…'}
            </div>
          ) : report ? (
            <Panel
              report={report}
              space={space}
              directory={directory}
              highlight={highlight?.key.token}
              run={(n) => run(mode, selection, n)}
            />
          ) : (
            !error && (
              <div className="ac-card ac-empty">
                <BarChartOutlined />
                {rows.length
                  ? '请从左侧选择算例或扫描。'
                  : '当前目录没有新版计算记录。生成算例后点击刷新。'}
              </div>
            )
          )}
        </div>
      </div>
    </>
  );
}
export default function AnalysisCenter() {
  const [space, pick] = useState(params.get('space') || 'offline');
  const [phase, switchView] = useState(params.get('analysis') === 'phase');
  const [both, keepBoth] = useState(false);
  const [phaseRefresh, bumpPhase] = useState(0);
  function view(isPhase: boolean) {
    if (isPhase === phase) return;
    keepBoth(true);
    switchView(isPhase);
    const url = new URL(location.href);
    url.searchParams.set('analysis', isPhase ? 'phase' : '1');
    history.replaceState(null, '', url);
  }
  const [dirs, register] = useState<{ id: string; title: string }[]>([]),
    [error, fail] = useState(''),
    [ready, start] = useState(false),
    [refresh, bump] = useState(0);
  useEffect(() => {
    document.title = '数据分析中心 · SurfaceKit';
    Promise.all([api('/servers'), api('/projects'), api('/health')])
      .then(([servers, projects, h]: [Server[], Space[], { studio_version: string }]) => {
        if (h.studio_version !== '0.2.21') throw Error('请用启动脚本打开新版工作台。');
        register(
          projects.flatMap((s) => {
            const server = servers.find((p) => p.id === s.server_id);
            return server ? [{ id: s.id, title: server.name + ' · ' + s.root }] : [];
          }),
        );
        start(true);
      })
      .catch((e) => fail(message(e)));
  }, []);
  const demo = space === 'offline';
  const directory = demo ? '离线示例' : dirs.find((d) => d.id === space)?.title;
  return (
    <div className="ac">
      <header>
        <div className="ac-shell">
          <Brand />
          <nav>
            <a href={'/?space=' + space}>
              <FolderOpenOutlined />
              研究项目
            </a>
            <a className="current" href={'/?analysis=1&space=' + space}>
              <BarChartOutlined />
              数据分析
            </a>
            <a href={'/?jobs=1&space=' + space} target="_blank" rel="noopener">
              <CloudServerOutlined />
              作业管理
            </a>
          </nav>
          <a className="btn" target="_blank" rel="noopener" href={'/?classic=09&space=' + space}>
            经典版分析 <ExportOutlined />
          </a>
        </div>
      </header>
      <main className="ac-shell">
        <div className="ac-line ac-title">
          <div>
            <h1>数据分析中心</h1>
            <p>对比任务与分支，追溯每一个计算结果。</p>
          </div>
          <div className="ac-ref">
            <select
              value={space}
              aria-label="工作目录"
              onChange={(e) => {
                const s = e.target.value;
                keepBoth(false);
                pick(s);
                history.replaceState(null, '', '/?analysis=' + (phase ? 'phase' : '1') + '&space=' + s);
              }}
            >
              <option value="offline">离线 · 示例数据</option>
              {dirs.map((d) => (
                <option key={d.id} value={d.id}>
                  {d.title}
                </option>
              ))}
            </select>
            <button
              className="btn"
              onClick={() => (phase ? bumpPhase(phaseRefresh + 1) : bump(refresh + 1))}
            >
              <ReloadOutlined />
              刷新
            </button>
          </div>
        </div>
        <div className="ac-seg ph-tabs">
          <button aria-pressed={!phase} onClick={() => view(false)}>
            <BarChartOutlined />
            构型与扫描
          </button>
          <button aria-pressed={phase} onClick={() => view(true)}>
            <LineChartOutlined />
            表面热力学
          </button>
        </div>
        {demo && (
          <div className="ac-demo">
            <ExperimentOutlined />
            <b>仅供演示</b>下方 P–Ag 结构名称与数值均为示例。选择服务器工作目录查看真实记录。
          </div>
        )}
        {error ? (
          <Alert type="error" message={error} />
        ) : ready ? (
          directory ? (
            <>
              <div hidden={phase}>
                {(!phase || both) && <Workspace key={space} {...{ space, refresh, directory }} />}
              </div>
              <div hidden={!phase}>
                {(phase || both) && (
                  <PhaseDiagram key={space} refresh={phaseRefresh} {...{ space, directory }} />
                )}
              </div>
            </>
          ) : (
            <Alert type="warning" message="工作目录未登记，请重新选择。" />
          )
        ) : (
          <Spin />
        )}
      </main>
    </div>
  );
}
