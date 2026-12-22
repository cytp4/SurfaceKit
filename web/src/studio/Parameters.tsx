import { useState, useEffect } from 'react';
import { Alert, Modal, Spin } from 'antd';
import { LockOutlined, UnlockOutlined, ReloadOutlined } from '@ant-design/icons';
import { api } from '../api';
import './parameters.css';
import { Threshold, Limits, defaults } from './Threshold';

export const demos = {
  p4: 'P₄ 自由团簇 · 正四面体',
  ag_bulk: 'Ag 面心立方体相',
  ag111: 'Ag (111) 清洁表面',
  pag111: 'P / Ag (111) 顶位吸附',
};
export type Demo = keyof typeof demos;
const fields = {
  encut: ['截断能', 'eV'],
  ediff: ['电子收敛', 'eV'],
  ediffg: ['离子收敛', ''],
  kspacing: ['倒空间间距', 'Å⁻¹'],
  ispin: ['自旋极化', ''],
  sigma: ['展宽', 'eV'],
};
type K = keyof typeof fields;
const keys = Object.keys(fields) as K[];
type Settings = {
  thresholds?: Limits;
  auto: boolean;
  locks: K[];
  values: Partial<Record<K, number | null>>;
};
type Guidance = {
  rows: { element: string; source: string; enmax: number; sha256: string }[];
  suggested: number | null;
  message: string;
};
const events = {
  import: '导入结构',
  material: '材料库导入',
  sample: '示例结构',
  transfer: '离线草稿转入',
  structure: '保存结构',
  parameters: '保存参数',
  branch: '创建分支',
  restore: '恢复历史',
  result: '应用计算结果',
  recovery: '从作业重建',
  cell: '晶胞转换',
  pattern_settings: '保存建模方案',
  model: '生成表面模型',
  surface_point: '保存表面静态能量',
  adsorption_point: '保存吸附静态能量',
  eos: '保存 EOS 拟合晶胞',
  reference: '保存体相参考能',
};
export type ResearchHistory = {
  material?: {
    label: string;
    entry_name?: string;
    entry?: string;
    run?: string;
    task?: string;
    path?: string;
    input_digest?: string;
    edited_from?: string;
    converted?: boolean;
  };
  recovery?: { path: string; file: string; job_id: string; digest: string };
  pattern_settings?: import('./PatternLab').RecipeRecord;
  model_kind?: 'adsorption' | 'surface' | 'cluster';
  cluster_settings?: import('./Cluster').ClusterSettings;
  model_info?: {
    spec: {
      kind: string;
      basis?: string;
      height?: number;
      fixed?: number;
      scope?: string;
      tolerance?: number;
    };
    row: import('./SurfaceLab').ModelRow;
    group?: string;
    element?: string;
    source_digest: string;
  };
  surface_point?: { energy: number; gamma?: number; reason?: string; warning?: string; path: string };
  cell_info?: { group: string; symprec: number };
  reference?: {
    task: string;
    potcar: string[];
    formula: string;
    atoms: number;
    per_atom: number;
    energy: number;
    version: number;
    path: string;
    structure: string;
    incar: string;
    mesh: number[];
  };
  calculation?: {
    fit?: { v0: number; b0: number; rmse: number; lengths: number[] };
    run: string;
    profile: string;
    mesh: number[];
    incar: string;
    energy: number;
    job_id?: string;
    path: string;
    energy_source: string;
    convergence_source: string;
  };
  settings?: Settings;
  guidance?: Guidance;
  event?: keyof typeof events;
  template?: Demo;
  operations?: string[];
  title?: string;
  memo?: string;
  changes?: {
    key: K | 'encut_threshold' | 'kpoints_threshold';
    before: number | null;
    after: number | null;
    wasLocked: boolean;
    locked: boolean;
    wasAuto: boolean;
    auto: boolean;
  }[];
};
type Snapshot = ResearchHistory & {
  number: number;
  formula: string;
  atoms: number;
  created: number;
  origin?: { id: string; version: number; offline?: boolean };
  digest: string;
  path: string;
  source: string | null;
};
export const eventName = (v: ResearchHistory) => {
  if (v.event === 'material' && v.material?.edited_from) return '结构工作台编辑';
  if (v.event === 'material' && v.material?.label.startsWith('本机文件 · ')) {
    return v.material.label.startsWith('本机文件 · 从零建结构 · ') ? '从零建结构' : '导入结构';
  }
  return v.event ? events[v.event] : '历史版本';
};
export const versionName = (v: ResearchHistory) => v.title || v.operations?.at(-1) || eventName(v);
const show = (n: number | null | undefined) => (n == null ? '未设置' : String(n));
const lockLabel = (val: boolean) => (val ? '锁定' : '解锁');
export function Parameters({
  version: v,
  suggestion,
  edit,
  space,
  id,
  revision,
  dirty,
  active,
  save,
  close,
}: {
  version: Snapshot;
  suggestion?: { encut: number; memo: string };
  edit: boolean;
  space: string;
  id: string;
  revision: number;
  dirty: boolean;
  active: boolean;
  save: (req: Record<string, unknown>) => Promise<unknown>;
  close: () => void;
}) {
  const initial: Settings = v.settings || { values: {}, auto: true, locks: [] };
  const [thresholds, setLimits] = useState(initial.thresholds || defaults);
  const [values, set] = useState<Partial<Record<K, string>>>(() =>
    Object.fromEntries(
      keys.map((k) => [k, (k === 'encut' ? suggestion?.encut : undefined) ?? initial.values[k] ?? '']),
    ),
  );
  const [auto, setAuto] = useState(suggestion ? false : initial.auto),
    [locks, lock] = useState<K[]>(initial.locks),
    [unlocked, unlock] = useState<K[]>([]);
  const [title, name] = useState(edit ? '' : v.title || ''),
    [memo, note] = useState(edit ? suggestion?.memo || '' : v.memo || '');
  const [guide, setGuide] = useState(v.guidance),
    [loading, load] = useState(edit),
    [busy, wait] = useState(false);
  const [error, fail] = useState(''),
    [attempt, retry] = useState(0);
  useEffect(() => {
    if (!edit) return;
    let live = true;
    load(true);
    fail('');
    api('/studio/' + space, { action: 'inspect', target: id, expected: revision })
      .then((r) => {
        if (live) setGuide(r.guidance);
      })
      .catch((e) => {
        if (live) fail(e.message);
      })
      .finally(() => {
        if (live) load(false);
      });
    return () => {
      live = false;
    };
  }, [attempt]);
  const value = (k: K) => (k === 'encut' && auto ? (guide?.suggested ?? '') : (values[k] ?? ''));
  const changeLock = (k: K) => {
    if (locks.includes(k)) {
      lock(locks.filter((i) => i !== k));
      if (initial.locks.includes(k) && !unlocked.includes(k)) unlock([...unlocked, k]);
    } else {
      if (value(k) === '') return fail('先填写 ' + k.toUpperCase() + ' 再锁定。');
      if (k === 'encut' && auto) {
        set({ ...values, encut: String(value(k)) });
        setAuto(false);
      }
      lock([...locks, k]);
    }
    fail('');
  };
  const submit = async () => {
    if (busy || loading || !active || (edit && dirty)) return;
    const req: Record<string, unknown> = {
      version: v.number,
      title: title.trim(),
      memo: memo.trim(),
      action: edit ? 'parameters' : 'annotate',
    };
    if (edit) {
      const numbers: Settings['values'] = {};
      for (const k of keys) {
        const raw = String(value(k)).trim();
        if (!raw) {
          if (k === 'encut' && !auto) return fail('请填写手动 ENCUT。');
          numbers[k] = null;
          continue;
        }
        const n = Number(raw);
        if (!Number.isFinite(n) || (k !== 'ediffg' && n <= 0) || (k === 'encut' && !Number.isInteger(n)))
          return fail('请检查 ' + k.toUpperCase() + ' 的取值。');
        numbers[k] = n;
      }
      if (!Object.values(thresholds).every((n) => Number.isFinite(n) && n > 0))
        return fail('收敛阈值必须大于零。');
      req.settings = { auto, values: numbers, locks, thresholds };
      req.unlocked = unlocked;
    }
    wait(true);
    try {
      await save(req);
      close();
    } catch (e) {
      fail((e as Error).message);
    } finally {
      wait(false);
    }
  };
  const origin = v.material
    ? v.material.label
    : v.origin
      ? (v.origin.offline ? '离线草稿' : v.origin.id === id ? '当前任务' : '上级任务') +
        ' V' +
        v.origin.version
      : v.source || '示例';
  const low = guide?.suggested && value('encut') !== '' && Number(value('encut')) < guide.suggested;
  return (
    <Modal
      open
      width={680}
      centered
      title={edit ? '计算参数' : '版本详情 · V' + v.number}
      onOk={submit}
      okText={edit ? '保存为新版本' : '保存名称与备注'}
      cancelText="关闭"
      confirmLoading={busy}
      onCancel={() => !busy && close()}
      okButtonProps={{ disabled: !active || loading || (edit && dirty) }}
    >
      <div className="params">
        {suggestion && (
          <Alert
            type="info"
            message={'已填入收敛建议 ' + suggestion.encut + ' eV。保存后使用手动 ENCUT，原版本保留。'}
          />
        )}
        <div className="params-head">
          <b>
            {v.formula} · {v.atoms} 个原子
          </b>
          <span>{edit ? '基于 V' + v.number : eventName(v) + ' · ' + origin}</span>
          <time>{new Date(v.created).toLocaleString('zh-CN', { hour12: false })}</time>
        </div>
        {!edit && v.material && (
          <div className="audit">
            <b>
              {v.material.entry_name ? '个人库 · ' + v.material.entry_name : '材料来源'} ·{' '}
              {v.material.label}
            </b>
            {v.material.task && (
              <a href={'/?space=' + space + '&node=' + v.material.task} target="_blank" rel="noopener">
                打开来源任务 ↗
              </a>
            )}
            {v.material.edited_from && <code>独立编辑前的 POSCAR SHA-256 {v.material.edited_from}</code>}
            {v.material.path && <code>{v.material.path}</code>}
            {v.material.run && <code>来源算例 {v.material.run}</code>}
            {v.material.input_digest && <code>原文件 SHA-256 {v.material.input_digest}</code>}
            <code>结构 SHA-256 {v.digest}</code>
          </div>
        )}
        {!edit && v.recovery && (
          <div className="audit">
            <b>
              从原算例 {v.recovery.file} 重建 {v.recovery.job_id && ' · LSF ' + v.recovery.job_id}
            </b>
            <code>{v.recovery.path}</code>
            <code>{v.recovery.digest}</code>
          </div>
        )}
        {!edit && v.pattern_settings && (
          <div className="audit">
            <b>
              {v.pattern_settings.spec.pattern.mode === 'direct' ? '多原子与共吸附' : '对称性方案'} ·{' '}
              {Object.entries(v.pattern_settings.spec.pattern.composition)
                .map(([k, n]) => k + ' ' + n)
                .join(' / ')}
            </b>
            <p>
              默认高度 {v.pattern_settings.spec.height} Å · 衬底最小间距 {v.pattern_settings.spec.minimum} Å
              · 吸附原子最小间距 {v.pattern_settings.spec.pattern.pair_minimum} Å
            </p>
            {v.pattern_settings.source_digest !== v.digest && (
              <p>方案来自历史结构。当前结构需要重新识别平面群和位点。</p>
            )}
            {v.pattern_settings.spec.pattern.heights &&
              Object.keys(v.pattern_settings.spec.pattern.heights).length > 0 && (
                <p>
                  单独指定高度　
                  {Object.entries(v.pattern_settings.spec.pattern.heights)
                    .map(([el, h]) => el + ' ' + h + ' Å')
                    .join(' · ')}
                </p>
              )}
            {v.pattern_settings.analysis && (
              <p>
                目标群 {v.pattern_settings.analysis.group} · {v.pattern_settings.analysis.operations} 个操作
                · 原点 {v.pattern_settings.analysis.origin.join(', ')}
              </p>
            )}
            <details>
              <summary>查看完整方案与来源</summary>
              <code>{v.pattern_settings.source_digest}</code>
              <code>{JSON.stringify(v.pattern_settings.spec, null, 2)}</code>
            </details>
          </div>
        )}
        {!edit && v.model_info && (
          <div className="audit">
            <b>{v.model_info.row.title}</b>
            <p>
              {v.model_info.row.box != null
                ? '立方盒边长 ' +
                  v.model_info.row.box.toFixed(3) +
                  ' Å · 最小真空间隔 ' +
                  v.model_info.row.clearance?.toFixed(3) +
                  ' Å'
                : '面积 ' +
                  v.model_info.row.area.toFixed(4) +
                  ' Å² · 真空 ' +
                  v.model_info.row.gap.toFixed(3) +
                  ' Å · 固定 ' +
                  v.model_info.row.fixed +
                  ' 原子'}
            </p>
            {v.model_info.row.cluster_formula && (
              <p>
                团簇 {v.model_info.row.cluster_formula} · 内部最近距离{' '}
                {v.model_info.row.internal_distance?.toFixed(3)} Å
              </p>
            )}
            {v.model_info.spec.kind === 'supported' && v.cluster_settings && (
              <>
                <p>
                  团簇中心 (u, v) = ({v.cluster_settings.spec.seed.join(', ')}) · 绕 z 轴{' '}
                  {v.cluster_settings.spec.cluster.angle}° · 最低点高度 {v.cluster_settings.spec.height} Å ·
                  距衬底最近 {v.model_info.row.slab_distance?.toFixed(3)} Å
                </p>
                {v.cluster_settings.spec.cluster.source && (
                  <details>
                    <summary>团簇来源 · V{v.cluster_settings.spec.cluster.source.version}</summary>
                    <code>{v.cluster_settings.spec.cluster.source.task}</code>
                    <code>{v.cluster_settings.spec.cluster.source.digest}</code>
                  </details>
                )}
              </>
            )}
            {v.model_info.row.top && (
              <p>
                {v.model_info.spec.basis === 'conventional' ? '标准常规晶胞' : '输入晶胞'} · 上表面{' '}
                {v.model_info.row.top} · 下表面 {v.model_info.row.bottom} · 位移 {v.model_info.row.shift}
              </p>
            )}
            {v.model_info.element && !v.model_info.row.cluster_formula && (
              <p>
                新增 {v.model_info.row.added} 个 {v.model_info.element} ·{' '}
                {v.model_info.row.heights
                  ? Object.entries(v.model_info.row.heights)
                      .map(([el, h]) => el + ' ' + h + ' Å')
                      .join(' / ')
                  : '高度 ' + v.model_info.spec.height + ' Å'}{' '}
                {v.model_info.group && ' · 平面群 ' + v.model_info.group}
              </p>
            )}
            <details>
              <summary>来源与建模参数</summary>
              <code>{v.model_info.source_digest}</code>
              {v.model_info.row.positions?.map((pos, i) => (
                <p key={i}>
                  {v.model_info?.row.labels?.[i]} u, v　{pos.map((x) => x.toFixed(6)).join(' · ')}
                </p>
              ))}
            </details>
          </div>
        )}
        {!edit && v.surface_point && (
          <div className="audit">
            <b>表面静态能量 {v.surface_point.energy} eV</b>
            <p>
              {v.surface_point.gamma != null
                ? '双面平均表面能 ' + v.surface_point.gamma.toFixed(6) + ' J/m²'
                : v.surface_point.reason}
            </p>
            {v.surface_point.warning && <p>{v.surface_point.warning}</p>}
            <code>{v.surface_point.path}</code>
          </div>
        )}
        {!edit && v.cell_info && (
          <div className="audit">
            晶胞转换 · {v.cell_info.group} · 对称性容差 {v.cell_info.symprec} Å
          </div>
        )}
        {!edit && v.reference && (
          <div className="audit">
            <b>体相参考能 · {v.reference.formula}</b>
            {v.reference.per_atom.toFixed(7)} eV/atom
            <p>
              来源{v.reference.task === id ? '当前任务' : '其他任务'} V{v.reference.version} ·{' '}
              {v.reference.atoms} 个原子 · {v.reference.energy}{' '}
              eV。引用原算例，跨结构或参数使用前请核对计算条件。
            </p>
            <details>
              <summary>参考能来源与输入 · K 点 {v.reference.mesh.join(' × ')}</summary>
              <code>{v.reference.path}</code>
              <p>输入结构 SHA-256　{v.reference.structure}</p>
              {[...new Set(v.reference.potcar)].map((hash) => (
                <p key={hash}>赝势 SHA-256　{hash}</p>
              ))}
              <pre>{v.reference.incar}</pre>
            </details>
          </div>
        )}
        {!edit && v.calculation?.fit && (
          <div className="audit">
            <b>EOS 拟合晶胞</b>V₀ {v.calculation.fit.v0.toFixed(4)} Å³ · 体模量{' '}
            {v.calculation.fit.b0.toFixed(2)} GPa
            <p>拟合能量尚需单独静态计算验证。RMSE {v.calculation.fit.rmse.toFixed(4)} meV/atom</p>
          </div>
        )}
        {!edit && v.calculation && (
          <div className="audit">
            来源算例 · {v.calculation.profile} · {v.calculation.energy} eV
            <p>
              {v.calculation.energy_source} · {v.calculation.convergence_source}{' '}
              {v.calculation.job_id && ' · LSF ' + v.calculation.job_id}
            </p>
            <code>{v.calculation.path}</code>
            <details>
              <summary>实际输入 · K 点 {v.calculation.mesh.join(' × ')}</summary>
              <pre>{v.calculation.incar}</pre>
            </details>
          </div>
        )}
        {v.template && (
          <div className="demo-line">测试模板 · {demos[v.template]} · 初始模型与示例参数仅供演示</div>
        )}
        {edit && dirty && (
          <Alert type="warning" message="结构有未保存的修改。请先保存结构，再设置该版本的参数。" />
        )}
        {!edit && v.operations?.length ? (
          <p className="audit">
            <b>结构操作</b> {v.operations.join(' → ')}
          </p>
        ) : null}
        {!edit && v.changes?.length ? (
          <div className="audit">
            <b>参数变化</b>
            {v.changes.map((c) => (
              <p key={c.key}>
                {c.key.replace('_threshold', ' 收敛标准').toUpperCase()}　{show(c.before)} → {show(c.after)}
                {c.key.endsWith('_threshold') && ' meV/atom'}
                {c.wasAuto !== c.auto && (c.auto ? ' · 改为自动' : ' · 改为手动')}
                {c.wasLocked !== c.locked && ' · ' + lockLabel(c.locked)}
              </p>
            ))}
          </div>
        ) : null}
        {!edit && !v.settings ? (
          <p>此版本创建于参数历史启用前，没有保存参数。</p>
        ) : (
          <>
            <section className="pot-guide">
              <div>
                <b>ENCUT · {edit ? '当前赝势建议' : '保存时的赝势建议'}</b>
                {edit && (
                  <button disabled={loading} onClick={() => retry(attempt + 1)}>
                    <ReloadOutlined spin={loading} /> 重新读取 POTCAR
                  </button>
                )}
              </div>
              {loading ? (
                <Spin size="small" />
              ) : (
                <>
                  {guide?.rows.map((r, i) => (
                    <span key={i} title={r.source + ' · SHA-256 ' + r.sha256}>
                      {r.element}　{r.enmax} eV
                    </span>
                  ))}
                  <strong>{guide?.suggested ? ' → ' + guide.suggested + ' eV' : '待读取'}</strong>
                  <p>{guide?.message || '取各元素 ENMAX 的最大值，向上取整到 50 eV 的整数倍。'}</p>
                  {!!low && (
                    <p className="low">
                      当前 ENCUT 低于建议值，请核对。{locks.includes('encut') ? '已保留锁定值。' : ''}
                    </p>
                  )}
                  {!!guide?.rows.length && (
                    <details>
                      <summary>赝势来源与校验值</summary>
                      {guide.rows.map((r, i) => (
                        <code key={i}>
                          {r.element} · {r.source} · SHA-256 {r.sha256}
                        </code>
                      ))}
                    </details>
                  )}
                </>
              )}
            </section>
            <div className="params-grid">
              {keys.map((k) => {
                const locked = locks.includes(k),
                  label = k.toUpperCase();
                const same =
                  String(initial.values[k] ?? '') === String(value(k)) &&
                  (k !== 'encut' || initial.auto === auto);
                return (
                  <div className="param-line" key={k}>
                    <div>
                      <b>{label}</b>
                      <small>{fields[k][0]}</small>
                    </div>
                    <div className="param-input">
                      {k === 'encut' && edit && (
                        <select
                          aria-label="截断能模式"
                          disabled={locked}
                          value={auto ? 'auto' : 'manual'}
                          onChange={(e) => {
                            if (auto) set({ ...values, encut: String(value(k)) });
                            setAuto(e.target.value === 'auto');
                          }}
                        >
                          <option value="auto">自动</option>
                          <option value="manual">手动</option>
                        </select>
                      )}
                      {!edit ? (
                        <b>{show(v.settings?.values[k])}</b>
                      ) : k === 'ispin' ? (
                        <select
                          aria-label={label}
                          disabled={locked}
                          value={values[k]}
                          onChange={(e) => set({ ...values, [k]: e.target.value })}
                        >
                          <option value="">未设置</option>
                          <option value="1">1 · 非自旋极化</option>
                          <option value="2">2 · 自旋极化</option>
                        </select>
                      ) : (
                        <input
                          aria-label={label}
                          disabled={locked || (k === 'encut' && auto)}
                          type="number"
                          step={k === 'encut' ? 1 : 'any'}
                          value={value(k)}
                          placeholder={k === 'encut' && auto ? '待读取' : '未设置'}
                          onChange={(e) => set({ ...values, [k]: e.target.value })}
                        />
                      )}
                      <small>
                        {k === 'ediffg' && value(k) !== ''
                          ? Number(value(k)) < 0
                            ? 'eV/Å'
                            : 'eV'
                          : fields[k][1]}
                      </small>
                    </div>
                    <small>
                      {k === 'encut' && auto
                        ? '自动'
                        : value(k) === ''
                          ? '—'
                          : edit
                            ? same
                              ? '沿用 V' + v.number
                              : '手动修改'
                            : v.changes?.some((c) => c.key === k)
                              ? '本版调整'
                              : v.origin
                                ? '继承'
                                : '初始值'}
                    </small>
                    {edit ? (
                      <button
                        className={locked ? 'locked' : ''}
                        title={(locked ? '解锁' : '锁定') + label}
                        aria-pressed={locked}
                        onClick={() => changeLock(k)}
                      >
                        {locked ? <LockOutlined /> : <UnlockOutlined />}
                        {locked ? '已锁定' : '锁定'}
                      </button>
                    ) : locked ? (
                      <span className="locked">
                        <LockOutlined /> 已锁定
                      </span>
                    ) : (
                      <span />
                    )}
                    {k === 'kspacing' && edit && (
                      <div className="mesh-presets">
                        <div role="group" aria-label="经典版 KPOINTS 建议">
                          {[
                            { name: '金属', target: 25, spacing: '0.25' },
                            { name: '半导体', target: 15, spacing: '0.42' },
                          ].map(({ name, target, spacing }) => (
                            <button
                              key={name}
                              type="button"
                              disabled={locked}
                              aria-pressed={Number(value(k)) === Number(spacing)}
                              onClick={() => set({ ...values, kspacing: spacing })}
                            >
                              {name} · L×N ≈ {target} · {spacing} Å⁻¹
                            </button>
                          ))}
                        </div>
                        <small>
                          L 为晶胞边长（Å），N 为该方向的网格数。自动网格按倒格矢长度除以间距向上取整，表面真空方向取 1。实际网格见计算预览。
                        </small>
                      </div>
                    )}
                  </div>
                );
              })}
            </div>
          </>
        )}
        {(edit || initial.thresholds) && (
          <section className="criteria">
            <b>能量收敛标准</b>
            {edit ? (
              <>
                {(['encut', 'kpoints'] as const).map((k) => (
                  <Threshold
                    key={k}
                    label={k === 'encut' ? 'ENCUT' : 'KPOINTS'}
                    value={thresholds[k]}
                    change={(n) => setLimits({ ...thresholds, [k]: n })}
                  />
                ))}
                <small>仅用于比较相邻测试点的每原子能量差，不改变 EDIFF。</small>
              </>
            ) : (
              <p>
                ENCUT {thresholds.encut} meV/atom　·　KPOINTS {thresholds.kpoints} meV/atom
              </p>
            )}
          </section>
        )}
        {edit ? (
          <p className="parameter-help">
            锁定后分支沿用固定值。保存会新增研究版本，保留当前结构。在「VASP
            计算」中生成输入时使用这些值。未填写项沿用服务器配置。
          </p>
        ) : (
          <details>
            <summary>结构路径与校验值</summary>
            <code>{v.path}</code>
            <code>SHA-256 {v.digest}</code>
          </details>
        )}
        <label>
          版本名称
          <input
            maxLength={90}
            value={title}
            onChange={(e) => name(e.target.value)}
            placeholder={edit ? '例如 统一截断能' : versionName(v)}
          />
        </label>
        <label>
          研究备注
          <textarea
            maxLength={1500}
            value={memo}
            rows={2}
            onChange={(e) => note(e.target.value)}
            placeholder="可记录选择依据或下一步计划"
          />
        </label>
        {error && <Alert type="error" showIcon message={error} />}
      </div>
    </Modal>
  );
}
