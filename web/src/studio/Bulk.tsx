import { useEffect, useState } from 'react';
import { Alert, Modal, Spin } from 'antd';
import { api } from '../api';
import type { Item } from './Research';
import './bulk.css';

export type BulkStart =
  | 'surface'
  | 'adsorption'
  | 'default'
  | 'encut'
  | 'kpoints'
  | 'relax'
  | 'eos'
  | 'static'
  | 'history';
const labels = { input: '输入晶胞', primitive: '标准原胞', conventional: '常规晶胞' };
const systems: Record<string, string> = {
  cubic: '立方',
  hexagonal: '六方',
  tetragonal: '四方',
  trigonal: '三方',
  orthorhombic: '正交',
  monoclinic: '单斜',
  triclinic: '三斜',
};
type Basis = keyof typeof labels;
type Cell = {
  formula: string;
  num_atoms: number;
  volume: number;
  digest: string;
  lattice_lengths: { a: number; b: number; c: number };
  lattice_angles: { alpha: number; beta: number; gamma: number };
  lattice_vectors: Record<string, number[]>;
};
type Info = {
  cells: Partial<Record<Basis, Cell>>;
  space_group_symbol: string;
  space_group_number: number;
  crystal_system: string;
  blocked: string;
  symprec: number;
};
const numbers = (xs: number[], digits = 4) => xs.map((x) => x.toFixed(digits)).join(' · ');

export function Cells({
  item,
  space,
  dirty,
  close,
  saved,
}: {
  item: Item;
  space: string;
  dirty: boolean;
  close: () => void;
  saved: (v: Item) => void;
}) {
  const [version, select] = useState(item.versions.length);
  const [precision, edit] = useState('0.01');
  const [data, display] = useState<Info>();
  const [error, fail] = useState(''),
    [busy, wait] = useState(false);
  const [basis, choose] = useState<Basis>('primitive');
  const current = item.versions[version - 1];
  const read = async (save = false) => {
    if (!(Number(precision) > 0 && Number(precision) <= 1))
      return fail('对称性容差应大于 0 且不超过 1 Å。');
    fail('');
    wait(true);
    try {
      const result = await api('/studio/' + space + '/runs', {
        target: item.id,
        version,
        symprec: Number(precision),
        action: save ? 'cell_save' : 'cell_info',
        ...(save ? { basis, expected: item.revision, fingerprint: data?.cells[basis]?.digest } : {}),
      });
      if (save) {
        saved(result.item);
        close();
      } else display(result);
    } catch (e) {
      fail((e as Error).message);
    } finally {
      wait(false);
    }
  };
  useEffect(() => {
    void read();
  }, [version]);
  const active = data?.cells[basis];
  return (
    <Modal
      open
      centered
      width={815}
      maskClosable={false}
      title="晶体分析与转换"
      onCancel={() => !busy && close()}
      footer={null}
    >
      <div className="bulk-cells">
        <div className="bulk-settings">
          <label>
            输入版本
            <select
              disabled={busy}
              value={version}
              onChange={(e) => {
                display(undefined);
                select(+e.target.value);
              }}
            >
              {item.versions
                .slice()
                .reverse()
                .map((v) => (
                  <option key={v.number} value={v.number}>
                    V{v.number} · {v.formula}
                  </option>
                ))}
            </select>
          </label>
          <label>
            对称性容差 (Å)
            <input
              disabled={busy}
              type="number"
              min={0}
              step="any"
              value={precision}
              onChange={(e) => {
                display(undefined);
                edit(e.target.value);
              }}
            />
          </label>
          <button disabled={busy} className="btn" onClick={() => read()}>
            重新分析
          </button>
        </div>
        {dirty && (
          <Alert type="warning" message="此处分析已保存的版本。请先保存编辑器中的修改，再转换晶胞。" />
        )}
        {error && <Alert type="error" message={error} />}
        {busy && <Spin />}
        {data && (
          <>
            <div className="bulk-group">
              <b>{current.formula}</b>
              <span>
                空间群{' '}
                <strong>
                  {data.space_group_symbol} · #{data.space_group_number}
                </strong>
              </span>
              <span>
                晶系 <strong>{systems[data.crystal_system] || data.crystal_system}</strong>
              </span>
            </div>
            <div className="bulk-choices">
              {(Object.keys(labels) as Basis[]).map((key) => {
                const cell = data.cells[key];
                if (!cell) return null;
                const { a, b, c } = cell.lattice_lengths,
                  { alpha, beta, gamma } = cell.lattice_angles;
                return (
                  <button key={key} aria-pressed={key === basis} onClick={() => choose(key)}>
                    <b>
                      {labels[key]}
                      <span>{cell.num_atoms} 原子</span>
                    </b>
                    <small>a · b · c (Å)</small>
                    <strong>{numbers([a, b, c])}</strong>
                    <small>α · β · γ (°)</small>
                    <strong>{numbers([alpha, beta, gamma], 2)}</strong>
                    <small>体积 (Å³)</small>
                    <strong>{cell.volume.toFixed(4)}</strong>
                  </button>
                );
              })}
            </div>
            {active && (
              <details>
                <summary>{labels[basis]} · 晶格矢量 (Å)</summary>
                {Object.entries(active.lattice_vectors).map(([key, x]) => (
                  <code key={key}>
                    {key}　{numbers(x, 6)}
                  </code>
                ))}
              </details>
            )}
            {data.blocked ? (
              <Alert type="warning" message={data.blocked} />
            ) : (
              <p>
                转换会按对称性标准化晶格与原子位置，保留元素分组顺序和计算参数。仅用于三维周期体相，表面模型请保留输入晶胞。
              </p>
            )}
            <footer>
              <button className="btn" onClick={close} disabled={busy}>
                关闭
              </button>
              <button
                className="btn primary"
                disabled={
                  dirty ||
                  !active ||
                  basis === 'input' ||
                  !!data.blocked ||
                  busy ||
                  item.status !== 'active'
                }
                onClick={() => read(true)}
              >
                将{labels[basis]}保存为新版本
              </button>
            </footer>
          </>
        )}
      </div>
    </Modal>
  );
}

export type Fit = {
  message?: string;
  v0: number;
  e0: number;
  b0: number;
  b1: number;
  rmse: number;
  scale: number;
  lengths: number[];
  curve: [number, number][];
};
export function EosChart({ fit, points, atoms }: { fit: Fit; points: [number, number][]; atoms: number }) {
  if (fit.message) return <Alert type="warning" message={fit.message} />;
  const grid = fit.curve;
  const low = grid[0][0],
    high = grid[grid.length - 1][0];
  const values = [...grid, ...points].map(([, e]) => e);
  const min = Math.min(...values, fit.e0),
    max = Math.max(...values);
  const x = (v: number) => 58 + (524 * (v - low)) / (high - low);
  const y = (e: number) => 172 - (135 * (e - min)) / (max - min || 1);
  return (
    <div className="bulk-fit">
      <b>Birch–Murnaghan 拟合</b>
      <div className="bulk-optimum">
        拟合晶格 a · b · c　<strong>{numbers(fit.lengths, 5)} Å</strong>
      </div>
      <svg viewBox="0 0 612 211" role="img" aria-label="体积与相对能量曲线">
        <text x="12" y="16">
          ΔE (meV/atom)
        </text>
        {[0, 0.25, 0.5, 0.75, 1].map((t) => (
          <g key={t}>
            <line x1={58} x2={582} y1={172 - 135 * t} y2={172 - 135 * t} stroke="#dce5e9" />
            <text x={52} y={176 - 135 * t} textAnchor="end">
              {((1000 * t * (max - min)) / atoms).toFixed(2)}
            </text>
            <text x={58 + 524 * t} y="189" textAnchor="middle">
              {(low + (high - low) * t).toFixed(2)}
            </text>
          </g>
        ))}
        <text x={320} y="207" textAnchor="middle">
          体积 (Å³)
        </text>
        <polyline
          points={grid.map(([v, e]) => [x(v), y(e)].join(',')).join(' ')}
          fill="none"
          stroke="#008575"
          strokeWidth="2"
        />
        <line x1={x(fit.v0)} x2={x(fit.v0)} y1="27" y2="172" stroke="#bd6626" strokeDasharray="4 3" />
        <text x={x(fit.v0)} y="19" textAnchor="middle" fill="#a9501b">
          V₀ {fit.v0.toFixed(3)}
        </text>
        {points.map(([v, e]) => (
          <circle key={v} cx={x(v)} cy={y(e)} r="4" fill="#254963" stroke="white">
            <title>
              {v.toFixed(4)} Å³ · {e.toFixed(7)} eV
            </title>
          </circle>
        ))}
      </svg>
      <div className="run-facts">
        <div>
          <small>拟合 E₀ (eV)</small>
          <b>{fit.e0.toFixed(6)}</b>
        </div>
        <div>
          <small>体模量 (GPa)</small>
          <b>{fit.b0.toFixed(2)}</b>
        </div>
        <div>
          <small>RMSE (meV/atom)</small>
          <b>{fit.rmse.toFixed(4)}</b>
        </div>
      </div>
      <p>保存后请用静态计算验证，拟合能量仅供参考。</p>
    </div>
  );
}
