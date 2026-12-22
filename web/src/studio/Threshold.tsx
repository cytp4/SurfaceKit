import { useState } from 'react';

export type Limits = { encut: number; kpoints: number };
export const defaults: Limits = { encut: 10, kpoints: 10 };
export function Threshold({
  label,
  value,
  change,
}: {
  label: string;
  value: number;
  change: (value: number) => void;
}) {
  const [custom, setCustom] = useState(value !== 1 && value !== 10);
  return (
    <div className="threshold">
      <span>{label}</span>
      <select
        aria-label={label + '收敛标准'}
        value={custom ? 'custom' : String(value)}
        onChange={(e) => {
          setCustom(e.target.value === 'custom');
          if (e.target.value !== 'custom') change(Number(e.target.value));
        }}
      >
        <option value="10">宽松 · 10 meV/atom</option>
        <option value="1">精确 · 1 meV/atom</option>
        <option value="custom">自定义</option>
      </select>
      {custom && (
        <>
          <input
            type="number"
            min="0"
            step="any"
            aria-label={label + '自定义阈值'}
            value={Number.isFinite(value) ? value : ''}
            onChange={(e) => change(e.target.valueAsNumber)}
          />
          <small>meV/atom</small>
        </>
      )}
    </div>
  );
}
