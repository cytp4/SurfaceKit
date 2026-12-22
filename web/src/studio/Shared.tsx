import { DownloadOutlined } from '@ant-design/icons';
import { poscar, Sample } from './model';

export function Brand() {
  return (
    <a className="brand" href="/" aria-label="SurfaceKit 首页">
      <svg viewBox="0 0 40 40" width="36" height="36" fill="none" aria-hidden="true">
        <path d="m2 25 18 10 18-10v5L20 40 2 30Z" fill="#144354" />
        <path d="m2 16 18 10 18-10v5L20 31 2 21Z" fill="#0b958c" />
        <path d="M2 12 20 2l18 10-18 10Z" fill="#18b3a0" />
        <path d="m11 7 18 10m0-10L11 17" stroke="white" strokeWidth="1.4" />
        <circle cx="20" cy="12" r="3.3" fill="white" />
      </svg>
      SurfaceKit
    </a>
  );
}
export function Download({ sample }: { sample: Sample }) {
  return (
    <a
      className="btn"
      download={'POSCAR_' + sample}
      href={'data:text/plain;charset=utf-8,' + encodeURIComponent(poscar(sample))}
    >
      <DownloadOutlined />
      导出 POSCAR
    </a>
  );
}
