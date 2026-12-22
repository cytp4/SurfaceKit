import { SettingOutlined } from '@ant-design/icons';
export function ScienceIcon({ index }: { index: number }) {
  if (!index) return <SettingOutlined />;
  return (
    <svg
      width="19"
      height="19"
      viewBox="0 0 24 24"
      fill="none"
      stroke="currentColor"
      strokeWidth="1.65"
      strokeLinecap="round"
      strokeLinejoin="round"
      aria-hidden="true"
    >
      {index === 1 ? (
        <>
          <path d="M3 7l9-5 9 5v10l-9 5-9-5zM3 7l9 5 9-5m-9 5v10" />
          <circle cx="12" cy="12" r="2" fill="currentColor" />
        </>
      ) : index === 2 ? (
        <path d="M2 7l10-5 10 5-10 5zM2 12l10 5 10-5M2 17l10 5 10-5" />
      ) : index === 3 ? (
        <>
          <circle cx="12" cy="5" r="3" fill="currentColor" />
          <path d="M10 9l-3 4m7-4 3 4M2 21h20" />
          {[5, 12, 19].map((x) => (
            <circle key={x} cx={x} cy="16" r="2.8" />
          ))}
        </>
      ) : index === 4 ? (
        <>
          <path d="M12 2v20" strokeDasharray="2 3" />
          <path d="M8 5L2 17h6zM16 5l6 12h-6z" />
        </>
      ) : (
        <>
          <path d="M12 5l7 12H5zM12 5v8l7 4m-7-4-7 4" />
          {[
            [12, 5],
            [5, 17],
            [19, 17],
            [12, 13],
          ].map(([x, y]) => (
            <circle key={x + '-' + y} cx={x} cy={y} r="3" fill="currentColor" />
          ))}
        </>
      )}
    </svg>
  );
}
