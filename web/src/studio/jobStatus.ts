// Keep scheduler and recovery codes intact. Only the display uses VASP results.
export const jobLabels = {
  running: '运行中',
  pending: '排队中',
  suspended: '已挂起',
  stopping: '终止待确认',
  ready: '已准备',
  simulation: '模拟提交',
  converged: '已收敛',
  completed: '已完成',
  unconverged: '未收敛',
  failed: '计算失败',
  unverified: '待核实',
};

export type ResultState = 'converged' | 'completed' | 'unconverged' | 'failed' | 'unverified';
export type JobStatus = { state: string; result_state?: ResultState | null };

export function displayState(row: JobStatus): keyof typeof jobLabels {
  if (row.result_state) return row.result_state;
  // Old analysis catalogs may contain a scheduler code without output metrics.
  switch (row.state) {
    case 'running':
    case 'pending':
    case 'suspended':
    case 'stopping':
    case 'ready':
    case 'simulation':
    case 'failed':
      return row.state;
    default:
      return 'unverified';
  }
}
