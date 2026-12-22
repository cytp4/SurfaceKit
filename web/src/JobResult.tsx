import {useState} from 'react';
import {Alert, Collapse, Table, Typography} from 'antd';
import './jobs.css';

type Row = Record<string, unknown>;
export type SubmissionReceipt = {workdir:string;status?:string;job_id?:string;reason?:string;missing?:string[]};
export type BatchSubmission = {submitted?:SubmissionReceipt[];skipped?:SubmissionReceipt[];dry_run?:boolean};

export function isSimulation(result?:BatchSubmission) {
  const attempts=result?.submitted;
  return !!attempts&&attempts.every(row=>row.status==='dry_run')&&(attempts.length>0||result?.dry_run===true);
}

export function submissionLabel(row:SubmissionReceipt) {
  if(row.status==='dry_run')return '仅模拟，未提交';
  if(row.status==='submitted')return row.job_id?'LSF 作业 '+row.job_id:'已交给 LSF，作业号待核对';
  if(row.status==='skipped_already_submitted')return row.job_id?'已有 LSF 作业 '+row.job_id:'已有提交回执';
  return ({
    skipped_missing_inputs:'输入文件缺失',
    skipped_converged:'已有收敛结果',
    skipped_existing_unconverged:'已有未收敛结果',
    skipped_lsf_resource_mismatch:'LSF 脚本资源不匹配',
    skipped_surface_inputs:'表面输入检查未通过',
  } as Record<string,string>)[row.status||'']||row.status||'已跳过';
}
const display = (value: unknown) => value == null ? '—' : typeof value === 'object' ? JSON.stringify(value) : String(value);
const titles: Record<string, string> = {
  QUEUE_NAME: '队列', PRIO: '优先级', STATUS: '状态', MAX: '容量', NJOBS: '占用任务/槽位',
  PEND: '等待', RUN: '运行', SUSP: '挂起', HOST_NAME: '节点', JOBID: '作业编号', USER: '用户',
  QUEUE: '队列', FROM_HOST: '提交主机', EXEC_HOST: '运行节点', JOB_NAME: '作业名称',
  SUBMIT_TIME: '提交时间', free_slots: '可用槽位', ready_hosts: '整节点可用数',
  cores_per_node: '每节点核数', njobs: '占用槽位', command: '命令', path: '路径',
  workdir: '计算目录', status: '状态', job_id: '作业编号', reason: '说明',
  submitted: '已提交', root: '目录', workdir_count: '计算目录数', ready: '就绪',
  converged: '已收敛', existing: '已有结果', incomplete: '输入不完整',
};

function Rows({rows}: {rows: Row[]}) {
  const [pagination, setPagination] = useState({current: 1, pageSize: 12});
  if (!rows.length) return null;
  const keys = Array.from(new Set(rows.flatMap(row => Object.keys(row))));
  const current = Math.min(pagination.current, Math.max(1, Math.ceil(rows.length / pagination.pageSize)));
  return <Table className="job-results-table" size="small"
    scroll={{x: 'max-content', y: 'clamp(200px, 45vh, 420px)'}}
    pagination={{
      current, pageSize: pagination.pageSize, showSizeChanger: true,
      pageSizeOptions: [12, 20, 50, 100],
      showTotal: total => `共 ${total} 条`,
      onChange: (page, pageSize) => setPagination({
        current: pageSize === pagination.pageSize ? page : 1, pageSize,
      }),
    }}
    dataSource={rows.map((row, index) => ({...row, _row: index}))} rowKey="_row"
    columns={keys.map(key => ({title: titles[key] || key, dataIndex: key,
      render: value => <span style={{whiteSpace: 'pre-wrap'}}>{display(value)}</span>}))}/>;
}

export default function JobResult({result,batchSubmission=false}: {result: unknown;batchSubmission?:boolean}) {
  const data = result as Record<string, any> | null;
  if (!data) return null;
  const queries: {key: string; label: string; children: React.ReactNode}[] = [];
  function collect(value: any, location: string) {
    if (value && Array.isArray(value.command) && typeof value.output === 'string') {
      queries.push({key: location, label: value.command.join(' ') + ' · ' + value.status,
        children: <pre style={{whiteSpace: 'pre', overflowX: 'auto'}}>{value.output || '命令执行成功，无输出。'}</pre>});
    } else if (Array.isArray(value)) value.forEach((item, index) => collect(item, location + '.' + index));
    else if (value && typeof value === 'object') Object.entries(value).forEach(([key, item]) => collect(item, location + '.' + key));
  }
  collect(data, 'result');
  const warnings = queries.filter(query => / · (not_found|error|timeout)$/.test(String(query.label)));
  const queueRows: Row[] = (data.queue_rows || []).map((row: Row) => ({
    ...Object.fromEntries(Object.entries(row).filter(([key]) => key === key.toUpperCase())),
    ...Object.fromEntries(['cores_per_node', 'ready_hosts', 'free_slots'].filter(key => key in row).map(key => [key, row[key]])),
  }));
  const genericRows = batchSubmission?
    [...(data.submitted||[]),...(data.skipped||[])].map((row:SubmissionReceipt)=>({
      workdir:row.workdir,status:submissionLabel(row),job_id:row.job_id||null,reason:row.reason||row.missing?.join('、')||null,
    })):Array.isArray(data) ? data : data.rows || data.submitted || data.failed || [];
  return <div className="job-result">
    {batchSubmission&&isSimulation(data)&&<Alert type="warning" showIcon message="本次为模拟提交，未调用 LSF。"
      description={`${data.submitted.length} 个算例通过提交检查，${data.skipped?.length||0} 个算例被跳过。`}/>}
    {(data.queried_on || data.user) && <Typography.Paragraph>
      {data.queried_on && `执行主机 ${data.queried_on}　`}{data.user && `用户 ${data.user}`}
    </Typography.Paragraph>}
    {warnings.length > 0 && <Alert type="warning" showIcon message="部分命令执行异常，请展开 Linux 命令输出查看原因。"/>}
    <Rows rows={queueRows}/>
    <Rows rows={data.job_rows || []}/>
    {data.bjobs && !data.job_rows?.length && data.bjobs.status === 'ok' &&
      <Alert type="info" message="当前查询范围内没有作业。"/>}
    <Rows rows={data.host_rows || []}/>
    <Rows rows={data.load_rows || []}/>
    <Rows rows={genericRows}/>
    {data.categories?.map((category: any) => <div key={category.root}>
      <Typography.Paragraph>{category.root}</Typography.Paragraph>
      <Rows rows={category.systems || []}/>
    </div>)}
    {data.commands && <Rows rows={Object.entries(data.commands).map(([command, path]) => ({command, path}))}/>}
    {queries.length > 0 && <Collapse items={[{key: 'commands', label: 'Linux 命令与原始输出',
      children: <Collapse items={queries}/>}]} style={{marginTop: 12}}/>}
    <Collapse items={[{key: 'json', label: '完整结果 JSON', children: <pre>{JSON.stringify(result, null, 2)}</pre>}]} style={{marginTop: 12}}/>
  </div>;
}
