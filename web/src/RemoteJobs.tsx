import {useState} from 'react';
import {Alert, Button, Input, Select, Space, Typography} from 'antd';
import {api} from './api';
import JobResult from './JobResult';
import NodeAvailability, {AvailabilityDemand} from './NodeAvailability';
import type {Availability, Demand} from './NodeAvailability';
import type {Server} from './ServerSettings';

const queries = [
  {value: 'queues', label: '队列与资源（bqueues）'},
  {value: 'running_jobs', label: '我的作业（bjobs / busers）'},
  {value: 'node_availability', label: '节点空闲与提交建议'},
  {value: 'job_hosts', label: '计算节点（bhosts）'},
  {value: 'job_load', label: '节点负载（lsload）'},
  {value: 'job_details', label: '作业详情、历史与输出'},
  {value: 'job_environment', label: '检查 LSF 命令环境'},
  {value: 'job_modules', label: '可用 VASP 模块'},
];

export default function RemoteJobs({servers, projectId, projectServerId, onChooseDirectory,initialOperation='queues'}: {
  servers: Server[]; projectId?: string; projectServerId?: string; onChooseDirectory?: () => void;initialOperation?: string;
}) {
  const [selected, setSelected] = useState<string>();
  const serverId = selected || projectServerId || servers[0]?.id;
  const [operation, setOperation] = useState(initialOperation);
  const [jobId, setJobId] = useState('');
  const [demand, setDemand] = useState<Demand>({mode: 'whole', nodes: 1, cores: 24, memory_gib: null});
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState('');
  const [snapshot, setSnapshot] = useState<{value: unknown; server: string; time: string; operation: string}>();

  async function query() {
    if (!serverId) return;
    setBusy(true); setError(''); setSnapshot(undefined);
    try {
      const value = operation === 'node_availability'
        ? await api(`/servers/${serverId}/jobs/node-availability`, {
          demand, project_id: projectServerId === serverId ? projectId : undefined,
        })
        : await api(`/servers/${serverId}/jobs/query`, {
        operation, parameters: operation === 'job_details' ? {job_id: jobId.trim()} :
          operation === 'running_jobs' ? {include_finished: true} : {},
      });
      setSnapshot({value, server: servers.find(server => server.id === serverId)?.name || serverId,
        time: new Date().toLocaleString(), operation});
    } catch (problem) {
      setError(problem instanceof Error ? problem.message : String(problem));
    } finally {setBusy(false);}
  }
  return <div className="remote-jobs">
    <Typography.Title level={4}>Linux 服务器队列与作业</Typography.Title>
    <Space wrap style={{marginBottom: 16}}>
      <Select aria-label="查询服务器" placeholder="选择已保存的 SSH 服务器" style={{minWidth: 230}}
        value={serverId} disabled={busy} onChange={value => {setSelected(value); setSnapshot(undefined); setError('');}}
        options={servers.map(server => ({value: server.id, label: `${server.name} · ${server.host}:${server.port}`}))}/>
      <Select aria-label="LSF查询类型" style={{minWidth: 240}} value={operation} disabled={busy}
        options={queries} onChange={value => {setOperation(value); setSnapshot(undefined); setError('');}}/>
      {operation === 'job_details' && <Input aria-label="LSF作业编号" placeholder="作业编号" value={jobId}
        disabled={busy} onChange={event => setJobId(event.target.value)} onPressEnter={() => void query()}/>}
      <Button type="primary" loading={busy} disabled={!serverId || operation === 'job_details' && !jobId.trim()}
        onClick={() => void query()}>查询 / 刷新</Button>
      {onChooseDirectory&&<Button onClick={onChooseDirectory}>选择工作目录</Button>}
    </Space>
    {operation === 'node_availability' && <AvailabilityDemand value={demand} disabled={busy}
      onChange={value => {setDemand(value); setSnapshot(undefined); setError('');}} onQuery={() => void query()}/>}
    {error && <Alert type="error" showIcon message={error}/>}
    {!serverId && <Alert type="info" message="请先通过右上角“服务器”保存并测试 SSH 连接。"/>}
    {snapshot?.operation === 'node_availability' && <NodeAvailability data={snapshot.value as Availability}/>}
    {snapshot && snapshot.operation !== 'node_availability' && <>
      <Typography.Paragraph type="secondary">{snapshot.server} · {snapshot.time}</Typography.Paragraph>
      <JobResult result={snapshot.value}/>
    </>}
    <Typography.Paragraph type="secondary" style={{marginTop: 16}}>
      队列和作业查询使用所选服务器的 SSH 账号。{onChooseDirectory&&'计算目录发现、准备脚本和提交操作使用左侧所选远程项目目录。'}
    </Typography.Paragraph>
  </div>;
}
