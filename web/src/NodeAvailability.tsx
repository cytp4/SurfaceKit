import {useState} from 'react';
import {Alert, Button, InputNumber, Select, Space, Table, Tag, Typography} from 'antd';
import type {TableColumnsType} from 'antd';
import JobResult from './JobResult';

export type Demand = {
  mode: 'whole' | 'half' | 'cores';
  nodes: number;
  cores: number;
  memory_gib: number | null;
};

type Node = {
  host: string; queues: string[]; status: string;
  state: 'idle' | 'partial' | 'full' | 'blocked' | 'unknown';
  max_slots: number | null; occupied_slots: number | null; free_slots: number | null;
  cpu_percent: number | null; memory_gib: number | null; load_1m: number | null;
};
type Queue = {
  queue: string; status: string; hosts: number; membership_known: boolean;
  unresolved_hosts: string[]; idle_hosts: number; partial_hosts: number;
  free_slots: number; pending_jobs: number | null; requested_slots_per_host: number | null;
  reason: keyof typeof reasons | null;
};
type Recommendation = {
  queue: string; slots_per_host: number; total_slots: number; nodes: string[];
  candidate_count: number; pending_jobs: number | null;
};
export type Availability = {
  totals: {queues: number; hosts: number; idle_hosts: number; partial_hosts: number; free_slots: number};
  user: string; queried_at: string; warnings: string[]; queries: unknown;
  nodes: Node[]; queues: Queue[]; recommendations: Recommendation[];
};

const reasons = {
  queue_layout: '无匹配的项目资源规格',
  queue_closed: '队列未开放调度',
  membership_unknown: '队列节点范围待确认',
  queue_limit: '超出队列槽位限制',
  slots: '符合槽位要求的节点不足',
  memory: '符合内存要求的节点不足',
};
const stateLabels = {
  idle: '整台空闲', partial: '部分空闲', full: '已满', blocked: '暂停接收', unknown: '槽位未知',
};
const commands: Record<string, string> = {
  queues: '队列列表', queue_hosts: '队列成员规则', hosts: '节点槽位', groups: '主机组', load: '节点负载',
};
const text = (value: number | null) => value == null ? '—' : value.toLocaleString();
const pager = {defaultPageSize: 10, showSizeChanger: true, pageSizeOptions: [10, 20, 50],
  showTotal: (total: number) => `共 ${total} 项`};

export function AvailabilityDemand({value, disabled, onChange, onQuery}: {
  value: Demand; disabled: boolean; onChange: (value: Demand) => void; onQuery: () => void;
}) {
  return <Space className="availability-controls" wrap align="start">
    <label>作业资源规格
      <Select aria-label="作业资源规格" disabled={disabled} value={value.mode} style={{width: 180}}
        onChange={mode => onChange({...value, mode})} options={[
          {value: 'whole', label: '整节点'},
          {value: 'half', label: '半节点'},
          {value: 'cores', label: '胖节点指定核数'},
        ]}/>
    </label>
    {value.mode === 'whole' && <label>节点数
      <InputNumber aria-label="节点数" min={1} max={1024} precision={0} disabled={disabled}
        value={value.nodes} onChange={nodes => onChange({...value, nodes: nodes ?? 1})}
        onPressEnter={onQuery}/>
    </label>}
    {value.mode === 'cores' && <label>申请核数
      <InputNumber aria-label="申请核数" min={1} max={65536} precision={0} disabled={disabled}
        value={value.cores} onChange={cores => onChange({...value, cores: cores ?? 24})}
        onPressEnter={onQuery}/>
    </label>}
    <label>每节点最低可用内存（GiB）
      <InputNumber aria-label="每节点最低可用内存（GiB）" min={0} placeholder="不限" disabled={disabled}
        style={{width: 155}} value={value.memory_gib}
        onChange={memory_gib => onChange({...value, memory_gib: memory_gib || null})}
        onPressEnter={onQuery}/>
    </label>
  </Space>;
}

const nodeColumns: TableColumnsType<Node> = [
  {title: '节点', dataIndex: 'host'},
  {title: '所属队列', render: (_, node) => node.queues.join('、')},
  {title: '调度状态', render: (_, node) => <span title={node.status}>
    <Tag color={node.state === 'idle' ? 'green' : node.state === 'partial' ? 'cyan' : 'default'}>
      {stateLabels[node.state]}
    </Tag>
  </span>},
  {title: '空闲 / 总槽位', sorter: (a, b) => (a.free_slots ?? -1) - (b.free_slots ?? -1),
    render: (_, node) => <strong>{text(node.free_slots)} / {text(node.max_slots)}</strong>},
  {title: '已占槽位', render: (_, node) => text(node.occupied_slots)},
  {title: 'CPU 使用率', sorter: (a, b) => (a.cpu_percent ?? -1) - (b.cpu_percent ?? -1),
    render: (_, node) => node.cpu_percent == null ? '—' : `${node.cpu_percent}%`},
  {title: '可用内存（GiB）', sorter: (a, b) => (a.memory_gib ?? -1) - (b.memory_gib ?? -1),
    render: (_, node) => text(node.memory_gib)},
  {title: '1 分钟负载', render: (_, node) => text(node.load_1m)},
];

export default function NodeAvailability({data}: {data: Availability}) {
  const [queue, setQueue] = useState<string>();
  const [scope, setScope] = useState('available');
  const matching = new Map(data.recommendations.map(item => [item.queue, item]));
  const nodes = data.nodes.filter(node => (!queue || node.queues.includes(queue))
    && (scope === 'all' || scope === node.state || scope === 'available' && ['idle', 'partial'].includes(node.state)));
  const queueColumns: TableColumnsType<Queue> = [
    {title: '队列', render: (_, row) => <Button type="link" size="small" onClick={() => {
      setQueue(row.queue); setScope('all');
    }}>{row.queue}</Button>},
    {title: '状态', render: (_, row) => row.status === 'Open:Active' ? '开放调度' : row.status},
    {title: '已识别节点', dataIndex: 'hosts'},
    {title: '整台空闲', dataIndex: 'idle_hosts'},
    {title: '部分空闲', dataIndex: 'partial_hosts'},
    {title: '已知空闲槽位', dataIndex: 'free_slots'},
    {title: '等待作业', render: (_, row) => text(row.pending_jobs)},
    {title: '申请匹配', render: (_, row) => {
      const recommendation = matching.get(row.queue);
      const slots = row.requested_slots_per_host;
      if (recommendation) return <Tag color="green">匹配 · {recommendation.candidate_count} 台候选</Tag>;
      return <span title={row.unresolved_hosts.join('、')}>
        {row.reason && reasons[row.reason]}{slots && `（每台 ${slots} 槽位）`}
      </span>;
    }},
  ];
  return <section className="node-availability" aria-label="节点空闲查询结果">
    <Typography.Paragraph type="secondary">
      LSF 账户 {data.user} · {new Date(data.queried_at).toLocaleString()}
    </Typography.Paragraph>
    {data.warnings.length > 0 && <Alert showIcon type="warning"
      message={`${data.warnings.map(key => commands[key] || key).join('、')}查询失败，以下为已获取的数据。`}/>}
    {data.queues.some(row => !row.membership_known) && <Alert showIcon type="warning"
      message="部分队列的节点范围待确认，相关队列已跳过推荐。可查看原始命令输出。"/>}
    <div className="availability-totals">
      {[
        ['账户可见队列', data.totals.queues], ['已识别节点', data.totals.hosts],
        ['整台空闲', data.totals.idle_hosts], ['部分空闲', data.totals.partial_hosts],
        ['已知空闲槽位', data.totals.free_slots],
      ].map(([label, value]) => <div key={label}><span>{label}</span><strong>{text(Number(value))}</strong></div>)}
    </div>
    <Typography.Title level={5}>提交建议</Typography.Title>
    {data.recommendations.length > 0 ? <Table<Recommendation> size="small" rowKey="queue" pagination={false}
      scroll={{x: 'max-content'}} dataSource={data.recommendations} columns={[
        {title: '建议队列', render: (_, row, index) => <Space>
          <strong>{row.queue}</strong>{index === 0 && <Tag color="green">优先考虑</Tag>}
        </Space>},
        {title: '建议节点', render: (_, row) =>
          <div className="availability-suggested-nodes">{row.nodes.join('、')}</div>},
        {title: '每台 / 总槽位', render: (_, row) => `${row.slots_per_host} / ${row.total_slots}`},
        {title: '候选节点', dataIndex: 'candidate_count'},
        {title: '等待作业', render: (_, row) => text(row.pending_jobs)},
      ]}/> : <Alert showIcon type="info"
      message={data.queues.length ? '当前快照中没有确认满足本次申请的队列。' : '未查到当前账户的可用队列。'}/>}
    <Typography.Paragraph type="secondary" className="availability-note">
      建议按槽位需求及当前等待作业数排列。队列内优先使用放得下作业且剩余槽位较少的节点，
      再比较负载，以保留整台空闲节点。实际分配由 LSF 根据提交时的资源、配额和调度策略决定。
    </Typography.Paragraph>
    <Typography.Title level={5}>队列空闲概览</Typography.Title>
    <Table<Queue> size="small" rowKey="queue" pagination={false} scroll={{x: 'max-content'}}
      dataSource={data.queues} columns={queueColumns}/>
    <Typography.Paragraph type="secondary" className="availability-note">
      顶部空闲统计覆盖开放队列，同一节点只计一次。各队列可共享节点，表中容量会分别显示。
    </Typography.Paragraph>
    <Typography.Title level={5}>计算节点明细</Typography.Title>
    <Space wrap className="availability-filters">
      <Select aria-label="按队列筛选节点" placeholder="全部队列" allowClear value={queue} onChange={setQueue}
        style={{minWidth: 145}} options={data.queues.map(row => ({value: row.queue, label: row.queue}))}/>
      <Select aria-label="按状态筛选节点" value={scope} onChange={setScope} style={{minWidth: 145}} options={[
        {value: 'available', label: '有可用槽位'}, {value: 'idle', label: '整台空闲'},
        {value: 'partial', label: '部分空闲'}, {value: 'all', label: '全部状态'},
      ]}/>
    </Space>
    <Table<Node> key={`${queue}-${scope}`} size="small" rowKey="host" pagination={pager}
      scroll={{x: 'max-content'}} dataSource={nodes} columns={nodeColumns}/>
    <Typography.Paragraph type="secondary" className="availability-note">
      空闲槽位按 LSF 总槽位减去已占槽位计算。CPU 使用率和可用内存来自同次查询的负载采样。
    </Typography.Paragraph>
    <JobResult result={data.queries}/>
  </section>;
}
