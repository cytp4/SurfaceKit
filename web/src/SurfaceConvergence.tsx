import {useState} from 'react';
import {Alert, Button, Empty, Form, Input, Select, Space, Spin, Table, Tag, Typography} from 'antd';
import RemoteDirectoryPicker from './RemoteDirectoryPicker';
import './surface-results.css';

type Row = {
  workdir: string; relative_workdir: string; formula?: string; surface_hkl?: string; termination_index?: number;
  requested_layers?: number; actual_detected_layers?: number; fixed_bottom_layers?: number | null; status: string;
  reason?: string; n_atoms?: number; area_a2?: number; energy_e0_ev?: number; bulk_energy_ev_per_atom?: number;
  surface_energy_j_per_m2?: number; excess_energy_ev_per_atom?: number; surface_energy_reason?: string;
  surface_energy_series?: string;
};
type Series = {id: string; formula: string; hkl: string; termination: number; supercell: string; family: string;
  fixed_bottom_layers?: number | null; encut_ev?: number | null; bulk_reference: string; workdirs: string[]};
type Reference = {workdir: string; formula?: string; energy_ev_per_atom?: number; encut_ev?: number; reason?: string};
type Result = {rows: Row[]; root: string; counts: Record<string, number>; files: {csv: string; json: string};
  surface_energy?: {series: Series[]; references: Reference[]}};
type Task = {status: string; result?: Result; error?: string};
type Metric = 'surface_energy_j_per_m2' | 'excess_energy_ev_per_atom';
const metrics = {
  surface_energy_j_per_m2: {title: '双面平均表面能', unit: 'J/m²', color: '#11786e'},
  excess_energy_ev_per_atom: {title: '每个 slab 原子的过剩能', unit: 'eV/atom', color: '#7053a0'},
};
const statusText: Record<string, string> = {CONVERGED:'已收敛', NOT_STARTED:'未开始', MISSING_INPUTS:'缺少输入',
  FAILED:'失败', RUNNING_OR_UNKNOWN:'未确认收敛'};
const issues: Record<string, string> = {slab_unconverged:'尚无收敛的 slab 结果', missing_e0:'缺少有效 VASP E₀',
  slab_unreadable:'无法读取 slab 结构', invalid_area:'表面面积无效', slab_composition_changed:'弛豫前后组成不一致',
  bulk_required:'请选择收敛的体相参考', slab_as_bulk:'选择的参考是表面 slab', bulk_unusable:'体相参考缺少结构或 E₀',
  bulk_unconverged:'体相参考未确认收敛', no_bulk_directory:'体相目录不存在',
  not_stoichiometric:'slab 与体相化学计量不同，需对各元素使用化学势', encut_mismatch:'体相与 slab 的 ENCUT 不一致',
  encut_unverified:'有一侧未记录 ENCUT，请核对计算设置'};
const fmt = (n: unknown, digits = 6) => typeof n === 'number' && Number.isFinite(n)
  ? n.toLocaleString('zh-CN', {maximumFractionDigits: digits, useGrouping: false}) : '—';

function DirectoryValue({serverId, value, onChange, base, label}: {
  serverId?: string; value?: string; onChange?: (value: string) => void; base: string; label: string;
}) {
  return <Space direction="vertical" style={{width:'100%'}} size={6}>
    <Input aria-label={label} allowClear value={value || ''} onChange={e=>onChange?.(e.target.value)}
      onBlur={e=>onChange?.(e.target.value.trim())} placeholder={base}/>
    {serverId&&<RemoteDirectoryPicker serverId={serverId} value={value || base} onChange={onChange}/>}
  </Space>;
}

export function SurfaceConvergenceParameters({projectRoot, serverId}: {projectRoot?: string; serverId?: string}) {
  const root = (projectRoot || '.').replaceAll('\\','/').replace(/\/$/,'');
  return <>
    <Form.Item name="root" label="表面计算目录" extra="留空时扫描当前项目的 generated/surface。也可指定某个晶面或终止的目录。">
      <DirectoryValue label="表面计算目录" serverId={serverId} base={`${root}/generated/surface`}/>
    </Form.Item>
    <Form.Item name="bulk_reference" label="体相参考计算目录"
      extra="选择含收敛结果的同一材料体相目录。留空时尝试使用项目内生成 slab 时所用的体相文件所在目录。">
      <DirectoryValue label="体相参考计算目录" serverId={serverId} base={`${root}/inputs/bulk`}/>
    </Form.Item>
  </>;
}

function EnergyChart({rows, metric, active, onSelect}: {rows: Row[]; metric: Metric; active?: string; onSelect: (row: Row) => void}) {
  const {title, unit, color} = metrics[metric];
  const points = rows.flatMap(row=>typeof row[metric] === 'number' && typeof row.actual_detected_layers === 'number'
    ? [{row, layers:row.actual_detected_layers, value:row[metric]}] : []);
  if (!points.length) return null;
  const layers = [...new Set(points.map(p=>p.layers))].sort((a,b)=>a-b);
  const lo = Math.min(...points.map(p=>p.value));
  const hi = Math.max(...points.map(p=>p.value));
  const pad = (hi-lo)*.14 || Math.max(Math.abs(hi)*.04,.001);
  const left = 96, right = 622, top = 16, bottom = 181;
  const lx = layers[0], hx = layers.at(-1)!;
  const x = (layer: number) => (left+right)/2 + (layer-(lx+hx)/2) / (hx-lx || 1) * (right-left-28);
  const y = (value: number) => bottom-(bottom-top)*(value-lo+pad)/(hi-lo+2*pad);
  const ticks = [0,1,2,3,4].map(i=>lo-pad+(hi-lo+2*pad)*i/4);
  const xTicks = layers.filter((_,i)=>i%Math.ceil(layers.length/7)===0 || i===layers.length-1);
  return <div className="surface-energy-chart"><h4>{title} <small>{unit}</small></h4>
    <svg viewBox="0 0 640 228" role="group" aria-label={`${title}随层数变化`}>
      {ticks.map(value=><g key={value}><line x1={left} x2={right} y1={y(value)} y2={y(value)}/>
        <text x={left-9} y={y(value)+4} textAnchor="end">{fmt(value,Math.min(10,Math.max(4,2-Math.floor(Math.log10(pad)))))}</text></g>)}
      {xTicks.map(layer=><g key={layer}><line x1={x(layer)} x2={x(layer)} y1={top} y2={bottom}/>
        <text x={x(layer)} y={bottom+18} textAnchor="middle">{layer}</text></g>)}
      <text x={(left+right)/2} y="225" textAnchor="middle">原子层数</text>
      {layers.length===points.length&&points.length>1&&<polyline fill="none" stroke={color} strokeWidth="2"
        points={points.map(p=>`${x(p.layers)},${y(p.value)}`).join(' ')}/>}
      {points.map(p=><g key={p.row.workdir} role="button" tabIndex={0} aria-pressed={p.row.workdir===active}
        aria-label={`${p.layers} 层，${fmt(p.value)} ${unit}`} onClick={()=>onSelect(p.row)}
        onKeyDown={e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();onSelect(p.row);}}}>
        <title>{`${p.layers} 层 · ${fmt(p.value)} ${unit}\n${p.row.relative_workdir}`}</title>
        <circle fill="transparent" cx={x(p.layers)} cy={y(p.value)} r="12"/>
        <circle fill={color} stroke={p.row.workdir===active?'#193936':'white'} strokeWidth="2"
          cx={x(p.layers)} cy={y(p.value)} r={p.row.workdir===active?7:5}/>
      </g>)}
    </svg>
  </div>;
}

export default function SurfaceConvergenceResult({task, projectId, projectRoot, onBrowse}: {
  task: Task; projectId: string; projectRoot: string; onBrowse: (path: string) => void;
}) {
  const [selectedSeries, setSelectedSeries] = useState<string>();
  const [active, setActive] = useState<string>();
  const [onlySeries, setOnlySeries] = useState(false);
  if (task.status !== 'succeeded' || !task.result) return ['queued','running'].includes(task.status)
    ? <Space><Spin size="small"/>正在核查 VASP 收敛与体相参考…</Space>
    : <Alert type="error" showIcon message={task.error || '收敛检查未完成'}/>;
  const result = task.result;
  const series = result.surface_energy?.series || [];
  const group = series.find(item=>item.id===selectedSeries) || series[0];
  const byPath = new Map(result.rows.map(row=>[row.workdir,row]));
  const points = group?.workdirs.flatMap(path=>{const row=byPath.get(path);return row?[row]:[];}) || [];
  const reference = result.surface_energy?.references.find(item=>item.workdir===group?.bulk_reference);
  const selected = points.find(row=>row.workdir===active) || points.at(-1);
  const last = points.at(-1);
  const previous = points.at(-2);
  const delta = last && previous && last.actual_detected_layers!==previous.actual_detected_layers
    ? Math.abs(last.surface_energy_j_per_m2!-previous.surface_energy_j_per_m2!) : undefined;
  const available = result.rows.filter(row=>row.surface_energy_series).length;
  const directory = (path: string) => path.replaceAll('\\','/');
  const projectPath = directory(projectRoot).replace(/\/$/,'');
  const download = (path: string) => directory(path).startsWith(projectPath+'/')
    ? `/api/projects/${projectId}/download?${new URLSearchParams({path})}` : undefined;
  return <article className="surface-results surface-convergence">
    <header><h2>表面计算收敛检查</h2><Space wrap>{(['csv','json'] as const).map(format=>download(result.files[format])&&
      <Button key={format} size="small" href={download(result.files[format])}>下载 {format.toUpperCase()}</Button>)}</Space></header>
    <Typography.Paragraph copyable className="workspace-path">{result.root}</Typography.Paragraph>
    <div className="surface-facts">
      <div><small>检查算例</small><strong>{result.rows.length}</strong></div>
      <div><small>VASP 已收敛</small><strong>{result.counts.CONVERGED || 0}</strong></div>
      <div><small>可计算表面能</small><strong>{available}</strong><small>{series.length} 组可比结构</small></div>
    </div>
    <section>
      <div className="surface-energy-heading"><h3>表面能随层数变化</h3>{group&&<Select aria-label="选择晶面系列" value={group.id}
        showSearch optionFilterProp="label" onChange={value=>{setSelectedSeries(value);setActive(undefined);}}
        options={series.map(item=>({value:item.id,label:`${item.id} · ${item.formula} (${item.hkl || '未知'}) · 终止 ${item.termination || '—'} · ${item.supercell} · 固定 ${item.fixed_bottom_layers ?? '—'} 层`}))}/>}</div>
      {group ? <>
        <div className="surface-energy-reference"><span>体相 E₀ <b>{fmt(reference?.energy_ev_per_atom)} eV/atom</b></span>
          <span>体相 ENCUT <b>{fmt(reference?.encut_ev,2)} eV</b></span><span>slab ENCUT <b>{fmt(group.encut_ev,2)} eV</b></span>
          {delta!==undefined&&<span>最后两种厚度差值 <b>{fmt(delta)} J/m²</b></span>}
        </div>
        <Typography.Paragraph copyable className="workspace-path">{group.bulk_reference}</Typography.Paragraph>
        {points.some(row=>row.surface_energy_reason==='encut_unverified')&&<Alert type="warning" showIcon message={issues.encut_unverified}/>}
        {points.length===1&&<Alert type="info" showIcon message="当前系列只有一个有效厚度。至少有两个厚度才能观察变化趋势。"/>}
        <div className="surface-energy-charts">{(Object.keys(metrics) as Metric[]).map(metric=>
          <EnergyChart key={metric} rows={points} metric={metric} active={selected?.workdir} onSelect={row=>setActive(row.workdir)}/>)}</div>
        {selected&&<p className="surface-energy-selection"><b>{selected.actual_detected_layers} 层</b> · {fmt(selected.surface_energy_j_per_m2)} J/m² · {fmt(selected.excess_energy_ev_per_atom)} eV/atom · {selected.n_atoms} 个原子</p>}
      </> : <Empty image={Empty.PRESENTED_IMAGE_SIMPLE} description={result.rows.length ? '当前没有可绘制的表面能。请查看下方明细。' : '所选路径中没有表面算例。'}/>}
      <details className="surface-energy-formula" open><summary>计算公式与适用条件</summary>
        <p>ΔE = E₀(slab) − N × E₀(bulk)/N<sub>bulk</sub>。A = |a × b| 是单面面积，γ = ΔE/(2A)，1 eV/Å² = 16.02176634 J/m²。</p>
        <p>每原子过剩能为 ΔE/N，N 是整个 slab 的原子数。两面等价时，γ 可视为单面的表面能；两面不等价时，γ 表示两面的平均。</p>
      </details>
    </section>
    <section><div className="surface-energy-heading"><h3>逐算例明细</h3>
      {group&&<Select aria-label="明细范围" value={onlySeries?'series':'all'} onChange={value=>setOnlySeries(value==='series')}
        options={[{value:'all',label:'全部算例'},{value:'series',label:'当前晶面系列'}]}/>}</div>
      <Table size="small" rowKey="workdir" dataSource={onlySeries?points:result.rows} scroll={{x:1100}}
        rowClassName={row=>row.workdir===selected?.workdir?'surface-chosen':''}
        pagination={{defaultPageSize:10, showSizeChanger:true, pageSizeOptions:[10,20,50]}} columns={[
          {title:'算例',key:'workdir',width:177,render:(_,r)=><Button type="link" size="small" title={r.workdir} onClick={()=>onBrowse(r.workdir)}>
            {[r.surface_energy_series,r.formula,r.surface_hkl, r.termination_index?`#${r.termination_index}`:''].filter(Boolean).join(' · ')||'查看目录'}</Button>},
          {title:'层数 / 固定底层',key:'layers',width:132,render:(_,r)=>`${r.actual_detected_layers || r.requested_layers || '—'} / ${r.fixed_bottom_layers ?? '—'}`},
          {title:'原子数',key:'atoms',render:(_,r)=>r.n_atoms||'—'},
          {title:'单面面积 (Å²)',key:'area',render:(_,r)=>fmt(r.area_a2,4)},
          {title:'slab E₀ (eV)',key:'energy',render:(_,r)=>fmt(r.energy_e0_ev)},
          {title:'γ (J/m²)',key:'gamma',render:(_,r)=><b>{fmt(r.surface_energy_j_per_m2)}</b>},
          {title:'ΔE/N (eV/atom)',key:'per_atom',render:(_,r)=><b>{fmt(r.excess_energy_ev_per_atom)}</b>},
          {title:'状态 / 说明',key:'status',width:218,render:(_,r)=><>
            <Tag color={r.status==='CONVERGED'?'green':r.status==='FAILED'?'red':undefined} title={r.reason}>{statusText[r.status]||r.status}</Tag>
            {r.surface_energy_reason&&<small className="surface-energy-reason">{issues[r.surface_energy_reason] || r.surface_energy_reason}</small>}
          </>},
        ]}/>
    </section>
  </article>;
}
