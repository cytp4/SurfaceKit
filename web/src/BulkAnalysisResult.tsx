import {useId,useMemo,useState} from 'react';
import {Alert,Button,Collapse,Empty,Segmented,Space,Table,Tag,Typography} from 'antd';
import {DownloadOutlined} from '@ant-design/icons';
import StructureEditor from './StructureEditor';
import BulkStructureList from './BulkStructureList';
import './bulk-analysis.css';

const bases = [
  {id:'input',label:'输入晶胞',color:'#137a71'},
  {id:'primitive',label:'标准原胞',color:'#6655a3'},
  {id:'conventional',label:'惯用晶胞',color:'#a06a24'},
] as const;
type Basis = typeof bases[number]['id'];
type Cell = {
  formula:string; num_atoms:number; volume:number;
  lattice_lengths:Record<'a'|'b'|'c',number>;
  lattice_angles:Record<'alpha'|'beta'|'gamma',number>;
  lattice_vectors:Record<'a'|'b'|'c',number[]>;
};
type RecordRow = Partial<Record<`${Basis}_cell`,Cell|null>> & {
  poscar:string; formula:string; reduced_formula?:string; num_atoms:number; elements:string;
  space_group_symbol?:string; space_group_number?:number|string; crystal_system?:string; lattice_type?:string;
  cell_type_estimate?:string; supercell_multiplier_vs_primitive?:number;
  symprec?:number; symmetry_warning?:string;
  min_bond_length?:number|null; max_bond_length?:number|null; nearest_neighbor_cutoff?:number|null;
  angle_count?:number; mean_angle?:number|null;
  nearest_bonds?:{pair:string;length:number}[];
};
type Result = {records:RecordRow[]; files?:{csv?:string;text?:string}; cell_snapshots?:boolean};
type Choice = typeof bases[number] & {cell:Cell};

const systems:Record<string,string> = {
  cubic:'立方',tetragonal:'四方',orthorhombic:'正交',hexagonal:'六方',
  trigonal:'三方',rhombohedral:'菱方',monoclinic:'单斜',triclinic:'三斜',unknown:'未识别',
};
const cellTypes:Record<string,string> = {
  primitive_cell:'原胞',conventional_cell:'惯用晶胞',
  'primitive_cell+conventional_cell':'原胞与惯用晶胞重合',unknown:'未识别',
};
const metrics = [
  {id:'a',label:'a',unit:'Å',value:(c:Cell)=>c.lattice_lengths.a},
  {id:'b',label:'b',unit:'Å',value:(c:Cell)=>c.lattice_lengths.b},
  {id:'c',label:'c',unit:'Å',value:(c:Cell)=>c.lattice_lengths.c},
  {id:'alpha',label:'α',unit:'°',value:(c:Cell)=>c.lattice_angles.alpha},
  {id:'beta',label:'β',unit:'°',value:(c:Cell)=>c.lattice_angles.beta},
  {id:'gamma',label:'γ',unit:'°',value:(c:Cell)=>c.lattice_angles.gamma},
  {id:'volume',label:'体积',unit:'Å³',value:(c:Cell)=>c.volume},
  {id:'atoms',label:'原子数',unit:'个',value:(c:Cell)=>c.num_atoms},
];
const chartSections = [
  {id:'lengths',label:'边长',unit:'Å',fields:metrics.slice(0,3)},
  {id:'angles',label:'夹角',unit:'°',fields:metrics.slice(3,6)},
  {id:'volume',label:'体积',unit:'Å³',fields:metrics.slice(6,7)},
] as const;
type ChartMode = 'all'|typeof chartSections[number]['id'];
const format = (n:unknown, digits=4) => typeof n==='number'&&Number.isFinite(n)?n.toLocaleString('en-US',{
  maximumFractionDigits:digits,useGrouping:false,
}):'—';
const crystalSystem = (text?:string) => systems[text||'unknown']||text;

function CellChart({cells,basis,onBasis}:{cells:Choice[];basis:Basis;onBasis:(basis:Basis)=>void}) {
  const [mode,setMode]=useState<ChartMode>('all');
  const chartId=useId();
  const focused=chartSections.find(section=>section.id===mode);
  const sections=focused?[focused]:chartSections;
  const maximum=focused?Math.max(...cells.flatMap(cell=>focused.fields.map(metric=>metric.value(cell.cell)))):0;
  return <section className="bulk-analysis-card bulk-cell-chart">
    <div className="bulk-analysis-section-head"><h3>晶胞参数对比</h3>
      <Segmented size="small" aria-label="对比图参数" value={mode} onChange={setMode}
        options={[{value:'all',label:'全部'},...chartSections.map(({id,label})=>({value:id,label}))]}/>
    </div>
    {focused&&<div className="bulk-chart-scale">共用刻度 0–{format(maximum,3)} {focused.unit}</div>}
    <div className="bulk-chart-cells">
      {cells.map(({id,label,color,cell})=><button type="button" key={id} className="bulk-chart-cell"
        aria-label={label} aria-pressed={basis===id} aria-describedby={`${chartId}-${id}`} onClick={()=>onBasis(id)}>
        <span className="bulk-chart-cell-title">
          <i style={{backgroundColor:color}}/><b>{label}</b>
          {basis===id&&<small aria-hidden="true">当前查看</small>}
        </span>
        <span className="bulk-chart-cell-sections" id={`${chartId}-${id}`}>
          {sections.map(section=><span key={section.id} className="bulk-chart-cell-section">
            {(!focused||section.id==='volume')&&<span className="bulk-chart-section-label">{section.label}（{section.unit}）</span>}
            <span className={focused?'bulk-chart-readouts bulk-chart-bars':'bulk-chart-readouts'}>
              {section.fields.map(metric=>{
                const value=metric.value(cell);
                return <span className="bulk-chart-metric" key={metric.id}>
                  {(focused||metric.id!=='volume')&&<span>{metric.id==='volume'?'V':metric.label}</span>}
                  {focused&&<span aria-hidden="true" className="bulk-chart-track">
                    <span style={{width:`${maximum>0?100*value/maximum:0}%`,backgroundColor:color}}/>
                  </span>}
                  <strong>{format(value,3)}</strong>
                </span>;
              })}
            </span>
          </span>)}
        </span>
      </button>)}
    </div>
  </section>;
}

export default function BulkAnalysisResult({result,projectId,projectName,projectRoot,taskId}:{
  result:Result;projectId:string;projectName:string;projectRoot:string;taskId:string;
}) {
  // A finished analysis is immutable, even while the task list polls.
  const [report]=useState(result);
  const [index,setIndex]=useState(0),[basis,setBasis]=useState<Basis>('input');
  const record=report.records[index];
  const cells=useMemo(()=>bases.flatMap(base=>{
    const cell=record?.[`${base.id}_cell`];
    return cell?[{...base,cell}]:[];
  }),[record]);
  const active=cells.find(cell=>cell.id===basis)||cells[0];
  if(!record)return <Empty description="本次分析没有可展示的结构记录"/>;

  const normalizedRoot=projectRoot.replace(/\\/g,'/').replace(/\/$/,'');
  const downloads=([{label:'下载 CSV',path:report.files?.csv},{label:'下载文本报告',path:report.files?.text}])
    .filter(file=>file.path?.replace(/\\/g,'/').startsWith(normalizedRoot+'/'));
  const standardCount=record.primitive_cell?.num_atoms||0;
  const ratio=active&&standardCount?active.cell.num_atoms/standardCount:0;
  const fold=Number.isInteger(ratio)?ratio:0;
  const cellKind=cellTypes[record.cell_type_estimate||'unknown']||
    (record.supercell_multiplier_vs_primitive? `输入胞为原胞的 ${record.supercell_multiplier_vs_primitive} 倍`:'非原胞');
  const batch=report.records.length>1;
  return <div className="bulk-analysis">
    <div className="bulk-analysis-header">
      <div className="bulk-analysis-subtitle">晶格与对称性 · {report.records.length} 个结构</div>
      <Space wrap>{downloads.map(file=><Button size="small" key={file.path} icon={<DownloadOutlined/>}
        href={`/api/projects/${projectId}/download?path=${encodeURIComponent(file.path!)}`}>{file.label}</Button>)}</Space>
    </div>
    <div className={batch?'bulk-analysis-content bulk-analysis-batch':'bulk-analysis-content'}>
    {batch&&<BulkStructureList records={report.records} activeIndex={index} onSelect={next=>{
      if(next!==index){setIndex(next);setBasis('input');}
    }}/>}
    <div className="bulk-analysis-detail" aria-label="所选 POSCAR 的分析结果">
    <div className="bulk-analysis-top">
      <h2>{record.reduced_formula||record.formula}<Tag>{cellKind}</Tag></h2>
      {batch&&<span className="bulk-analysis-caption">当前查看 #{index+1}</span>}
    </div>
    <Typography.Paragraph className="bulk-analysis-source" copyable={{text:record.poscar}}
      ellipsis={{rows:1,expandable:true,symbol:'展开路径',tooltip:record.poscar}}>{record.poscar}</Typography.Paragraph>
    <dl className="bulk-analysis-facts">
      <div><dt>空间群</dt><dd>{record.space_group_symbol==='unknown'?'未识别':record.space_group_symbol||'—'}
        {typeof record.space_group_number==='number'&&<small> No. {record.space_group_number}</small>}</dd></div>
      <div><dt>晶系</dt><dd>{crystalSystem(record.crystal_system)}</dd></div>
      <div><dt>输入原子数</dt><dd>{record.num_atoms}<small> 个</small></dd></div>
      <div><dt>对称容差</dt><dd>{format(record.symprec,6)}<small> Å</small></dd></div>
    </dl>
    {record.symmetry_warning&&<Alert type="warning" showIcon message="标准晶胞识别未完成" description={record.symmetry_warning}/>}
    {active&&<>
      <section className="bulk-analysis-card">
        <div className="bulk-analysis-section-head"><h3>晶体结构</h3>
          <Segmented size="small" aria-label="选择示意晶胞" value={active.id} onChange={setBasis}
            options={cells.map(cell=>({value:cell.id,label:cell.label}))}/></div>
        <StructureEditor key={`${index}-${active.id}`} projectId={projectId} projectName={projectName}
          path={record.poscar} workflow="03" cell={{task:taskId,record:index,basis:active.id,label:active.label,fold}}/>
      </section>
      <CellChart cells={cells} basis={active.id} onBasis={setBasis}/>
    <section className="bulk-analysis-card">
      <div className="bulk-analysis-section-head"><h3>晶格参数</h3><Tag>{record.elements}</Tag></div>
      <Table size="small" pagination={false} rowKey="id" dataSource={metrics} scroll={{x:400}}
        columns={[{title:'参数',key:'metric',render:(_,m)=>`${m.label}（${m.unit}）`},
          ...cells.map(cell=>({title:cell.label,key:cell.id,align:'right' as const,
            onCell:()=>({className:cell.id===active.id?'bulk-active-cell':''}),
            render:(_:unknown,m:typeof metrics[number])=>format(m.value(cell.cell),m.id==='atoms'?0:6),
          }))]}/>
      <div className="bulk-analysis-vectors"><strong>{active.label}基矢（Å）</strong>
        <Typography.Paragraph copyable={{text:['a','b','c'].map(axis=>active.cell.lattice_vectors[axis as 'a'|'b'|'c'].join(' ')).join('\n')}}>
          {(['a','b','c'] as const).map(axis=><span key={axis}>{axis} = [{active.cell.lattice_vectors[axis].map(v=>format(v,8)).join(', ')}]</span>)}
        </Typography.Paragraph></div>
    </section></>}
    <Collapse items={[
      {key:'distances',label:'输入晶胞的原子对距离',children:record.nearest_bonds?.length?
        <><p>最短 {format(record.min_bond_length)} Å · 最长 {format(record.max_bond_length)} Å
          {!!record.angle_count&&` · 平均夹角 ${format(record.mean_angle,2)}°（${record.angle_count} 项）`}</p>
          <Table size="small" rowKey="index" pagination={{pageSize:5,hideOnSinglePage:true}}
            dataSource={record.nearest_bonds.map((pair,i)=>({...pair,index:i}))}
            columns={[{title:'元素对',dataIndex:'pair'},{title:'距离（Å）',dataIndex:'length',render:value=>format(value)}]}/></>:
        <p>本次分析未给出晶胞内不同原子编号之间的距离。单原子原胞的周期邻居不在此统计中。</p>},
    ]}/>
    </div></div>
    <Collapse items={[{key:'json',label:'原始分析结果 JSON',children:<pre>{JSON.stringify(report,null,2)}</pre>}]}/>
  </div>;
}
