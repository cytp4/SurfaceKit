import {useEffect,useMemo,useState} from 'react';
import type {ReactNode} from 'react';
import {Alert,Button,Checkbox,Collapse,Empty,Input,Select,Space,Spin,Table,Tag,Typography} from 'antd';
import {api,formatBytes} from './api';
import {bulkSourceKey} from './BulkSources';
import StructureEditor from './StructureEditor';
import SymmetryDiagram,{formatUV,latticeMetric,wrapUV,type Metric,type OverlayPoint,type UV} from './SymmetryDiagram';
import {symmetryOperations} from './SymmetryParameters';
import './symmetry-results.css';

type Row=Record<string,any>;
type Operation=keyof typeof symmetryOperations;
type Task={id:string;operation:Operation;status:string;parameters?:Row;result?:Row;error?:string};
type Configure=(operation:Operation,source:string,values:Row)=>void;
type GenerateAsu=(source:string,values:Row)=>Promise<Task|undefined>;
type Project={id:string;name:string;root:string;referenceRoots?:string[]};
const rows=(value:unknown):Row[]=>Array.isArray(value)?value:[];
const nameOf=(path:string)=>path.replaceAll('\\','/').split('/').at(-1)||path;
const dirOf=(path:string)=>path.replaceAll('\\','/').split('/').slice(0,-1).join('/')||'.';
const at=(directory:unknown,file:string)=>typeof directory==='string'&&directory?directory+'/'+file:undefined;
const numeric=(value:unknown,unit='')=>typeof value==='number'&&Number.isFinite(value)?Number(value.toFixed(5)).toLocaleString('zh-CN',{maximumFractionDigits:5})+unit:'—';
const fraction=(value?:number)=>typeof value==='number'?`${(100*value).toFixed(3)}%`:'—';
const downloadURL=(id:string,path:string)=>`/api/projects/${id}/download?`+new URLSearchParams({path});
const isMetric=(data:Row,parameters:Row)=> (data.analysis_basis||data.bundle?.analysis_basis||parameters.analysis_basis)==='input_cell_metric';
const verdict=(value:unknown)=>value===true?<Tag color="green">通过</Tag>:value===false?<Tag color="volcano">未通过</Tag>:<Tag>未核验</Tag>;
const poolNames:Row={physical_sites:'基底高对称位点',fixed_spacing_grid:'等间距自由网格',physical_snap_grid:'网格吸附到真实位点',lattice_aligned_grid:'晶格对齐网格'};
const countsPage={pageSize:12,showSizeChanger:false,hideOnSinglePage:true};

function Metrics({values}:{values:[string,ReactNode][]}){
  return <div className="symmetry-metrics">{values.map(([label,value])=><div key={label}><span>{label}</span><strong>{value??'—'}</strong></div>)}</div>;
}
function Bars({title,values}:{title:string;values:[string,number][]}){
  if(!values.length)return null;
  const max=Math.max(1,...values.map(([,value])=>value));
  return <section className="symmetry-section"><h3>{title}</h3><div className="symmetry-bars">{values.map(([label,value])=>
    <div key={label}><span>{label}</span><div aria-hidden="true"><i style={{width:`${100*value/max}%`}}/></div><b>{value.toLocaleString()}</b></div>)}</div></section>;
}
function Downloads({project,files}:{project:string;files:[string,string|undefined][]}){
  return <Space size={6} wrap>{files.filter(([,path])=>path).map(([label,path])=>
    <Button key={label} size="small" href={downloadURL(project,path!)} download={nameOf(path!)}>{label}</Button>)}</Space>;
}
function ArtifactImage({project,path}:{project:string;path:string}){
  const [image,setImage]=useState<{url?:string;error?:string}>();
  useEffect(()=>{
    const request=new AbortController();
    let url:string|undefined;
    setImage(undefined);
    fetch(downloadURL(project,path),{signal:request.signal}).then(async response=>{
      if(!response.ok)throw new Error(`图件读取失败 (${response.status})`);
      const bytes=await response.arrayBuffer();
      if(request.signal.aborted)return;
      url=URL.createObjectURL(new Blob([bytes],{type:/\.svg$/i.test(path)?'image/svg+xml':'image/png'}));
      setImage({url});
    }).catch(error=>{if(!request.signal.aborted)setImage({error:error.message});});
    return ()=>{request.abort();if(url)URL.revokeObjectURL(url);};
  },[project,path]);
  return image?.url?<img className="symmetry-artifact-image" src={image.url} alt={nameOf(path)}/>:
    image?.error?<Alert type="warning" message={image.error}/>:<Spin size="small"/>;
}
function useCell(project:Project,path?:string){
  const [cell,setCell]=useState<{path:string;lattice:number[][];atoms:Row[]}|null>(null);
  useEffect(()=>{
    if(!path)return;
    let active=true;
    const key=bulkSourceKey(path,project.root);
    const reference=project.referenceRoots?.findIndex(root=>key.startsWith(bulkSourceKey(root,project.root)+'/'))??-1;
    const source=key.startsWith(bulkSourceKey(project.root,project.root)+'/')||reference<0?'project':`reference-${reference}`;
    api(`/projects/${project.id}/structure?`+new URLSearchParams({path,source})).then(data=>{
      if(active)setCell({path,lattice:data.lattice,atoms:data.atoms});
    }).catch(()=>{if(active)setCell(null);});
    return ()=>{active=false;};
  },[project.id,project.root,project.referenceRoots,path]);
  return cell?.path===path?cell:null;
}
function surfacePoints(atoms:Row[],selected?:number[]):OverlayPoint[]{
  if(selected)return selected.flatMap(index=>{
    const atom=atoms[index];
    return atom?[{uv:wrapUV(atom.fractional),label:`#${atom.index} ${atom.element}`}]:[];
  });
  return atoms.map(atom=>({uv:wrapUV(atom.fractional),label:`#${atom.index} ${atom.element}`}));
}
const family:Row={hexagonal:'六角',square:'正方',oblique:'斜方',rectangular:'矩形',centered_rectangular:'有心矩形'};
const category:Row={analysis:'平面群分析',asu:'不对称单元',subgroups:'同胞子群',seeds:'ASU 种子',structures:'对称吸附批次',
  free_grid_fragment_structures:'自由网格批次',poscars:'POSCAR 结构',pngs:'PNG 图件',svgs:'SVG 图件'};
const recordTypes:Row={analyze:'平面群分析',asymmetric_unit:'不对称单元',subgroups:'同胞子群',
  asu_exhaustive_search:'ASU 种子',generate_asu_grid_adsorption:'自由网格吸附',summarize:'产物汇总',adsorption_generation:'对称吸附'};

function GroupAnalysis({data,metric,points,project,parameters,onConfigure,onUseSupercell,onGenerateAsu,onOpenAsu}:{
  data:Row;metric?:Metric;points:OverlayPoint[];project:Project;parameters:Row;onConfigure:Configure;onUseSupercell?:(path:string)=>void;
  onGenerateAsu:GenerateAsu;onOpenAsu:(task:Task)=>void;
}){
  const inputCell=isMetric(data,parameters);
  const [confirmedOnly,setConfirmedOnly]=useState(false);
  const [chosen,setChosen]=useState(data.recommended_group||data.recommended_parent_group);
  const [previews,setPreviews]=useState<Record<string,Task>>({});
  const [launching,setLaunching]=useState(false);
  const [pollIssue,setPollIssue]=useState('');
  const candidates=rows(data.candidate_results),display=candidates.filter(row=>!confirmedOnly||row.confirmed);
  const match=candidates.find(row=>row.group===chosen);
  const source=data.source_poscar||parameters.source;
  const supercell=data.supercell;
  const groups=candidates.filter(row=>inputCell||row.confirmed).map(row=>row.group);
  const groupParameters={
    analysis_basis:data.analysis_basis||'atomic_primitive',parent_group:chosen,atom_scope:parameters.atom_scope,top_layers:parameters.top_layers,
    elements:parameters.elements,layer_tolerance_A:parameters.layer_tolerance_A,xy_tolerance_A:parameters.xy_tolerance_A,z_tolerance_A:parameters.z_tolerance_A,
  };
  const preview=previews[chosen];
  const previewPending=preview?.status==='queued'||preview?.status==='running';
  const bundle=preview?.status==='succeeded'?preview.result?.bundle:undefined;
  const asu=bundle?.asymmetric_unit;
  useEffect(()=>{
    setPollIssue('');
    if(!previewPending||!preview?.id)return;
    let active=true;
    let timer:ReturnType<typeof setTimeout>;
    const poll=async()=>{
      try{
        const latest:Task=await api(`/projects/${project.id}/tasks/${preview.id}`);
        if(!active)return;
        setPollIssue('');
        setPreviews(previous=>({...previous,[chosen]:latest}));
        if(latest.status!=='queued'&&latest.status!=='running')return;
      }catch{
        if(!active)return;
        setPollIssue('等待后台返回 ASU，可在任务与结果中查看进度。');
      }
      timer=setTimeout(poll,900);
    };
    timer=setTimeout(poll,350);
    return ()=>{active=false;clearTimeout(timer);};
  },[chosen,preview?.id,previewPending,project.id]);
  async function generate(origin?:UV){
    setLaunching(true);
    try{
      const started=await onGenerateAsu(source,{...groupParameters,...(origin?{symmetry_origin:origin}:{})});
      if(started)setPreviews(previous=>({...previous,[chosen]:started}));
    }finally{setLaunching(false);}
  }
  return <>
    {supercell?.enabled&&<section className="symmetry-section" aria-label="已用于分析的表面超胞">
      <h3>已用于分析的表面超胞</h3>
      <Metrics values={[[ '超胞',supercell.label],['面积倍数',Math.abs(supercell.determinant)],
        ['实际应用矩阵',supercell.matrix2d?.map((row:number[])=>row.join(' ')).join(' / ')]]}/>
      {parameters.source&&<Typography.Paragraph className="symmetry-path" copyable={{text:parameters.source}}>原始结构 {parameters.source}</Typography.Paragraph>}
      {data.source_poscar&&<Space wrap>
        {onUseSupercell&&<Button size="small" onClick={()=>onUseSupercell(data.source_poscar)}>用此超胞作为输入</Button>}
        <Downloads project={project.id} files={[[ '超胞 POSCAR',data.source_poscar]]}/>
      </Space>}
    </section>}
    <Metrics values={[[ '表面晶格', family[metric?.family||'']||metric?.family],
      ['a × b',metric?`${numeric(metric.a_A)} × ${numeric(metric.b_A)} Å`:undefined],
      ['面内夹角',numeric(metric?.angle_deg,'°')],['平移 coset 数',data.input_cell_multiplicity??data.translation_cosets?.length]]}/>
    <div className="symmetry-split symmetry-analysis-split">
      <div className="symmetry-inline-asu">
        <div className="symmetry-tools" aria-live="polite">
          <h3>{asu?`${chosen} · 不对称单元`:'表面顶视图'}</h3>
          {asu&&<Tag color={asu.area_validation_passed?'green':'orange'}>ASU 占面胞 {fraction(asu.area_fraction)}</Tag>}
          {(launching||previewPending)&&<Space size="small"><Spin size="small"/>生成 ASU…</Space>}
        </div>
        <SymmetryDiagram metric={metric} atoms={points} asu={asu} operations={bundle?.operations}
          features={bundle?.symmetry_elements} origin={bundle?.symmetry_origin_frac||bundle?.analysis_result?.origin_frac}
          onOrigin={inputCell&&asu&&!previewPending&&!launching?uv=>void generate(uv):undefined}/>
        {pollIssue&&previewPending&&<Alert type="info" message={pollIssue}/>}
        {preview&&!previewPending&&!bundle&&<Alert type="warning" message={preview.error||'没有收到可绘制的 ASU 结果。'}/>}
      </div>
      <section className="symmetry-section"><h3>{inputCell?'度规允许的群':'原子排列核验'}</h3>
        {!inputCell&&<Checkbox checked={confirmedOnly} onChange={event=>setConfirmedOnly(event.target.checked)}>只显示核验通过的群</Checkbox>}
        <Table size="small" rowKey="group" dataSource={display} pagination={false} scroll={{y:360}}
          rowClassName={row=>row.group===chosen?'symmetry-selected':''} columns={[
            {title:'平面群',key:'group',render:(_,row)=><Button type="link" size="small" onClick={()=>setChosen(row.group)}>{row.group}</Button>},
            {title:'操作数',dataIndex:'operation_count'},
            inputCell?{title:'原子核验',key:'audit',render:()=>verdict(undefined)}:{title:'原子核验',dataIndex:'confirmed',render:verdict},
            ...(!inputCell?[{title:'最大残差 (Å)',key:'residual',render:(_:unknown,row:Row)=>numeric(row.max_residual_A)}]:[]),
          ]}/>
        {match&&<Space wrap>
          {!asu&&<Button size="small" type="primary" loading={launching||previewPending}
            disabled={!source||!inputCell&&!match.confirmed} onClick={()=>void generate()}>生成 {chosen} 的 ASU</Button>}
          {asu&&<Button size="small" type="primary" onClick={()=>onOpenAsu(preview)}>查看 ASU 详情</Button>}
          {inputCell&&<Button size="small" onClick={()=>onConfigure('symmetry_subgroup',source,{...groupParameters,analysis_basis:'input_cell_metric',groups})}>查看同胞子群</Button>}
        </Space>}
        {!inputCell&&match&&!match.confirmed&&match.reason&&<p className="symmetry-detail">{match.reason}</p>}
      </section>
    </div>
    <Downloads project={project.id} files={[[ '分析 JSON',at(data.output_dir,'wallpaper_analysis.json')],['候选 CSV',data.candidates_csv||at(data.output_dir,'wallpaper_candidates.csv')],['顶视 PNG',data.visualization_png]]}/>
  </>;
}

function AsuResult({data,parameters,project,metric,points,onConfigure}:{
  data:Row;parameters:Row;project:Project;metric?:Metric;points:OverlayPoint[];onConfigure:Configure;
}){
  const [active,setActive]=useState<number>();
  const bundle=data.bundle||{},asu=bundle.asymmetric_unit,operations=rows(bundle.operations);
  const inputCell=isMetric(data,parameters),group=bundle.group||data.parent_group;
  const orbit=rows(bundle.atom_orbits).find(row=>row.orbit_id===active);
  const origin=bundle.symmetry_origin_frac||bundle.analysis_result?.origin_frac;
  const orientation=bundle.basis_orientation||parameters.basis_orientation;
  const source=data.source_poscar||parameters.source;
  function follow(op:Operation,uv=origin){
    onConfigure(op,source,{analysis_basis:inputCell?'input_cell_metric':'atomic_primitive',parent_group:group,wallpaper_group:group,
      ...(inputCell?{symmetry_origin:uv,basis_orientation:orientation}:{
        atom_scope:parameters.atom_scope,top_layers:parameters.top_layers,elements:parameters.elements,
        layer_tolerance_A:parameters.layer_tolerance_A,xy_tolerance_A:parameters.xy_tolerance_A,z_tolerance_A:parameters.z_tolerance_A,
      })});
  }
  return <>
    <Metrics values={[[ '平面群',group],['ASU 面积比例',fraction(asu?.area_fraction)],['理论面积比例',fraction(asu?.expected_area_fraction)],
      ['面积核验',verdict(asu?.area_validation_passed)],['面积',numeric(asu?.area_A2,' Å²')],['仿射操作',operations.length]]}/>
    <SymmetryDiagram metric={metric} asu={asu} operations={bundle.operations} atoms={points} features={bundle.symmetry_elements} origin={origin}
      seeds={rows(bundle.independent_atoms).map(row=>({uv:wrapUV(row.frac_coord),id:row.orbit_id,label:`#${row.index_1based} ${row.element}`}))}
      activeSeed={active} onSeed={setActive} orbit={orbit?.orbit_frac_2d} onOrigin={inputCell?uv=>follow('symmetry_asu',uv):undefined}/>
    <Space wrap>
      <span className="symmetry-detail">原点 ({formatUV(origin)}) · {orientation||'原子拟合取向'}</span>
      <Button size="small" type="primary" onClick={()=>follow('symmetry_seeds')}>在此 ASU 生成种子</Button>
      {inputCell&&<Button size="small" onClick={()=>follow('symmetry_grid')}>在此 ASU 采样自由网格</Button>}
    </Space>
    <Collapse items={[
      {key:'ops',label:`仿射操作 (${operations.length})`,children:<Table<Row> size="small" rowKey={row=>JSON.stringify([row.name,row.matrix,row.translation])} dataSource={operations} pagination={countsPage}
        columns={[{title:'操作',dataIndex:'name'},{title:'矩阵 M',dataIndex:'matrix',render:value=>JSON.stringify(value)},{title:'平移 t',dataIndex:'translation',render:formatUV}]}/>},
      ...(bundle.independent_atoms?.length?[{key:'atoms',label:'独立原子与轨道',children:<Table size="small" rowKey="orbit_id"
        dataSource={bundle.independent_atoms} pagination={countsPage} columns={[
          {title:'代表原子',key:'atom',render:(_:unknown,row:Row)=><Button type="link" onClick={()=>setActive(row.orbit_id)}>#{row.index_1based} {row.element}</Button>},
          {title:'分数坐标',dataIndex:'frac_coord',render:formatUV},
        ]}/>}]:[]),
    ]}/>
    <Downloads project={project.id} files={[[ 'ASU JSON',data.asymmetric_unit_json||at(data.output_dir,'asymmetric_unit.json')],
      [inputCell?'面积 CSV':'原子轨道 CSV',at(data.output_dir,inputCell?'asymmetric_unit.csv':'atom_orbits.csv')],['PNG',data.visualization_png],['SVG',data.visualization_svg]]}/>
  </>;
}

function OrbitExplorer({catalog,metric,points,origin}:{catalog:Row[];metric?:Metric;points:OverlayPoint[];origin?:UV}){
  const [active,setActive]=useState<number>();
  const [filter,setFilter]=useState('');
  const label=(row:Row)=>String(row.site_label||row.orbit_site_family||row.position_class||'采样位点');
  const chosen=catalog.find(row=>row.seed_id===active);
  const visible=catalog.filter(row=>!filter||label(row)===filter);
  const sites=visible.flatMap(row=>{
    const uv=row.frac_coord||row.frac||row.orbit_frac_2d?.[0]||row.frac_points?.[0];
    return uv?[{uv:wrapUV(uv),id:row.seed_id,label:`#${row.seed_id} ${label(row)}`}]:[];
  });
  return <div className="symmetry-split">
    <SymmetryDiagram metric={metric} atoms={points} seeds={sites} activeSeed={active} onSeed={setActive}
      orbit={chosen?.orbit_frac_2d||chosen?.frac_points} origin={origin}/>
    <section className="symmetry-section"><h3>位点与轨道</h3>
      <Select aria-label="按位点族筛选" size="small" value={filter} onChange={setFilter}
        options={[{value:'',label:'全部位点族'},...Array.from(new Set(catalog.map(label))).map(value=>({value,label:value}))]}/>
      <Table size="small" rowKey="seed_id" pagination={countsPage} dataSource={visible}
        rowClassName={row=>row.seed_id===active?'symmetry-selected':''} columns={[
          {title:'种子',key:'id',render:(_,row)=><Button size="small" type="link" onClick={()=>setActive(row.seed_id)}>#{row.seed_id}</Button>},
          {title:'位点族',key:'family',render:(_,row)=>label(row)},
          {title:'重数',key:'order',render:(_,row)=>row.orbit_multiplicity??row.multiplicity},
          {title:'同类位点匹配',key:'match',render:(_,row)=>fraction(row.orbit_image_match_fraction)},
        ]}/>
      {chosen&&<p className="symmetry-detail">种子 #{chosen.seed_id} · ({formatUV(chosen.frac_coord||chosen.frac_points?.[0])})</p>}
    </section>
  </div>;
}

function Packages({data,project,onBrowse}:{data:Row;project:Project;onBrowse:(directory:string)=>void}){
  const [opened,setOpened]=useState<string>();
  const written=rows(data.written||data.generated_structures);
  const candidates=rows(data.candidates);
  const list:Row[]=(candidates.length?candidates:written).map((row,i)=>({...row,id:row.candidate_id??i+1,workdir:written[i]?.workdir||row.workdir}));
  if(!list.length)return null;
  return <section className="symmetry-section">
    <h3>构型列表</h3>
    {(data.candidate_preview_truncated||data.written_preview_truncated)&&<p className="symmetry-detail">此表展示任务回执中的样本。完整清单可从结果目录或写出的 CSV 查看。</p>}
    <Table size="small" rowKey="id" dataSource={list} pagination={countsPage} scroll={{x:520}} columns={[
      {title:'编号',dataIndex:'id'},{title:'新增原子',key:'n',render:(_,row)=>row.final_adsorbate_count??row.elements?.length??row.adsorbate??'—'},
      {title:'轨道 / 种子',key:'orbits',render:(_,row)=>(row.seed_ids||row.orbit_ids||[]).join(', ')||(row.seed_id??'—')},
      {title:'最小吸附物间距 (Å)',key:'distance',render:(_,row)=>numeric(row.min_adsorbate_adsorbate_distance_A)},
      {title:'操作',key:'open',render:(_,row)=>row.workdir?<Space wrap>
        <Button size="small" onClick={()=>setOpened(at(row.workdir,'POSCAR'))}>查看结构</Button>
        <Button size="small" type="link" onClick={()=>onBrowse(row.workdir)}>打开目录</Button></Space>:null},
    ]}/>
    {opened&&<><Space><strong>{nameOf(dirOf(opened))}</strong><Button size="small" onClick={()=>setOpened(undefined)}>关闭结构</Button></Space>
      <StructureEditor key={opened} projectId={project.id} projectName={project.name} workflow="06" surfaceSlab path={opened} viewportHeight="520px"/></>}
  </section>;
}

function Reports({data,project,onBrowse,records}:{data:Row;project:Project;onBrowse:(path:string)=>void;records:boolean}){
  const [search,setSearch]=useState(''),[image,setImage]=useState<string>();
  const query=search.trim().toLowerCase();
  const output=rows(data.records);
  const match=output.filter(row=>[row.name,row.task_type,row.input_path,row.output_path].some(value=>String(value||'').toLowerCase().includes(query)));
  const visuals:string[]=(data.visualizations||[]).filter((path:string)=>path.toLowerCase().includes(query));
  if(records)return <>
    <Metrics values={[[ '返回记录',data.count??output.length],['符合筛选',match.length]]}/>
    <Input aria-label="筛选工作流记录" placeholder="按任务、结构名或目录筛选" allowClear value={search} onChange={e=>setSearch(e.target.value)}/>
    <Table size="small" rowKey="id" dataSource={match} pagination={countsPage} scroll={{x:750}} columns={[
      {title:'任务',key:'task',render:(_,row)=>recordTypes[String(row.task_type).split('.').at(-1)||'']||row.task_type},
      {title:'名称与输入',key:'name',render:(_,row)=><div className="symmetry-path"><b>{row.name}</b><small title={row.input_path}>{row.input_path&&nameOf(row.input_path)}</small></div>},
      {title:'状态',dataIndex:'status',render:value=><Tag>{value==='created'?'已生成':value}</Tag>},
      {title:'时间',dataIndex:'created_at',render:value=>value?new Date(value).toLocaleString('zh-CN'):'—'},
      {title:'产物',key:'artifact',render:(_,row)=>row.output_path&&<Space wrap>
        <Button size="small" type="link" onClick={()=>onBrowse(/\.[^.\/\\]+$/.test(row.output_path)?dirOf(row.output_path):row.output_path)}>目录</Button>
        {/\.(json|csv)$/i.test(row.output_path)&&<Downloads project={project.id} files={[[nameOf(row.output_path).endsWith('.json')?'JSON':'CSV',row.output_path]]}/>}
      </Space>},
    ]}/>
  </>;
  return <>
    <Bars title="产物统计" values={Object.entries(category).map(([key,label])=>[label,Number(data[key]||0)])}/>
    <Space wrap><Downloads project={project.id} files={[[ '汇总 JSON','analysis/surface_symmetry_summary.json'],['汇总 CSV','analysis/surface_symmetry_summary.csv']]}/>
      {data.root&&<Button size="small" onClick={()=>onBrowse(data.root)}>打开产物目录</Button>}</Space>
    <section className="symmetry-section">
      <h3>可视化图件</h3>
      <Input aria-label="筛选图件" placeholder="按文件名或目录筛选" allowClear value={search} onChange={e=>setSearch(e.target.value)}/>
      {image&&<div className="symmetry-selected-image"><ArtifactImage project={project.id} path={image}/></div>}
      <Table size="small" rowKey="path" dataSource={visuals.map(path=>({path}))} pagination={countsPage} columns={[
        {title:'路径',dataIndex:'path',render:path=><span className="symmetry-path" title={path}>{path}</span>},
        {title:'操作',key:'actions',width:130,render:(_,row)=><Space><Button type="link" size="small" onClick={()=>setImage(row.path)}>查看</Button>
          <Downloads project={project.id} files={[[ '下载',row.path]]}/></Space>},
      ]}/>
    </section>
  </>;
}

export default function SymmetryResults({task,project,onConfigure,onBrowse,onWrite,onLog,onUseSupercell,onGenerateAsu,onOpenAsu}:{
  task:Task;project:Project;onConfigure:Configure;onBrowse:(path:string)=>void;onWrite:()=>void;onLog:()=>void;
  onUseSupercell?:(path:string)=>void;
  onGenerateAsu:GenerateAsu;onOpenAsu:(task:Task)=>void;
}){
  const data=task.result||{},parameters=task.parameters||{};
  const op=task.operation;
  const report=op==='symmetry_records'||op==='symmetry_summary';
  const source=data.source_poscar||parameters.source;
  const cell=useCell(project,task.status==='succeeded'&&!report?source:undefined);
  const metric=data.lattice||latticeMetric(cell?.lattice);
  const points=useMemo(()=>surfacePoints(cell?.atoms||[],data.selection?.indices),[cell,data.selection]);
  const origin=data.symmetry_origin_frac||data.selected_origin||parameters.symmetry_origin;
  const inputCell=isMetric(data,parameters)||op==='symmetry_grid';
  const seedCatalog=rows(data.seed_points||data.orbit_catalog);
  const group=data.wallpaper_group||data.parent_group;
  const config={analysis_basis:inputCell?'input_cell_metric':'atomic_primitive',parent_group:group,wallpaper_group:group,
    symmetry_origin:origin,basis_orientation:data.basis_orientation||parameters.basis_orientation,site_pool:data.site_pool,
    physical_site_types:parameters.physical_site_types,site_spacing:parameters.site_spacing,strict_physical_orbits:parameters.strict_physical_orbits};
  const outputs=Number(data.candidate_count??data.kept??0);
  const candidateRows=rows(data.candidates);
  const distribution=new Map<number,number>();
  candidateRows.forEach(row=>{
    if(typeof row.final_adsorbate_count==='number')distribution.set(row.final_adsorbate_count,(distribution.get(row.final_adsorbate_count)||0)+1);
  });
  return <div className="symmetry-results">
    <header><div><h2>{symmetryOperations[op]}</h2>
      {source&&!report&&<Typography.Paragraph className="symmetry-path" copyable>{source}</Typography.Paragraph>}</div>
      <Button size="small" onClick={onLog}>任务日志</Button></header>
    {task.status!=='succeeded'?(['queued','running'].includes(task.status)?<Space><Spin size="small"/>正在后台计算表面对称性…</Space>
      :<Alert type="warning" message={task.error||'该任务未返回结果'}/>):<>
      {!report&&<Alert showIcon type="info" message={inputCell?'输入面胞度规 · 对称目标为新增装饰层':'原子排列 · 最小平移周期'}
        description={inputCell?'平面群由输入 a/b 基矢允许的操作决定。基底原子核验状态单独列出。':'从表层原子排列确定内部平移，并以同类原子匹配检验各平面群。'}/>}
      {(op==='symmetry_analyze')&&<GroupAnalysis data={data} parameters={parameters} project={project} metric={metric} points={points}
        onConfigure={onConfigure} onUseSupercell={onUseSupercell} onGenerateAsu={onGenerateAsu} onOpenAsu={onOpenAsu}/>}
      {(op==='symmetry_asu')&&<AsuResult data={data} parameters={parameters} project={project} metric={metric} points={points} onConfigure={onConfigure}/>}
      {op==='symmetry_subgroup'&&<>
        <Metrics values={[[ '父群',group],['同胞群数（含父群）',rows(data.subgroups).length]]}/>
        <div className="symmetry-split">
          <section className="symmetry-section"><h3>操作集关系</h3>
            {data.relationship_png?<ArtifactImage project={project.id} path={data.relationship_png}/>:
              <Bars title="各群操作数" values={rows(data.subgroups).map(row=>[row.group,row.operation_count])}/>}
          </section>
          <section className="symmetry-section"><h3>同一平移晶格下的群</h3>
            <Table size="small" rowKey="group" dataSource={rows(data.subgroups)} pagination={countsPage} columns={[
              {title:'平面群',key:'group',render:(_,row)=><Button title="用此群生成 ASU" size="small" type="link"
                onClick={()=>onConfigure('symmetry_asu',source,{...config,parent_group:row.group,basis_orientation:row.basis_orientation})}>{row.group}</Button>},
              {title:'操作数',dataIndex:'operation_count'},{title:'父群指数',dataIndex:'index_in_parent'},
            ]}/></section>
        </div>
        <Downloads project={project.id} files={[[ '子群 JSON',at(data.output_dir,'subgroup_bundle.json')],['子群 CSV',at(data.output_dir,'subgroups.csv')],['关系 PNG',data.relationship_png],['关系 SVG',data.relationship_svg]]}/>
      </>}
      {op==='symmetry_seeds'&&<>
        <Metrics values={[[ '平面群',group],['位点来源',poolNames[data.site_pool]||data.site_pool],['独立种子',data.n_seed_points],
          ['拒绝位点',data.n_rejected],['已写结构',data.n_generated_structures]]}/>
        <OrbitExplorer catalog={seedCatalog} metric={metric} points={points} origin={origin}/>
        {inputCell&&<Button type="primary" size="small" onClick={()=>onConfigure('symmetry_ads',source,config)}>用同一群和位点来源配置吸附</Button>}
        <Packages data={data} project={project} onBrowse={onBrowse}/>
        <Downloads project={project.id} files={[[ '种子 JSON',at(data.output_dir,'seed_catalog.json')],['位点 CSV',data.seed_catalog_csv],
          ['拒绝位点 CSV',at(data.output_dir,'rejected_seeds.csv')],['PNG',data.visualization_png],['SVG',data.visualization_svg]]}/>
      </>}
      {(op==='symmetry_ads'||op==='symmetry_grid')&&<>
        <Metrics values={[[ '请求群',data.requested_wallpaper_group||group],['实际装饰群',data.effective_wallpaper_group||group],
          ['可输出构型',outputs],['已写目录',data.written_count??data.kept??0],['去重条目',data.duplicate_count],
          ['预计占用',typeof data.estimated_disk_bytes==='number'?formatBytes(data.estimated_disk_bytes):undefined]]}/>
        <Space wrap><span>装饰层对称 {verdict(data.decoration_symmetry_confirmed)}</span>
          <span>基底原子对称 {verdict(typeof data.substrate_symmetry_audit==='boolean'?data.substrate_symmetry_audit:null)}</span>
          <span>组合结构对称 {verdict(data.full_combined_symmetry_confirmed)}</span></Space>
        {!!data.large_output_authorization_required&&<Alert type="warning" message="构型数超过单次写出阈值。请核对输出规模，再确认写出。"/>}
        {(data.preview_only||data.large_output_authorization_required)&&outputs>0&&<Button size="small" type="primary" onClick={onWrite}>核对数量并写出结构</Button>}
        <Bars title={data.candidate_preview_truncated?'已返回样本的新增原子数':'按新增原子数统计构型'}
          values={[...distribution].sort(([a],[b])=>a-b).map(([n,count])=>[`${n} 个原子`,count])}/>
        <Bars title="未通过的几何筛选" values={Object.entries(data.combination_rejection_reason_counts||data.rejection_reason_counts||{})
          .map(([key,value])=>[key,Number(value)] as [string,number]).sort((a,b)=>b[1]-a[1])}/>
        {!!seedCatalog.length&&<Collapse items={[{key:'pool',label:`展开位点池 (${seedCatalog.length})`,children:<OrbitExplorer catalog={seedCatalog} metric={metric} points={points} origin={origin}/>} ]}/>}
        {!!data.templates?.length&&<section className="symmetry-section"><h3>参考片段</h3><Table size="small" dataSource={data.templates} rowKey="fragment_id" pagination={countsPage}
          columns={[{title:'编号',dataIndex:'fragment_id'},{title:'标签',dataIndex:'label'},{title:'片段原子数',key:'n',render:(_,row:Row)=>row.atom_count??row.elements?.length??'—'}]}/></section>}
        <Packages data={data} project={project} onBrowse={onBrowse}/>
        <Downloads project={project.id} files={[[ '构型 JSON',data.summary_json],['构型 CSV',data.summary_csv],
          ['轨道 PNG',data.orbit_pool_visualization_png],['轨道 SVG',data.orbit_pool_visualization_svg],
          ['计数报告',data.configuration_count_report_json],['位点筛选 CSV',data.seed_feasibility_csv]]}/>
        {outputs===0&&<Empty image={Empty.PRESENTED_IMAGE_SIMPLE} description="当前设置下没有合格构型"/>}
      </>}
      {report&&<Reports data={data} project={project} records={op==='symmetry_records'} onBrowse={onBrowse}/>}
      {!report&&data.output_dir&&<Button size="small" onClick={()=>onBrowse(data.output_dir)}>打开结果目录</Button>}
    </>}
  </div>;
}
