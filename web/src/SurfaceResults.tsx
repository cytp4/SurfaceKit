import {useEffect,useState} from 'react';
import {Alert,Button,Collapse,Empty,Form,Modal,Progress,Select,Space,Spin,Switch,Table,Tag,Typography} from 'antd';
import {api} from './api';
import JobResult,{isSimulation,submissionLabel,type BatchSubmission,type SubmissionReceipt} from './JobResult';
import LSFResourceFields,{useResourceConfig} from './LSFResourceFields';
import StructureEditor,{type SurfaceView} from './StructureEditor';
import './surface-results.css';

type Cell={num_atoms?:number;volume?:number;lattice_lengths?:Record<string,number>;lattice_angles?:Record<string,number>};
type Plane={hkl:number[];d_hkl:number};
type StructureRow={poscar:string;reduced_formula?:string;formula?:string;num_atoms?:number;space_group_symbol?:string;
  space_group_number?:number;crystal_system?:string;cell_type_estimate?:string;symmetry_warning?:string;
  input_cell?:Cell;primitive_cell?:Cell;conventional_cell?:Cell;miller_planes?:Plane[];miller_limit?:number;preview_layers?:number};
type Analysis={records:StructureRow[];files?:{text?:string;csv?:string}};
type Slab={workdir:string;surface_hkl:string;surface_hkl_generation?:string;status:string;job_id?:string;error?:string;
  termination_index?:number;termination_top?:string;termination_bottom?:string;requested_layers?:number;actual_detected_layers?:number;
  supercell_label?:string;n_atoms?:number;vacuum_gap_A?:number;fixed_bottom_layers?:number;lattice_a?:string;lattice_b?:string;lattice_c?:string};
type GenerationError={surface_hkl?:string;surface_hkl_generation?:string;error:string;error_code?:string;
  requested_layers?:number;termination_index?:number;available_layer_counts?:number[]};
type Generation={output_root:string;source_poscar:string;summary_csv?:string;created:number;skipped_existing:number;
  miller_selection?:'typical'|'enumerated'|'manual';chosen_hkls?:string[];rows:Slab[];errors?:GenerationError[]};
type ReviewRow={index:number;workdir:string;has_poscar:boolean;submit_ready:boolean;removable:boolean;removed:boolean;
  needs_retry?:boolean;protected:boolean;missing:string[];receipt:Partial<SubmissionReceipt>;recycle_path?:string;geometry?:Partial<Slab>};
type Task<T>={id:string;status:string;result?:T;error?:string};
type ViewProps={projectId:string;projectName:string;projectRoot:string};
const cellNames={input:'输入晶胞',primitive:'标准原胞',conventional:'标准惯用晶胞'} as const;
const basename=(path:string)=>path.split(/[\\/]/).filter(Boolean).at(-1)||path;
const numeric=(value?:number,digits=5)=>typeof value==='number'&&Number.isFinite(value)?value.toLocaleString('zh-CN',
  {maximumFractionDigits:digits,useGrouping:false}):'—';
const miller=(hkl:number[])=>'('+hkl.join(' ')+')';
function TaskStatus({task}:{task:Task<unknown>}) {
  return ['running','queued'].includes(task.status)?<Space><Spin size="small"/>正在处理表面结构…</Space>:
    <Alert type="error" showIcon message={task.error||'表面任务未完成'}/>;
}
function fileURL({projectId,projectRoot}:ViewProps,path?:string) {
  if(!path||!path.replaceAll('\\','/').startsWith(projectRoot.replaceAll('\\','/').replace(/\/$/,'')+'/'))return undefined;
  return '/api/projects/'+projectId+'/download?'+new URLSearchParams({path});
}

export function SurfaceAnalysisResult({task,...project}:ViewProps&{task:Task<Analysis>}) {
  const [record,setRecord]=useState(0),[plane,setPlane]=useState(0);
  const [basis,setBasis]=useState<SurfaceView['basis']>('plane');
  if(task.status!=='succeeded'||!task.result)return <TaskStatus task={task}/>;
  const {records,files}=task.result;
  const row=records[record];
  if(!row)return <Empty description="没有可分析的结构"/>;
  const planes=row.miller_planes||[];
  const reference=planes[plane];
  const spacingMax=Math.max(...planes.map(p=>p.d_hkl),.01);
  const bases=Object.entries(cellNames) as [keyof typeof cellNames,string][];
  const cells=bases.flatMap(([key,label])=>{
    const cell=row[`${key}_cell`];
    return cell?[{key,label,cell}]:[];
  });
  const view:SurfaceView|undefined=planes.length?{task:task.id,record,basis,
    plane:basis==='plane'?plane:undefined,label:basis==='plane'&&reference?miller(reference.hkl):cellNames[basis as keyof typeof cellNames]}:undefined;
  return <article className="surface-results">
    <header><h2>表面输入分析</h2><Space wrap><Tag color="cyan">{records.length} 个结构</Tag>
      {fileURL(project,files?.csv)&&<Button size="small" href={fileURL(project,files?.csv)}>下载 CSV</Button>}
      {fileURL(project,files?.text)&&<Button size="small" href={fileURL(project,files?.text)}>下载文本报告</Button>}
    </Space></header>
    {records.length>1&&<Select aria-label="选择分析的结构" showSearch optionFilterProp="label" value={record}
      options={records.map((item,value)=>({value,label:`${item.reduced_formula||item.formula||''} · ${item.poscar}`}))}
      onChange={value=>{setRecord(value);setPlane(0);setBasis('plane');}}/>}
    <Typography.Paragraph copyable className="workspace-path">{row.poscar}</Typography.Paragraph>
    <div className="surface-facts">
      <div><small>化学式</small><strong>{row.reduced_formula||row.formula||'—'}</strong></div>
      <div><small>体相空间群</small><strong>{row.space_group_symbol||'—'} {row.space_group_number&&`No. ${row.space_group_number}`}</strong></div>
      <div><small>输入晶胞</small><strong>{row.num_atoms??'—'} 个原子</strong><small>{row.crystal_system||row.cell_type_estimate}</small></div>
    </div>
    {row.symmetry_warning&&<Alert type="warning" message={row.symmetry_warning}/>}
    <section><h3>晶胞参数</h3><Table size="small" rowKey="key" scroll={{x:520}} pagination={false} dataSource={cells} columns={[
      {title:'基准',dataIndex:'label'},{title:'原子数',key:'atoms',render:(_,item)=>item.cell.num_atoms??'—'},
      ...['a','b','c'].map(axis=>({title:axis+' (Å)',key:axis,render:(_:unknown,item:typeof cells[number])=>numeric(item.cell.lattice_lengths?.[axis])})),
      ...[['alpha','α'],['beta','β'],['gamma','γ']].map(([key,label])=>({title:label+' (°)',key,
        render:(_:unknown,item:typeof cells[number])=>numeric(item.cell.lattice_angles?.[key],3)})),
      {title:'体积 (Å³)',key:'volume',render:(_,item)=>numeric(item.cell.volume,4)},
    ]}/></section>
    <section><h3>低指数 Miller 晶面</h3>
      {planes.length? <>
        <p>指数统一基于标准惯用晶胞。表中列出 |h|、|k|、|l| ≤ {row.miller_limit} 的全部对称不等价晶面。点击指数查看代表终止的薄 slab。</p>
        <Table size="small" rowKey={item=>miller(item.hkl)} dataSource={planes} pagination={planes.length>8?{pageSize:8}:false}
          rowClassName={item=>basis==='plane'&&item===reference?'surface-chosen':''} columns={[
            {title:'Miller 指数',key:'hkl',width:145,render:(_,item)=><Button size="small" type="link"
              onClick={()=>{setPlane(planes.indexOf(item));setBasis('plane');}}>{miller(item.hkl)}</Button>},
            {title:'晶面间距 dₕₖₗ (Å)',key:'spacing',render:(_,item)=><Progress size="small" percent={item.d_hkl/spacingMax*100}
              strokeColor="#148579" format={()=>numeric(item.d_hkl)}/>},
          ]}/>
      </>:<Alert type="info" message="此记录没有晶面快照。可重新运行分析，或检查结构标准化信息。"/>}
    </section>
    {view&&<section><div className="surface-result-heading"><h3>结构与布里渊区</h3>
      <Space wrap><Select aria-label="查看哪类结构" value={basis} onChange={setBasis}
        options={[{value:'plane',label:'晶面薄层'},...bases.map(([value,label])=>({value,label}))]}/>
        {basis==='plane'&&<Select aria-label="切换 Miller 晶面" value={plane} onChange={setPlane}
          options={planes.map((item,value)=>({value,label:miller(item.hkl)}))}/>}</Space></div>
      <StructureEditor key={`${record}:${basis}:${plane}`} {...project} path={view.label} workflow="04" surfaceView={view}/>
    </section>}
  </article>;
}

const states:Record<string,string>={created:'已生成',skipped_existing:'沿用已有结构',failed:'生成失败',dry_run:'仅模拟，未提交',submitted:'已提交'};
const slabLabel=(row:Slab)=>`${row.surface_hkl} · 终止 ${row.termination_index??'—'} · ${row.requested_layers??'—'} 层`;

function FailureDetails({failure}:{failure:GenerationError}) {
  const title=[failure.surface_hkl,failure.termination_index!=null?`终止 ${failure.termination_index}`:null].filter(Boolean).join(' · ');
  if(failure.error_code!=='layer_count_unavailable'||!failure.available_layer_counts?.length)
    return <li>{title&&<strong>{title} · </strong>}{failure.error}</li>;
  const wanted=failure.requested_layers??0;
  const lower=failure.available_layer_counts.filter(count=>count<wanted).at(-1);
  const upper=failure.available_layer_counts.find(count=>count>wanted);
  return <li><strong>{title}</strong>：请求 {wanted} 层。此切法试得最接近的层数为 {[lower,upper].filter(count=>count!=null).join(' 或 ')} 层。
    <details><summary>查看层数试算与切面基底</summary>{failure.error}</details></li>;
}

export function SurfaceGenerationResult({task,tasks,onBrowse,onNodes,onSubmit,...project}:ViewProps&{
  task:Task<Generation>;tasks:Task<BatchSubmission>[];onBrowse:(path:string)=>void;onNodes:()=>void;
  onSubmit:(parameters:Record<string,unknown>,generation:string)=>Promise<Task<BatchSubmission>|undefined>;
}) {
  const [form]=Form.useForm(),[modal,holder]=Modal.useModal();
  const config=useResourceConfig(project.projectId);
  const [review,setReview]=useState<ReviewRow[]>([]),[problem,setProblem]=useState(''),[loading,setLoading]=useState(false);
  const [checked,setChecked]=useState<number[]>([]),[preview,setPreview]=useState<number>();
  const [submission,setSubmission]=useState<Task<BatchSubmission>>(),[busy,setBusy]=useState(false);
  const current=submission&&(tasks.find(item=>item.id===submission.id)||submission);
  const active=!!current&&['running','queued'].includes(current.status);
  const endpoint=`/projects/${project.projectId}/surface-runs/${task.id}`;
  function load(){
    setLoading(true);setProblem('');
    return api(endpoint).then(result=>setReview(result.rows)).catch((error:Error)=>setProblem(error.message))
      .finally(()=>setLoading(false));
  }
  useEffect(()=>{if(task.status==='succeeded')void load();},[endpoint,task.status,current?.status]);
  if(task.status!=='succeeded'||!task.result)return <TaskStatus task={task}/>;
  const report=task.result;
  const entries=new Map(review.map(item=>[item.index,item]));
  const rows=report.rows.map((row,index)=>({...row,...entries.get(index)?.geometry,index,review:entries.get(index)}));
  const selected=rows.filter(row=>checked.includes(row.index)&&row.review?.submit_ready);
  const largest=Math.max(...rows.map(row=>row.n_atoms||0),1);
  const viewed=preview==null?undefined:rows[preview];
  const failures=[...new Map((report.errors||[]).map(item=>[
    JSON.stringify([item.surface_hkl,item.termination_index,item.requested_layers,item.error]),item,
  ])).values()];
  const retained=review.length?rows.filter(row=>row.status==='skipped_existing'&&row.review?.has_poscar).length:report.skipped_existing;
  const lost=review.filter(row=>row.needs_retry).length;
  const receipts=new Map([...(current?.result?.submitted||[]),...(current?.result?.skipped||[])].map(row=>[row.workdir,row]));

  async function remove(index:number,label:string){
    const confirmed=await new Promise<boolean>(resolve=>modal.confirm({title:'从生成结果中移除 slab？',
      content:`${label} 的算例目录会移入项目回收区。`,okText:'移入回收区',okButtonProps:{danger:true},
      onOk:()=>resolve(true),onCancel:()=>resolve(false)}));
    if(!confirmed)return;
    setBusy(true);setProblem('');
    try{
      const result=await api(endpoint+'/remove?'+new URLSearchParams({index:String(index)}),{});
      setReview(result.rows);setChecked(old=>old.filter(value=>value!==index));
      setPreview(old=>old===index?undefined:old);
    }catch(e){setProblem(e instanceof Error?e.message:String(e));}
    finally{setBusy(false);}
  }
  async function submit(){
    setBusy(true);
    try{
      const params=await form.validateFields();
      const record=await onSubmit({...params,nodes:params.nodes??null,workdirs:selected.map(row=>row.workdir)},task.id);
      if(record){setSubmission(record);setChecked([]);}
    }finally{setBusy(false);}
  }

  return <article className="surface-results">
    {holder}
    <header><h2>slab 生成结果</h2><Space wrap>
      <Button size="small" loading={loading} onClick={load}>重新检查目录</Button>
      {fileURL(project,report.summary_csv)&&<Button size="small" href={fileURL(project,report.summary_csv)}>下载汇总 CSV</Button>}
      {fileURL(project,report.output_root+'/surface_generation_summary.json')&&<Button size="small" onClick={()=>onBrowse(report.output_root)}>浏览输出目录</Button>}
    </Space></header>
    <Typography.Paragraph className="workspace-path" copyable>{report.output_root}</Typography.Paragraph>
    {report.miller_selection&&<Space wrap><Tag color="cyan">{{typical:'常见不等价晶面',enumerated:'按指数上限扩展',manual:'手动指定'}[report.miller_selection]}</Tag>
      {report.chosen_hkls?.join('、')}</Space>}
    <div className="surface-facts"><div><small>本次生成</small><strong>{report.created}</strong></div>
      <div><small>沿用已有结构</small><strong>{retained}</strong></div><div><small>已移入回收区</small>
        <strong>{review.filter(row=>row.removed).length}</strong></div></div>
    {problem&&<Alert type="error" showIcon message={problem}/>}
    {lost>0&&<Alert type="warning" showIcon message={`${lost} 个算例没有可核实的结构，可重新运行生成。`}/>}
    {!!failures.length&&<Collapse size="small" items={[{key:'failed',label:`生成异常（${failures.length}）`,
      children:<ul>{failures.map(item=><FailureDetails key={JSON.stringify(item)} failure={item}/>)}</ul>}]}/>}
    <section><h3>结构核对</h3><Table size="small" loading={loading} rowKey="index" dataSource={rows} scroll={{x:890}}
      pagination={rows.length>10?{pageSize:10}:false} rowClassName={row=>row.index===preview?'surface-chosen':''}
      rowSelection={{selectedRowKeys:checked,onChange:keys=>setChecked(keys.map(Number)),
        getCheckboxProps:row=>({disabled:busy||active||!row.review?.submit_ready})}} columns={[
        {title:'晶面 / 终止',key:'label',width:155,render:(_,row)=><><strong>{row.surface_hkl}</strong> · #{row.termination_index}
          <br/><small>{[row.termination_top,row.termination_bottom].filter(Boolean).join(' / ')}</small></>},
        {title:'层数 / 扩胞',key:'layers',width:113,render:(_,row)=><>{row.actual_detected_layers||row.requested_layers||'—'} 层<br/>{row.supercell_label}</>},
        {title:'固定底部层数',key:'fixed',width:112,render:(_,row)=>row.review?.has_poscar&&row.fixed_bottom_layers!=null?
          `${row.fixed_bottom_layers} 层`:'—'},
        {title:'原子数',key:'atoms',width:130,render:(_,row)=>row.n_atoms?<Progress size="small" percent={row.n_atoms/largest*100}
          format={()=>String(row.n_atoms)}/>:'—'},
        {title:'真空 (Å)',key:'vacuum',width:97,render:(_,row)=>numeric(row.vacuum_gap_A,2)},
        {title:'状态',key:'status',render:(_,row)=>{
          const receipt=receipts.get(row.workdir)||row.review?.receipt;
          if(row.review?.removed)return <Tag title={row.review.recycle_path}>已移出</Tag>;
          if(row.review?.needs_retry)return <Tag color="red">未生成 · 可重试</Tag>;
          if(row.status==='failed'&&!row.review?.has_poscar)return <Tag color="red" title={row.error}>生成失败</Tag>;
          if(receipt?.status)return <Tag title={receipt.reason}>{submissionLabel({...receipt,workdir:row.workdir})}</Tag>;
          if(row.job_id)return <Tag>LSF {row.job_id}</Tag>;
          if(row.review?.protected&&row.status!=='submitted')return <Tag>已有计算或正在处理</Tag>;
          return <Space wrap size={4}><Tag color={row.status==='failed'?'red':'blue'} title={row.error}>
            {states[row.status]||row.status}</Tag>
            {!!row.review?.missing.length&&<Tag color="gold">缺 {row.review.missing.join('、')}</Tag>}</Space>;
        }},
        {title:'操作',key:'actions',width:151,fixed:'right',render:(_,row)=><Space wrap size={4}>
          <Button size="small" disabled={!row.review?.has_poscar} onClick={()=>setPreview(row.index)}>查看</Button>
          <Button size="small" danger disabled={busy||active||!row.review?.removable} onClick={()=>remove(row.index,slabLabel(row))}>移除</Button>
        </Space>},
      ]}/></section>
    {viewed&&<section><div className="surface-result-heading"><h3>{slabLabel(viewed)}</h3>
      <Button size="small" onClick={()=>setPreview(undefined)}>收起结构</Button></div>
      <Typography.Paragraph copyable className="workspace-path">{viewed.workdir}</Typography.Paragraph>
      <Space wrap><Tag>实际切面 {viewed.surface_hkl_generation||viewed.surface_hkl}</Tag>
        <Tag>固定底层 {viewed.fixed_bottom_layers??'—'}</Tag>
        <Tag>a / b / c · {[viewed.lattice_a,viewed.lattice_b,viewed.lattice_c].map(value=>value||'—').join(' / ')} Å</Tag></Space>
      <StructureEditor key={viewed.index} {...project} path={viewed.workdir+'/POSCAR'} workflow="04"
        surfaceView={{task:task.id,record:viewed.index,basis:'generated',label:slabLabel(viewed)}}/>
    </section>}
    <section><div className="surface-result-heading"><h3>提交已选表面算例</h3><Button onClick={onNodes}>查看队列与节点</Button></div>
      <p>核对结构后勾选算例。提交前检查真空方向、固定晶胞设置和 KPOINTS，再用同一批量 LSF 流程提交。</p>
      <Form form={form} layout="vertical" size="small" initialValues={{surface_inputs:'complete',dry_run:false}}>
        <div className="surface-job-controls"><LSFResourceFields form={form} config={config}/><div>
          <Form.Item label="表面输入检查" name="surface_inputs" extra="按 surface_relax 模板补齐缺失项；已有输入仍参与检查。">
            <Select options={[{value:'complete',label:'检查并补齐缺失输入'},{value:'verify',label:'仅检查已有输入'}]}/>
          </Form.Item>
          <Form.Item label="仅模拟提交" name="dry_run" valuePropName="checked"><Switch/></Form.Item>
        </div></div>
        <Button type="primary" disabled={loading||active||!selected.length} loading={busy} onClick={submit}>提交已选 {selected.length} 个算例</Button>
      </Form>
      {current&&(active?<Space><Spin size="small"/>正在准备和提交…</Space>:current.error?<Alert type="error" message={current.error}/>:
        current.result?<><h3>{isSimulation(current.result)?'模拟提交回执':'LSF 提交回执'}</h3><JobResult result={current.result} batchSubmission/></>:null)}
    </section>
  </article>;
}
