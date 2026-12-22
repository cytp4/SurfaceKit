import {useEffect,useRef,useState,type ReactNode} from 'react';
import {Alert,Button,Collapse,Form,InputNumber,Radio,Space,Switch,Table,Tag} from 'antd';
import {api} from './api';
import LSFResourceFields,{useResourceConfig} from './LSFResourceFields';
import {isSimulation,submissionLabel,type BatchSubmission} from './JobResult';

export type LengthAxis='a'|'b'|'c';
export type Lengths=Partial<Record<LengthAxis,number>>;
type Origin='manual'|'fit'|'refinement'|'boundary';
type Draft={id:number;lengths:Lengths;origin:Origin};
type Row={label:string;workdir:string;lengths:Lengths;origin:Origin;status:string;duplicate?:string;error?:string;
  input_complete?:boolean;lsf_prepared?:boolean;
  submission?:{status:string;job_id?:string;reason?:string}};
type Plan={axes:LengthAxis[];parameters:string[];center_lengths:Lengths;fitted_lengths:Lengths|null;
  rows:Row[];ready:number;plan_id?:string;template:string;template_has_potcar:boolean;
  reference_lengths:Record<LengthAxis,number>;axis_groups:LengthAxis[][];symmetry_reduced_parameters?:boolean;
  kspacing:number;boundary:Record<string,string>};
type Task={id:string;operation?:string;status:string;error?:string;parameters?:Parameters;
  result?:{root?:string;rows?:Row[];created?:number}&BatchSubmission};
type Parameters=Record<string,unknown>;
export type PlotFollowup={groups:LengthAxis[][];picking:boolean;drafts:Draft[];onPick:(lengths:Lengths)=>void;
  pickDisabled:boolean;onTogglePicking:()=>void};
const names:Record<Origin,string>={manual:'手动选点',fit:'拟合极小值',refinement:'加密',boundary:'边界外扩'};
const n=(v:number|undefined)=>v==null?'—':v.toFixed(6).replace(/0+$/,'').replace(/\.$/,'');

export default function BulkScanFollowup({projectId,root,tasks,preparationId,onLaunch,onSubmitPrepared,onShowSubmission,onCheckNodes,onRefit,renderPlot}:{
  projectId:string;root:string;tasks:Task[];preparationId?:string;onLaunch:(parameters:Parameters)=>Promise<Task|undefined>;
  onSubmitPrepared:(parameters:Parameters,preparationId:string)=>Promise<Task|undefined>;
  onShowSubmission:(taskId:string)=>void;onCheckNodes:()=>void;
  onRefit:()=>void;renderPlot:(followup:PlotFollowup)=>ReactNode;
}) {
  const [context,setContext]=useState<Plan>(),[preview,setPreview]=useState<Plan>();
  const [lengths,setLengths]=useState<Lengths>({}),[drafts,setDrafts]=useState<Draft[]>([]),[next,setNext]=useState(1);
  const [picking,setPicking]=useState(false),[opened,setOpened]=useState(false);
  const [pending,setPending]=useState(false),[error,setError]=useState(''),[note,setNote]=useState('');
  const [task,setTask]=useState<Task>(),[generationPending,setGenerationPending]=useState(false);
  const [submitted,setSubmitted]=useState<Task>(),[submitPending,setSubmitPending]=useState(false);
  const headingRef=useRef<HTMLDivElement>(null), scrollToPreview=useRef(false);
  const [strategy,setStrategy]=useState<'optimize'|'refine'>('optimize');
  const [sample,setSample]=useState(5),[insertions,setInsertions]=useState(1),[extension,setExtension]=useState(1);
  const [span,setSpan]=useState(.010),[step,setStep]=useState(.005);
  const [form]=Form.useForm(),config=useResourceConfig(preview?projectId:undefined);
  const action=task&&(tasks.find(row=>row.id===task.id)||task);
  const running=!!action&&['queued','running'].includes(action.status);
  const active=generationPending||running;
  const endpoint=`/projects/${projectId}/bulk-followup-preview`;
  useEffect(()=>{
    if(!opened)return;
    let current=true;
    setPending(true);
    api(endpoint,{root}).then((value:Plan)=>{
      if(current){setContext(value);setLengths(value.center_lengths);}
    }).catch(e=>{if(current)setError(e.message);}).finally(()=>{if(current)setPending(false);});
    return ()=>{current=false;};
  },[opened,root,endpoint]);
  const axes=context?.axes||[];
  const groups=context?.axis_groups||[];
  const flags=(values:Lengths)=>Object.fromEntries(axes.map(key=>[key,values[key]])) as Lengths;
  const select=(values:Lengths,origin:Origin='manual')=>({lengths:flags(values),origin});
  const inputValid=axes.length>0&&axes.every(axis=>Number.isFinite(lengths[axis])&&lengths[axis]!>0);
  const linked=(values:Lengths):Lengths=>Object.fromEntries(groups.flatMap(group=>{
    const axis=group[0], value=values[axis];
    return Number.isFinite(value)?group.map(peer=>[peer,value!*context!.reference_lengths[peer]/context!.reference_lengths[axis]]):[];
  }));
  const resolved=linked(lengths);
  const ready=(record?:Task)=>record?.result?.rows?.filter(row=>row.status==='created'&&row.input_complete&&row.lsf_prepared&&!row.submission)||[];
  const previous=tasks.find(record=>record.operation==='bulk_followup'&&record.status==='succeeded'&&record.result?.root===root&&
    (preparationId?record.id===preparationId:ready(record).length>0));
  const prepared=action?.status==='succeeded'?action:!preview?previous:undefined;
  const workdirs=ready(prepared).map(row=>row.workdir);
  const key=JSON.stringify([...workdirs].sort());
  const submission=tasks.find(record=>{
    const paths=record.parameters?.workdirs;
    return workdirs.length>0&&record.operation==='jobs_submit'&&Array.isArray(paths)&&JSON.stringify([...paths].sort())===key;
  })||submitted;
  const simulated=submission?.status==='succeeded'&&isSimulation(submission.result);
  const receipts=new Map([...(submission?.result?.submitted||[]),...(submission?.result?.skipped||[])].map(row=>[row.workdir,row]));

  useEffect(()=>{
    if(preview&&scrollToPreview.current&&headingRef.current){
      headingRef.current.scrollIntoView({block:'start',behavior:'smooth'});
      headingRef.current.focus({preventScroll:true});
      scrollToPreview.current=false;
    }
  },[preview]);

  function add(points:{lengths:Lengths;origin:Origin}[]){
    const found=new Set(drafts.map(point=>axes.map(axis=>n(point.lengths[axis])).join('/')));
    const accepted=points.filter(point=>{
      const key=axes.map(axis=>n(point.lengths[axis])).join('/');
      if(found.has(key))return false;
      found.add(key);return true;
    }).slice(0,100-drafts.length);
    setDrafts(old=>[...old,...accepted.map((point,i)=>({...point,id:next+i}))]);
    setNext(next+accepted.length);setPreview(undefined);setTask(undefined);setSubmitted(undefined);
    setNote(accepted.length?`已加入 ${accepted.length} 个待预览点。`:'没有可加入的新点，可能已在清单中。');
  }
  function pick(point:Lengths){
    const updated={...lengths};
    for(const group of groups){
      const axis=group[0],peer=group.find(key=>Number.isFinite(point[key]));
      if(peer&&context)updated[axis]=point[peer]!*context.reference_lengths[axis]/context.reference_lengths[peer];
    }
    setLengths(updated);
    add([select(updated)]);
  }
  async function plan(suggest=false,scroll=false){
    setPending(true);setError('');setNote('');
    try{
      const selection=suggest?{strategy,low_energy_point_count:sample,insertions_per_segment:insertions,
        boundary_extension_count:extension,span,step}:{points:drafts.map(({lengths,origin})=>({lengths,origin}))};
      const value:Plan=await api(endpoint,{root,selection});
      if(suggest)add(value.rows.filter(row=>row.status==='ready').map(row=>select(row.lengths,row.origin)));
      else{scrollToPreview.current=scroll;setPreview(value);setTask(undefined);setSubmitted(undefined);setPicking(false);}
    }catch(e){setError(e instanceof Error?e.message:String(e));}
    finally{setPending(false);}
  }
  async function generate(){
    if(!preview?.plan_id)return;
    setGenerationPending(true);setError('');
    try{
      const options=await form.validateFields();
      const result=await onLaunch({root,plan_id:preview.plan_id,selection:{points:drafts.map(({lengths,origin})=>({lengths,origin}))},
        ...options});
      if(result)setTask(result);
    }catch(e){if(e instanceof Error)setError(e.message);}
    finally{setGenerationPending(false);}
  }
  const prepareLSF=Form.useWatch('prepare_lsf',form);
  const rows=action?.result?.rows||preview?.rows||prepared?.result?.rows||[];
  async function submitPrepared(){
    if(!prepared||!workdirs.length)return;
    const {queue=null,nodes=null,cores=null}=prepared.parameters||{};
    setSubmitPending(true);
    try{
      const result=await onSubmitPrepared({workdirs,queue,nodes,cores,refresh_lsf:false,dry_run:false},prepared.id);
      if(result)setSubmitted(result);
    }finally{setSubmitPending(false);}
  }
  return <>
    {renderPlot({groups,picking:picking&&inputValid&&!active&&!pending,
      drafts:drafts.map(draft=>({...draft,lengths:linked(draft.lengths)})),onPick:pick,
      pickDisabled:active||pending||!!context&&!inputValid&&!picking,
      onTogglePicking:()=>{
        setOpened(true);setPicking(!picking);
        if(picking&&drafts.length)void plan(false,true);
      }})}
    <section className="eos-followup">
      <div className="eos-chart-heading">
        <h3>追加晶格扫描</h3>
        <Space wrap>
          {!opened&&<Button size="small" type="primary" onClick={()=>setOpened(true)}>开始选点</Button>}
          <Button size="small" disabled={active} onClick={onRefit}>读取最新计算并重新拟合</Button>
        </Space>
      </div>
      {opened&&pending&&!context&&<p>正在读取扫描基准晶胞和计算设置…</p>}
      {error&&<Alert type="error" showIcon message={error}/>}
      {context&&<>
        <p>新增点使用原扫描晶胞的晶格常数。输入文件会写入当前扫描目录下的新算例。</p>
        {context.symmetry_reduced_parameters&&<Alert type="info" showIcon
          message="基准晶胞有等价晶轴。追加点会联动这些晶轴，自动加密依据符合该对称性的已计算点。"/>}
        {Object.keys(context.boundary).length>0&&<Alert type="info" message={`最低已计算点触及扫描边界（${Object.entries(context.boundary)
          .map(([key,side])=>key+' '+(side==='lower'?'下界':'上界')).join('、')}）。可在自动建议中加入外扩点。`}/>}
        <div className="bulk-followup-inputs">
          {axes.map(axis=><label key={axis}>{axis}（Å）{context.parameters[0]==='iso'&&' · 等比例缩放'}
            <InputNumber aria-label={`新增晶格常数 ${axis}`} value={lengths[axis]} min={.000001} step={.001} precision={6}
              disabled={active||pending} onChange={value=>setLengths(old=>({...old,[axis]:value??undefined}))}/>
          </label>)}
        </div>
        {groups.some(group=>group.length>1)&&<small className="bulk-linked-axes">
          {groups.filter(group=>group.length>1).map(group=>group.join('、')+' 同比例变化').join(' · ')}
          {' · '}{(['a','b','c'] as const).map(axis=>axis+' '+n(resolved[axis])+' Å').join(' · ')}
        </small>}
        <Space wrap>
          <Button onClick={()=>add([select(lengths)])} disabled={!inputValid||active||pending}>加入此点</Button>
          <Button disabled={!context.fitted_lengths||active||pending}
            onClick={()=>{const fit=context.fitted_lengths!;setLengths(fit);add([select(fit,'fit')]);}}>加入拟合极小值</Button>
        </Space>
        {picking&&<small>图中未显示的独立参数取上方输入框的值。</small>}
        <Collapse size="small" items={[{key:'suggest',label:'自动建议与加密设置',children:<>
          <Radio.Group value={strategy} onChange={event=>setStrategy(event.target.value)} options={[
            {value:'optimize',label:'拟合点、低能加密和边界外扩'},{value:'refine',label:'按半幅与步长加密'},
          ]}/>
          <div className="bulk-followup-inputs">
            {strategy==='optimize'?<>
              {axes.length===1&&<label>低能量采样点数<InputNumber aria-label="低能量采样点数" min={2} max={20} value={sample} onChange={v=>setSample(v??5)}/></label>}
              <label>每段新增点数<InputNumber aria-label="每段新增点数" min={0} max={5} value={insertions} onChange={v=>setInsertions(v??0)}/></label>
              <label>边界外扩点数<InputNumber aria-label="边界外扩点数" min={0} max={5} value={extension} onChange={v=>setExtension(v??0)}/></label>
            </>:<>
              <label>缩放半幅<InputNumber aria-label="缩放半幅" min={.000001} max={.25} step={.001} value={span} onChange={v=>setSpan(v??.01)}/></label>
              <label>缩放步长<InputNumber aria-label="缩放步长" min={.000001} max={.25} step={.001} value={step} onChange={v=>setStep(v??.005)}/></label>
            </>}
          </div>
          {axes.length>1&&<p>以可靠拟合点或最低已计算点为中心，逐个独立晶格方向加密。</p>}
          <Button loading={pending} disabled={active} onClick={()=>plan(true)}>加入建议点</Button>
        </>}]} />
        {!!drafts.length&&<>
          <div className="eos-chart-heading"><strong>待预览点（{drafts.length}）</strong>
            <Button type="link" size="small" disabled={active||pending} onClick={()=>{setDrafts([]);setPreview(undefined);setTask(undefined);setNote('');}}>清空清单</Button></div>
          <Table<Draft> size="small" rowKey="id" dataSource={drafts} pagination={drafts.length>8?{pageSize:8}:false}
            columns={[...axes.map(axis=>({title:axis+'（Å）',key:axis,render:(_:unknown,point:Draft)=>n(point.lengths[axis])})),
              {title:'来源',key:'origin',render:(_:unknown,point:Draft)=>names[point.origin]},
              {key:'remove',render:(_:unknown,point:Draft)=><Button size="small" type="link" disabled={active||pending}
                onClick={()=>{setDrafts(old=>old.filter(item=>item.id!==point.id));setPreview(undefined);setTask(undefined);}}>移除</Button>}]}/>
          <Button type="primary" loading={pending} disabled={active} onClick={()=>plan(false,true)}>预览新增算例</Button>
        </>}
        {note&&<small role="status">{note}</small>}
      </>}
      {(preview||prepared)&&<>
        <div className="eos-chart-heading" tabIndex={-1} ref={headingRef}>
          <strong>{prepared?'已准备的扫描算例':`生成预览 · ${preview?.ready??0} 个新算例`}</strong>
          {action&&<Tag color={action.status==='failed'?'red':'blue'}>{running?'正在生成':action.status==='succeeded'?
            `已生成 ${action.result?.created??0} 个`:action.status}</Tag>}</div>
        {preview&&<p className="workspace-path">继承输入自 {preview.template}。{preview.kspacing?
          `按原扫描间距 ${preview.kspacing} Å⁻¹ 重新生成 K 点。`:'复制原 KPOINTS。'}
          {preview.template_has_potcar?' 同时复制 POTCAR。':' 原算例缺少 POTCAR，可从项目赝势库组装。'}</p>}
        {action?.error&&<Alert type="error" message={action.error}/>}
        <Table<Row> size="small" rowKey={(_,i)=>String(i)} dataSource={rows} pagination={rows.length>8?{pageSize:8}:false}
          columns={[{title:'算例',dataIndex:'label'},
            ...(['a','b','c'] as const).map(axis=>({title:axis+'（Å）',key:axis,render:(_:unknown,row:Row)=>n(row.lengths[axis])})),
            {title:'状态',key:'status',render:(_:unknown,row:Row)=>{
              const receipt=receipts.get(row.workdir)||(row.submission?{...row.submission,workdir:row.workdir}:undefined);
              return <span title={receipt?.reason||receipt?.missing?.join('、')||row.error||row.duplicate}>
                {receipt?submissionLabel(receipt):
                  ({ready:'待生成',existing:'已有或重复',created:'已准备，未提交',generation_failed:'生成失败'}[row.status]||row.status)}
              </span>;
            }}]}/>
        {!!preview?.ready&&(!action||action.status==='failed')&&<Form form={form} layout="vertical" size="small" initialValues={{prepare_lsf:true,prepare_potcar:true}}>
          {!preview.template_has_potcar&&<Form.Item name="prepare_potcar" valuePropName="checked" label="组装缺失的 POTCAR"><Switch/></Form.Item>}
          <Form.Item name="prepare_lsf" valuePropName="checked" label="生成 LSF 脚本"><Switch/></Form.Item>
          {prepareLSF&&<LSFResourceFields form={form} config={config}/>}
          <Space wrap>
            <Button type="primary" disabled={active||pending} onClick={generate}>准备计算文件</Button>
            <Button onClick={onCheckNodes}>查看节点与队列</Button>
          </Space>
        </Form>}
        {simulated&&<Alert type="warning" showIcon message="此批次只做了模拟提交。"
          description="LSF 未分配作业号。现有计算文件可直接用于正式提交。"/>}
        {submission?.error&&<Alert type="error" showIcon message="批量提交任务异常" description={submission.error}/>}
        {prepared&&<Space wrap>
          {!!workdirs.length&&(!submission||simulated)&&<Button type="primary" loading={submitPending} onClick={submitPrepared}>
            正式提交 {workdirs.length} 个作业
          </Button>}
          {submission&&<Button onClick={()=>onShowSubmission(submission.id)}>{simulated?'查看模拟提交结果':'查看批量提交任务'}</Button>}
          {!workdirs.length&&<small>请在作业管理中补齐 POTCAR 和 LSF 脚本后提交。</small>}
        </Space>}
      </>}
    </section>
  </>;
}
