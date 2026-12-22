import {useEffect,useRef,useState} from 'react';
import {Alert, Button, Empty, Form, Input, InputNumber, Modal, Select, Space, Spin, Switch, Table, Tag, Typography} from 'antd';
import {api} from './api';
import JobResult,{isSimulation,submissionLabel,type BatchSubmission} from './JobResult';
import LSFResourceFields,{useResourceConfig} from './LSFResourceFields';
import StructureEditor from './StructureEditor';
import SurfaceSlabSources,{selectedRecentSlab,type RecentSurfaceSlab} from './SurfaceSlabSources';
import SurfaceSupercellFields from './SurfaceSupercellFields';
import './surface-results.css';

const modes = {
  single: '单原子表面吸附', collective: '等价位集体吸附', pair: '两个分离的吸附原子',
  dimer: '二聚体吸附', substitution: '表面／次表面替位', interstitial: '表面下方层间填隙',
};
const sites = [{value:'top',label:'Top 顶位'},{value:'bridge',label:'Bridge 桥位'},
  {value:'fcc_hollow',label:'FCC hollow'},{value:'hcp_hollow',label:'HCP hollow'},{value:'hollow',label:'所有 hollow'}];
const families: Record<string,string> = {strict_periodic_template:'严格周期模板', maximum_separation_fallback:'均匀分散',
  planar:'面内', vertical:'竖直', flat:'平躺', tilted:'倾斜', replace_first_layer:'表面替位', replace_second_layer:'次表面替位'};
const selectOptions = (values: Record<string,string>)=>Object.entries(values).map(([value,label])=>({value,label}));
const elementRule = [{required:true, pattern:/^[A-Z][a-z]?$/, message:'请输入元素符号，例如 O、Te 或 Cu。'}];
const periodicTable='/structure-editor/periodic-table.js';
function ElementInput({id,value,onChange,placeholder}:{id?:string;value?:string;onChange?:(value:string)=>void;placeholder?:string}) {
  return <Input id={id} maxLength={2} value={value} placeholder={placeholder} onChange={e=>onChange?.(e.target.value)}
    suffix={<Button size="small" type="link" onClick={async()=>{
      const {showPeriodicTable}=await import(/* @vite-ignore */ periodicTable);
      showPeriodicTable(onChange,value);
    }}>周期表</Button>}/>;
}

function CoordinateFields({name, labels, minimums, maximums, steps}: {name:string; labels:string[]; minimums:number[]; maximums:number[]; steps:number[]}) {
  return <Space wrap size={8}>{labels.map((label,index)=><Form.Item key={label} name={[name,index]} label={label} preserve={false}
    rules={[{required:true,message:'请填写数值'}]} style={{marginBottom:4}}>
    <InputNumber aria-label={label} min={minimums[index]} max={maximums[index]} step={steps[index]} style={{width:84}}/>
  </Form.Item>)}</Space>;
}

export function AdsorptionParameters({source,recent,onBrowse,onSource,onRecentSource,recentLoading}: {source:string;recent:RecentSurfaceSlab[];
  recentLoading:boolean;
  onBrowse:()=>void;onSource:(path:string)=>void;onRecentSource:(path:string)=>void}) {
  const form=Form.useFormInstance();
  const model=Form.useWatch('model',form)||'single';
  const changingHeight=['single','collective','pair'].includes(model);
  const height=Form.useWatch('height_mode',form)||'radius_scan';
  const policy=Form.useWatch('selective_dynamics_policy',form)||'preserve_source';
  const [coverage,setCoverage]=useState('template');
  const [path,setPath]=useState('');
  const newSurface=!['substitution','interstitial'].includes(model);
  const two=model==='pair'||model==='dimer';
  const first=Form.useWatch('adsorbate_element',form),second=Form.useWatch('second_element',form)||first;
  const [radii,setRadii]=useState<Record<string,number>>({});
  useEffect(()=>{
    if(model==='pair')fetch('/structure-editor/ase-covalent-radii.json').then(r=>r.json()).then(setRadii).catch(()=>{});
  },[model]);
  const defaultDistance=radii[first]&&radii[second]?0.7*(radii[first]+radii[second]):undefined;
  const selectedRecent=selectedRecentSlab(recent,source);
  const filename=source.split(/[\\/]/).at(-1)?.toUpperCase();
  return <>
    <div className="adsorption-model-source">
      <strong>衬底 slab</strong>
      {source&&<>
        <div><Tag color={selectedRecent?'green':undefined}>{selectedRecent?'已收敛 · 优化后 CONTCAR':filename}</Tag></div>
        <Typography.Paragraph copyable className="workspace-path">{source}</Typography.Paragraph>
      </>}
      <p>可在上方「项目文件」中选择已优化表面的 CONTCAR，或选定 POSCAR 作为初始衬底。</p>
      <SurfaceSlabSources source={source} recent={recent} loading={recentLoading} onBrowse={onBrowse} onSelect={onRecentSource}/>
      <Input.Search size="small" aria-label="衬底结构文件路径" placeholder="输入 POSCAR 或 CONTCAR 路径"
        value={path} onChange={e=>setPath(e.target.value)} enterButton="使用" onSearch={value=>{if(value.trim())onSource(value.trim());}}/>
    </div>
    {source&&<>
    <section className="adsorption-model-source adsorption-substrate-settings" aria-label="衬底超胞与固定层">
      <strong>衬底超胞与固定层</strong>
      <SurfaceSupercellFields existingSlab/>
      <Form.Item name="selective_dynamics_policy" label="衬底原子自由度" extra="新增原子允许三个方向优化。">
        <Select options={selectOptions({preserve_source:'保留来源 POSCAR / CONTCAR 的 T/F',bottom_layers:'重新设置固定底层'})}/>
      </Form.Item>
      {policy==='bottom_layers'&&<Form.Item name="fixed_bottom_layers" label="固定底部层数" preserve={false} initialValue={0}
        rules={[{required:true}]} extra="从超胞底面起计数。0 表示衬底原子全部放开。">
        <InputNumber min={0} step={1} precision={0} style={{width:'100%'}}/>
      </Form.Item>}
    </section>
    <Form.Item name="model" label="构型类型" rules={[{required:true}]}>
      <Select options={selectOptions({...modes,dimer:'二聚体吸附（暂未开放）'})} onChange={value=>{
        if(value==='collective')form.setFieldValue('site_types',form.getFieldValue('site_types')?.filter((site:string)=>site!=='hollow'));
      }}/>
    </Form.Item>
    {model==='dimer'?<Alert type="info" showIcon message="功能未完善，暂不提供使用。"/>:<>
    <Form.Item name="adsorbate_element" label={model==='substitution'?'引入元素':two?'第一种元素':'吸附元素'} rules={elementRule}>
      <ElementInput placeholder="例如 Te"/>
    </Form.Item>
    {two&&<Form.Item name="second_element" label="第二种元素" preserve={false} extra="留空时使用同一种元素。"
      rules={[{pattern:/^[A-Z][a-z]?$/,message:'请输入有效元素符号。'}]}><ElementInput placeholder="例如 O"/></Form.Item>}
    {newSurface&&<Form.Item name="site_types" label="高对称位点" preserve={false}
      extra={model==='collective'?'每个候选使用同一类等价位点。留空使用 Top。':'可多选。留空时使用生成器识别到的所有位点。'}>
      <Select mode="multiple" allowClear options={sites.filter(site=>model!=='collective'||site.value!=='hollow')}/>
    </Form.Item>}
    {changingHeight&&<Form.Item name="height_mode" label="高度依据" preserve={false} initialValue="radius_scan">
      <Select options={selectOptions({radius_scan:'共价半径估算',manual:'手动输入高度',reference_bond:'参考结构键长'})}/>
    </Form.Item>}
    {newSurface&&(!changingHeight||height!=='radius_scan')&&<Form.Item name="adsorption_height" label={height==='reference_bond'&&changingHeight?'备用手动高度 (Å)':'表面上方高度 (Å)'}
      preserve={false} initialValue={2} extra={model==='dimer'?'二聚体中靠近表面的原子使用此高度。':'沿表面法向，从最上层计。'} rules={[{required:true}]}>
      <InputNumber min={0.1} step={0.1} style={{width:'100%'}}/>
    </Form.Item>}
    {changingHeight&&height==='radius_scan'&&<Form.Item name="height_sampling_policy" label="高度采样" preserve={false} initialValue="recommended">
      <Select options={selectOptions({recommended:'只用推荐键长',scan:'扫描 0.95 / 1.00 / 1.05 倍键长'})}/>
    </Form.Item>}
    {changingHeight&&height==='reference_bond'&&<Form.Item name="reference_poscars" label="参考结构路径" preserve={false}
      rules={[{required:true,message:'请至少输入一个参考 POSCAR 或 CONTCAR 的路径。'}]} extra="输入已有吸附几何的文件路径，按 Enter 添加；可添加多份。">
      <Select mode="tags" open={false} placeholder="某个参考 POSCAR 或 CONTCAR 文件"/>
    </Form.Item>}
    {model==='collective'&&<>
      <Form.Item label="覆盖度输入方式"><Select aria-label="覆盖度输入方式" value={coverage} onChange={setCoverage}
        options={selectOptions({template:'周期模板',manual:'覆盖度列表',range:'覆盖度扫描',repeat:'指定 m × n'})}/></Form.Item>
      {coverage==='template'&&<Form.Item name="coverage_templates" label="周期模板" preserve={false} initialValue={['2x2']}
        rules={[{required:true,message:'至少选择一个周期模板。'}]} extra="严格周期模板优先；超胞不相容时，显示接近目标覆盖度的分散构型。">
        <Select mode="multiple" options={selectOptions({'2x2':'2×2 · 0.25 ML',sqrt3xsqrt3_R30:'√3×√3–R30° · 1/3 ML'})}/>
      </Form.Item>}
      {coverage==='manual'&&<Form.Item name="coverage_text" label="覆盖度 (ML)" preserve={false} rules={[{required:true}]}
        extra="0 < θ ≤ 1，可输入 0.25、1/3、50%，多项用空格隔开。"><Input placeholder="0.25 1/3 50%"/></Form.Item>}
      {coverage==='range'&&<Form.Item label="覆盖度范围 (ML)" extra="最低覆盖度、最高覆盖度及步长。">
        <CoordinateFields name="coverage_range" labels={['起点','终点','步长']} minimums={[.001,.001,.001]} maximums={[1,1,1]} steps={[.05,.05,.01]}/></Form.Item>}
      {coverage==='repeat'&&<Form.Item label="每 m × n 个表面原胞吸附一个" extra="m 与 n 为正整数。">
        <CoordinateFields name="coverage_repeat" labels={['m','n']} minimums={[1,1]} maximums={[30,30]} steps={[1,1]}/></Form.Item>}
      <Form.Item name="allow_large_output" label="允许超过 100 个候选" valuePropName="checked" preserve={false}>
        <Switch size="small"/></Form.Item>
    </>}
    {model==='pair'&&<Form.Item name="min_distance" label="两个吸附原子的最小间距 (Å)" preserve={false}
      extra="留空时取两个吸附元素共价半径之和的 70%。">
      <InputNumber min={.1} step={.05} placeholder={defaultDistance?.toFixed(3)} style={{width:'100%'}}/>
    </Form.Item>}
    {model==='substitution'&&<>
      <Form.Item name="substitution_layers" label="替换层" preserve={false} initialValue={['first_layer','second_layer']}
        rules={[{required:true}]}><Select mode="multiple" options={selectOptions({first_layer:'最外表面层',second_layer:'第二层'})}/></Form.Item>
      <Form.Item name="substitution_element" label="仅替换指定衬底元素" preserve={false} rules={[{pattern:/^[A-Z][a-z]?$/,message:'请输入元素符号。'}]}>
        <ElementInput placeholder="留空时遍历可替换元素"/></Form.Item>
    </>}
    {model==='interstitial'&&<Alert type="info" showIcon message="在第一、第二层间找空隙，每个候选填入一个原子，最多生成三个候选。" style={{marginBottom:12}}/>}
    <Form.Item name="prepare_potcar" label="为候选组装 POTCAR" valuePropName="checked"
      extra="同一元素组共用相同赝势和顺序。项目赝势库缺失时保留生成的结构供查看。">
      <Switch size="small"/>
    </Form.Item>
    </>}
    </>}
  </>;
}

type Candidate = {poscar:string;workdir:string;site_type?:string;site_label?:string;adsorbate_count:number;
  actual_coverage?:number;requested_coverage?:number;generation_mode?:string;orientation?:string;
  adsorption_height_A?:number;selective_dynamics_policy:string;selective_dynamics_fixed_atoms:number;
  adsorption_heights_A?:(number|null)[];
  species_order:string[];potcar_group:string;potcar_status:string;incar_error?:string;target?:{site_label:string}};
type Group = {id:string;species_order:string[];cases:number;status:string;error?:string};
type Result = {model:keyof typeof modes;source:string;output_root:string;rows:Candidate[];potcar_groups:Group[];errors:Record<string,unknown>[];
  equivalent_candidates_skipped?:number;
  substrate?:{supercell:{mode:string;label:string;matrix2d:number[][];determinant:number};atom_count:number;
    selective_dynamics_policy:string;fixed_bottom_layers:number}};
const status: Record<string,[string,string]> = {assembled:['已组装','green'],unavailable:['缺少赝势','gold'],not_requested:['未组装','default']};

type Review={index:number;has_poscar:boolean;removed:boolean;protected:boolean;removable:boolean;submit_ready:boolean;
  missing:string[];edited:boolean;fixed_atoms?:number;receipt?:{status?:string;reason?:string}};
type JobTask={id:string;status:string;error?:string;result?:BatchSubmission};
export function AdsorptionModelsResult({task,tasks,projectId,projectName,projectRoot,onBrowse,onNodes,onSubmit}: {
  task:{id:string;status:string;error?:string;result?:Result};tasks:JobTask[];
  projectId:string;projectName:string;projectRoot:string;onBrowse:(path:string)=>void;onNodes:()=>void;
  onSubmit:(params:Record<string,unknown>,id:string)=>Promise<JobTask|undefined>}) {
  const [index,setIndex]=useState<number>();
  const [saved,setSaved]=useState<string>();
  const [form]=Form.useForm(),[modal,holder]=Modal.useModal();
  const [review,setReview]=useState<Review[]>([]),[problem,setProblem]=useState(''),[busy,setBusy]=useState(false);
  const [checked,setChecked]=useState<number[]>([]),[submission,setSubmission]=useState<JobTask>();
  const [full,setFull]=useState(false),[editorVersion,refreshEditor]=useState(0);
  const editor=useRef<HTMLElement>(null);
  const config=useResourceConfig(projectId);
  const job=submission&&(tasks.find(row=>row.id===submission.id)||submission);
  const active=job&&['queued','running'].includes(job.status);
  const endpoint=`/projects/${projectId}/adsorption-runs/${task.id}`;
  function loadReview(){
    return api(endpoint).then(value=>{setReview(value.rows);setProblem('');}).catch(e=>setProblem(e.message));
  }
  useEffect(()=>{if(task.status==='succeeded')void loadReview();},[endpoint,task.status,job?.status]);
  useEffect(()=>{
    const update=()=>setFull(document.fullscreenElement===editor.current);
    document.addEventListener('fullscreenchange',update);
    return()=>document.removeEventListener('fullscreenchange',update);
  },[]);
  if(task.status!=='succeeded'||!task.result)return ['queued','running'].includes(task.status)?<Space><Spin size="small"/>正在生成吸附模型…</Space>:
    <Alert type="error" showIcon message={task.error||'吸附模型未生成'}/>;
  const result=task.result;
  const selected=index===undefined?undefined:result.rows[index];
  const reviewMap=new Map(review.map(item=>[item.index,item]));
  const rows=result.rows.map((row,index)=>({...row,index,review:reviewMap.get(index)})).filter(row=>!row.review?.removed);
  const ready=rows.filter(row=>checked.includes(row.index)&&row.review?.submit_ready);
  const relative=(value:string)=>value.replaceAll('\\','/');
  const inProject=(path:string)=>relative(path).startsWith(relative(projectRoot).replace(/\/$/,'')+'/');
  const download=(path:string)=>`/api/projects/${projectId}/download?`+new URLSearchParams({path});
  const coverage=(value?:number)=>typeof value==='number'?`${Number(value.toFixed(5))} ML`:'—';
  async function changeCase(action:'remove'|'apply',id:number){
    const params=new URLSearchParams({index:String(id)});
    if(action==='apply'&&saved)params.set('edited_poscar',saved);
    setBusy(true);
    try{
      const response=await api(endpoint+'/'+action+'?'+params,{});
      setReview(response.rows);setProblem('');setSaved(undefined);
      setChecked(old=>old.filter(value=>value!==id));
      if(action==='remove'&&index===id)setIndex(undefined);
      if(action==='apply')refreshEditor(n=>n+1);
    }catch(e){setProblem(e instanceof Error?e.message:String(e));}
    finally{setBusy(false);}
  }
  async function submit(){
    setBusy(true);
    try{
      const params=await form.validateFields();
      const receipt=await onSubmit({...params,nodes:params.nodes??null,workdirs:ready.map(row=>row.workdir)},task.id);
      if(receipt){setSubmission(receipt);setChecked([]);}
    }finally{setBusy(false);}
  }
  return <article className="surface-results adsorption-model-results">
    {holder}
    <header><h2>{modes[result.model]}</h2><Space wrap>{inProject(result.output_root)&&<>
      <Button size="small" onClick={()=>onBrowse(result.output_root)}>打开批次目录</Button>
      <Button size="small" href={download(result.output_root+'/adsorption_models.json')}>下载批次记录</Button></>}</Space></header>
    <Typography.Paragraph copyable className="workspace-path">{result.source}</Typography.Paragraph>
    {result.substrate&&<div className="surface-energy-reference">
      <b>{result.substrate.supercell.mode==='none'?'保持来源晶胞':result.substrate.supercell.mode==='matrix2d'?'二维矩阵超胞':result.substrate.supercell.label}</b>
      <code>{JSON.stringify(result.substrate.supercell.matrix2d)}</code><span>面积 ×{result.substrate.supercell.determinant}</span>
      <span>衬底 {result.substrate.atom_count} 个原子</span>
      <span>{result.substrate.selective_dynamics_policy==='preserve_source'?'保留来源 T/F':`固定底部 ${result.substrate.fixed_bottom_layers} 层`}</span>
    </div>}
    <div className="surface-facts"><div><small>当前候选</small><strong>{rows.length}</strong></div>
      <div><small>POTCAR 元素组</small><strong>{result.potcar_groups.length}</strong></div><div><small>拒绝或异常</small><strong>{result.errors.length}</strong></div></div>
    {!!result.equivalent_candidates_skipped&&<Tag>已合并 {result.equivalent_candidates_skipped} 个等价候选</Tag>}
    {result.potcar_groups.map(group=><div key={group.id} className="surface-energy-reference">
      <b>{group.id}</b><span>{group.species_order.join(' → ')}</span><span>{group.cases} 个候选</span>
      <Tag color={status[group.status]?.[1]} title={group.error}>{status[group.status]?.[0]}</Tag></div>)}
    {result.potcar_groups.length>1&&<Alert type="info" showIcon message="候选的实际元素集合不同。每个元素组内共用一个 POTCAR，组之间分别组装。"/>}
    {result.rows.some(row=>row.incar_error)&&<Alert type="warning" showIcon
      message="部分候选缺少 INCAR" description="自动 ENCUT 需要项目赝势库。候选仍可查看、编辑和导出；计算前需补齐输入。"/>}
    {result.errors.length>0&&<details><summary>几何筛选与错误明细</summary><ul>{result.errors.map((e,n)=><li key={n}>
      {[e.site_label||e.site_type,e.error||e.reason].filter(Boolean).map(String).join(' · ')||JSON.stringify(e)}</li>)}</ul></details>}
    {problem&&<Alert type="error" showIcon message={problem} action={<Button size="small" onClick={loadReview}>重新检查</Button>}/>}
    {rows.length?<section><h3>候选列表</h3>
      <Table size="small" rowKey="index" dataSource={rows} scroll={{x:800}}
        rowClassName={item=>item.index===index?'surface-chosen':''} pagination={{defaultPageSize:10,showSizeChanger:true}}
        rowSelection={{selectedRowKeys:checked,onChange:keys=>setChecked(keys.map(Number)),
          getCheckboxProps:row=>({disabled:busy||active||!row.review?.submit_ready})}}
        columns={[
          {title:'位点 / 类型',render:(_,item)=>{
            const site=item.site_type||item.site_label||item.target?.site_label||item.orientation||'层间空隙';
            const variant= item.generation_mode||item.orientation;
            return <>{families[site]||site}{variant&&variant!==site&&<small> · {families[variant]||variant}</small>}</>;
          }},
          {title:'引入原子',dataIndex:'adsorbate_count'},
          {title:'请求 / 实际覆盖度',render:(_,item)=>`${coverage(item.requested_coverage)} / ${coverage(item.actual_coverage)}`},
          {title:'高度 (Å)',render:(_,item)=>item.adsorption_heights_A?.some(h=>h!=null)?
            item.adsorption_heights_A.map(h=>h?.toFixed(3)||'—').join(' / '):item.adsorption_height_A?.toFixed(3)||'—'},
          {title:'固定原子',render:(_,row)=>row.review?.fixed_atoms??row.selective_dynamics_fixed_atoms},
          {title:'输入状态',render:(_,r)=><Space size={4} wrap><Tag color={status[r.potcar_status]?.[1]}>{r.potcar_group}</Tag>
            {r.review?.edited&&<Tag color="blue">已应用编辑</Tag>}
            {!!r.review?.missing.length&&<Tag color="gold">缺 {r.review.missing.join('、')}</Tag>}
            {r.review?.receipt?.status&&<Tag>{submissionLabel({workdir:r.workdir,status:r.review.receipt.status})}</Tag>}</Space>},
          {title:'操作',render:(_,item)=><Space wrap size={4}>
            <Button size="small" type={item.index===index?'primary':'default'} disabled={!inProject(item.poscar)||item.review?.has_poscar===false}
              onClick={()=>{if(item.index!==index){setIndex(item.index);setSaved(undefined);}
                requestAnimationFrame(()=>editor.current?.scrollIntoView({block:'start'}));}}>查看与编辑</Button>
            {inProject(item.poscar)&&<Button size="small" type="link" href={download(item.poscar)}>POSCAR</Button>}
            <Button size="small" danger disabled={busy||active||!item.review?.removable} onClick={()=>modal.confirm({
              title:'删除此吸附候选？',content:'算例目录会移入项目回收区。',okText:'移入回收区',okButtonProps:{danger:true},
              onOk:()=>changeCase('remove',item.index),
            })}>删除</Button>
          </Space>},
        ]}/></section>:<Empty description="没有符合当前参数的候选结构"/>}
    {selected&&<section ref={editor} className="adsorption-model-editor">
      <header><h3>候选结构编辑 · WEAS × ASE</h3><Space>
        <Button size="small" onClick={async()=>{if(full)await document.exitFullscreen();else await editor.current?.requestFullscreen();}}>
          {full?'退出全屏':'全屏编辑'}</Button>
        <Button size="small" disabled={full} onClick={()=>{setIndex(undefined);setSaved(undefined);}}>收起</Button>
      </Space></header>
      {saved&&<Alert type="success" showIcon message="已另存编辑后的 POSCAR" description={saved}
        action={<Button size="small" disabled={busy||active||!reviewMap.get(index!)?.submit_ready}
          onClick={()=>changeCase('apply',index!)}>将编辑应用到本算例</Button>}/>}
      <StructureEditor key={selected.poscar+editorVersion} projectId={projectId} projectName={projectName} path={selected.poscar}
        workflow="05" surfaceSlab viewportHeight={full?'calc(100dvh - 100px)':'min(900px,85dvh)'} onSaved={value=>setSaved(value.path)}/>
    </section>}
    <section><header><h3>提交已选吸附算例</h3><Button size="small" onClick={onNodes}>查看队列与节点</Button></header>
      <p>编辑结果另存后，可先应用到算例，再勾选并提交。继续使用 SurfaceKit 的表面输入预检和 LSF 队列配置。</p>
      <Form form={form} layout="vertical" size="small" initialValues={{surface_inputs:'complete',dry_run:false}}>
        <div className="surface-job-controls"><LSFResourceFields form={form} config={config}/><div>
          <Form.Item name="surface_inputs" label="表面输入检查"><Select options={[
            {value:'complete',label:'检查并补齐缺失输入'},{value:'verify',label:'仅检查已有输入'},
          ]}/></Form.Item>
          <Form.Item name="dry_run" label="仅模拟提交" valuePropName="checked"><Switch/></Form.Item>
        </div></div>
        <Button type="primary" loading={busy||active} disabled={!ready.length||!!saved} onClick={submit}>提交已选 {ready.length} 个算例</Button>
      </Form>
      {job?.error&&<Alert type="error" showIcon message={job.error}/>}
      {job?.result&&<><h3>{isSimulation(job.result)?'模拟提交回执':'LSF 提交回执'}</h3><JobResult result={job.result} batchSubmission/></>}
    </section>
  </article>;
}
