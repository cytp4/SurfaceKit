import {useEffect,useId,useMemo,useState,type ComponentProps} from 'react';
import {Alert,Button,Empty,Select,Space,Spin,Table,Tag,Typography} from 'antd';
import {ReloadOutlined} from '@ant-design/icons';
import {api} from './api';
import BulkScanFollowup,{type LengthAxis,type Lengths,type PlotFollowup} from './BulkScanFollowup';
import {plotArea,svgPoint,useEOSViewport} from './eosViewport';
import './workspaces.css';

type Scan={name:string;root:string;case_count:number;converged_count:number;analysis_missing:boolean;
  updated:number;best_energy:number|null;eos_success:boolean;response_fit_reliable?:boolean};
type Case={directory:string;energy:number|null;status:string;reason?:string;metrics?:Record<string,number>|null};
type Axis='a'|'b'|'c'|'volume'|'energy';
type Fit={applicable?:boolean;success?:boolean;reliable?:boolean;message?:string;warnings?:string[];
  v0?:number;e0?:number;b0?:number;b0_GPa?:number;b1?:number;r_squared?:number;rmse_meV_per_atom?:number;
  optimum_lattice?:Record<string,number>;optimum_energy_eV?:number;parameter_names?:string[];interpretation?:string;
  files?:Record<string,string>};
type Analysis={root:string;case_count:number;converged_count:number;crystal_system?:string;
  independent_parameters?:string[];results:Case[];files?:Record<string,string>;eos?:Fit;lattice_response_fit?:Fit;
  kpoints?:{consistent?:boolean}};
export type EOSResult={scan_root:string;analyses:Analysis[]};

const finite=(n:unknown):n is number=>typeof n==='number'&&Number.isFinite(n);
const format=(n:unknown,digits=4)=>finite(n)?n.toLocaleString('zh-CN',{maximumFractionDigits:digits,useGrouping:false}):'—';
const basename=(path:string)=>path.split(/[\\/]/).filter(Boolean).at(-1)||path;
const labels:Record<Axis,string>={a:'a（Å）',b:'b（Å）',c:'c（Å）',volume:'体积（Å³）',energy:'相对能量 ΔE（meV/atom）'};
const states:Record<string,string>={CONVERGED:'已收敛',NOT_CONVERGED:'未收敛',MISSING_OUTCAR:'缺少 OUTCAR',MISSING_ENERGY:'缺少能量',UNREADABLE:'无法读取'};

export function RecentBulkScans({projectId,scan,revision,onSelect,onOpen}:{
  projectId:string;scan:string;revision:string;onSelect:(root:string)=>void;onOpen:(root:string)=>void;
}) {
  const [scans,setScans]=useState<Scan[]>([]),[pending,setPending]=useState(false),[error,setError]=useState('');
  const [refresh,setRefresh]=useState(0);
  useEffect(()=>{
    let active=true;
    setPending(true);setError('');
    api(`/projects/${projectId}/bulk-recent`).then(rows=>{if(active)setScans(rows);})
      .catch(e=>{if(active)setError(e.message);}).finally(()=>{if(active)setPending(false);});
    return ()=>{active=false;};
  },[projectId,revision,refresh]);
  return <section className="recent-scans">
    <div className="recent-scans-head"><strong>近期体相扫描</strong>
      <Button size="small" type="text" icon={<ReloadOutlined/>} aria-label="刷新近期扫描" loading={pending} onClick={()=>setRefresh(n=>n+1)}/>
    </div>
    {error&&<Alert type="warning" message="近期列表读取失败。仍可手动选择扫描目录。" description={error}/>}
    {!scans.length&&!error&&<small>{pending?'正在查找体相扫描…':'当前项目暂无扫描记录。可手动选择扫描目录。'}</small>}
    {scans.map(item=><div key={item.root} className={'recent-scan'+(scan===item.root?' selected':'')}>
      <button type="button" onClick={()=>onSelect(item.root)} title={item.root} aria-pressed={scan===item.root}>
        <strong>{item.name}</strong><small>{new Date(item.updated*1000).toLocaleString('zh-CN')} · {item.case_count} 个算例</small>
        <small>{item.analysis_missing?'待分析':`已收敛 ${item.converged_count}/${item.case_count} · 最低 E₀ ${format(item.best_energy,6)} eV`}</small>
      </button>
      {!item.analysis_missing&&<Button size="small" type="link" onClick={()=>{onSelect(item.root);onOpen(item.root);}}>查看已有结果</Button>}
    </div>)}
  </section>;
}

function chartDomain(values:number[],padding=.05):[number,number] {
  if(!values.length)return [0,1];
  const min=Math.min(...values),max=Math.max(...values);
  const margin=(max-min||Math.max(Math.abs(min)*.01,.001))*padding;
  return [min-margin,max+margin];
}

function EnergyPlot({analysis,selected,onSelect,followup}:{
  analysis:Analysis;selected:string;onSelect:(directory:string)=>void;followup:PlotFollowup;
}) {
  const [projection,setProjection]=useState('a/energy');
  const colorId=useId();
  const pairs=(analysis.independent_parameters||[]).filter(p=>['a','b','c'].includes(p));
  const rows=analysis.results.filter(row=>row.status==='CONVERGED'&&finite(row.energy));
  const enabled=(value:string)=>{
    const [a,b]=value.split('/');
    const group=followup.groups.find(g=>g.includes(a as LengthAxis));
    return !followup.picking||!!group&&(b==='energy'||followup.groups.some(g=>g!==group&&g.includes(b as LengthAxis)));
  };
  const options=[...(['a','b','c'] as const).filter(axis=>rows.some(row=>finite(row.metrics?.[axis])))
    .map(axis=>({value:axis+'/energy',label:axis+'–能量'})),{value:'volume/energy',label:'体积–能量'},
    ...pairs.flatMap((left,i)=>pairs.slice(i+1).map(right=>({value:left+'/'+right,label:`${left}–${right} 能量投影` })))
  ].map(option=>({...option,disabled:!enabled(option.value)}));
  const shown=options.find(o=>o.value===projection&&!o.disabled)||options.find(o=>!o.disabled)||options[0];
  const [xAxis,yAxis]=shown.value.split('/') as Axis[];
  const best=rows.reduce<Case|undefined>((previous,row)=>!previous||row.energy!<previous.energy!?row:previous,undefined);
  const atomCount=best?.metrics?.num_atoms;
  const comparable=finite(atomCount)&&atomCount>0&&rows.every(row=>row.metrics?.num_atoms===atomCount);
  const minimum=best?.energy??0, delta=(e:number)=>comparable?(e-minimum)*1000/atomCount:e-minimum;
  const points=rows.flatMap(row=>{
    const x=row.metrics?.[xAxis],z=delta(row.energy!),y=yAxis==='energy'?z:row.metrics?.[yAxis];
    return finite(x)&&finite(y)?[{row,x,y,z}]:[];
  });
  const eos=analysis.eos;
  const response=analysis.lattice_response_fit;
  const low=Math.min(...points.map(p=>p.x)),high=Math.max(...points.map(p=>p.x));
  const metric=points[0]?.row.metrics;
  const oneDimensional=(analysis.independent_parameters?.length??1)===1;
  const referenceVolume=metric?.volume,referenceLength=metric?.[xAxis];
  const volumeAt=(value:number)=>xAxis==='volume'?value:
    referenceVolume&&referenceLength?referenceVolume*(value/referenceLength)**3:NaN;
  const xAtVolume=(value?:number)=>finite(value)?xAxis==='volume'?value:
    referenceVolume&&referenceLength?referenceLength*(value/referenceVolume)**(1/3):undefined:undefined;
  let curve:{x:number;y:number}[]=[];
  if(yAxis==='energy'&&oneDimensional&&eos?.success&&finite(eos.v0)&&eos.v0>0&&finite(eos.e0)&&finite(eos.b0)&&finite(eos.b1)&&low>0&&high>low){
    const {v0,e0,b0,b1}=eos;
    curve=Array.from({length:121},(_,i)=>{
      const x=low+(high-low)*i/120,d=(v0/volumeAt(x))**(2/3)-1;
      return {x,y:delta(e0+(9*v0*b0/16)*d*d*(2+(b1-4)*d))};
    }).filter(point=>finite(point.y));
  }
  const fitX=yAxis==='energy'&&oneDimensional&&eos?.success?xAtVolume(eos.v0):
    response?.reliable?response.optimum_lattice?.[xAxis]:undefined;
  const fitEnergy=oneDimensional&&eos?.success?eos.e0:response?.optimum_energy_eV;
  const fitY=yAxis==='energy'?(finite(fitEnergy)?delta(fitEnergy):undefined):response?.optimum_lattice?.[yAxis];
  const mark=finite(fitX)&&finite(fitY)&&fitX>=low&&fitX<=high?{x:fitX,y:fitY}:undefined;
  const drafts=followup.drafts.flatMap(draft=>{
    const x=draft.lengths[xAxis as LengthAxis],y=draft.lengths[yAxis as LengthAxis];
    return finite(x)&&(yAxis==='energy'||finite(y))?[{id:draft.id,x,y}]:[];
  });
  const view=useEOSViewport(shown.value,{
    x:chartDomain([...points.map(p=>p.x),...drafts.map(p=>p.x)]),
    y:chartDomain([...points.map(p=>p.y),...curve.map(p=>p.y),...(mark?[mark.y]:[]),
      ...drafts.flatMap(p=>finite(p.y)?[p.y]:[])]),
  },yAxis!=='energy',!!points.length);
  const {x:[x0,x1],y:[y0,y1]}=view.limits;
  if(!best)return <Empty image={Empty.PRESENTED_IMAGE_SIMPLE} description="尚无已收敛且有能量的扫描点"/>;
  if(!points.length)return <Empty description="当前投影没有足够的晶格数据"/>;
  const x=(value:number)=>70+580*(value-x0)/(x1-x0),y=(value:number)=>276-248*(value-y0)/(y1-y0);
  const digits=(span:number)=>Math.max(3,Math.min(8,Math.ceil(-Math.log10(span/5))+1));
  const ticks=Array.from({length:6},(_,i)=>i/5);
  const maxDelta=Math.max(...points.map(p=>p.z));
  const paint=(v:number)=>`hsl(${188+102*v/(maxDelta||1)} 55% ${37+24*v/(maxDelta||1)}%)`;
  const unit=comparable?'meV/atom':'eV/晶胞';
  const selectedRow=points.find(p=>p.row.directory===selected);
  return <section className="eos-plot">
    <div className="eos-chart-heading"><strong>扫描能量分布</strong><Space wrap>
      <Select size="small" aria-label="EOS 图表投影" options={options} value={shown.value} onChange={setProjection}/>
      <Button size="small" type={followup.picking?'primary':'default'} aria-pressed={followup.picking}
        disabled={followup.pickDisabled} onClick={followup.onTogglePicking}>{followup.picking?'结束图上选点':'图上选点'}</Button>
      <Button size="small" onClick={()=>view.zoom(1.6)}>缩小</Button>
      <Button size="small" onClick={view.reset}>复位视图</Button>
    </Space></div>
    <small>{followup.picking?'单击加入待算点，拖动平移，滚轮缩放。':'拖动平移，滚轮缩放。晶格常数以原扫描使用的晶胞为准。'}</small>
    <svg viewBox="0 0 680 333" role="group" aria-label="可选择的已收敛能量点" ref={view.element}
      onPointerDown={view.onPointerDown} onPointerMove={view.onPointerMove} onPointerUp={view.onPointerUp}
      onPointerCancel={view.onPointerCancel} onPointerLeave={view.onPointerLeave}
      className={`eos-canvas ${view.dragging?'eos-dragging':followup.picking?'eos-picking':''}`} onClick={event=>{
        if(view.wasDragged()||!followup.picking||shown.disabled)return;
        const pos=svgPoint(event.currentTarget,event.clientX,event.clientY);
        if(!pos||pos.x<plotArea.left||pos.x>plotArea.right||pos.y<plotArea.top||pos.y>plotArea.bottom)return;
        const selected:Lengths={[xAxis]:Number((x0+(x1-x0)*(pos.x-70)/580).toFixed(6))};
        if(yAxis!=='energy')selected[yAxis as LengthAxis]=Number((y0+(y1-y0)*(276-pos.y)/248).toFixed(6));
        followup.onPick(selected);
      }}>
      <defs><linearGradient id={colorId}><stop stopColor={paint(0)}/><stop offset="100%" stopColor={paint(maxDelta)}/></linearGradient>
        <clipPath id={colorId+'-view'}><rect x="70" y="28" width="580" height="248"/></clipPath></defs>
      <rect x="70" y="28" width="580" height="248" fill="transparent" aria-hidden="true"/>
      {ticks.map(t=>{const a=x0+(x1-x0)*t,b=y0+(y1-y0)*t;return <g key={t}>
        <path d={`M${x(a)},28V276 M70,${y(b)}H650`} className="eos-grid"/>
        <text x={x(a)} y="295" textAnchor="middle">{format(a,digits(x1-x0))}</text>
        <text x="62" y={y(b)+4} textAnchor="end">{format(b,digits(y1-y0))}</text>
      </g>;})}
      <text x="360" y="321" textAnchor="middle">{labels[xAxis]}</text>
      <text x="15" y="149" transform="rotate(-90 15 149)" textAnchor="middle">{yAxis==='energy'?`相对能量 ΔE（${unit}）`:labels[yAxis]}</text>
      <g clipPath={`url(#${colorId}-view)`}>
      {curve.length>1&&<polyline className="eos-fit-line" points={curve.map(p=>`${x(p.x)},${y(p.y)}`).join(' ')}/>}
      {points.filter(p=>p.x>=x0&&p.x<=x1&&p.y>=y0&&p.y<=y1).map(p=><circle key={p.row.directory} cx={x(p.x)} cy={y(p.y)} r={p.row.directory===selected?7:p.row===best?6:4.5}
        className={p.row.directory===selected?'eos-selected':p.row===best?'eos-best':''}
        fill={yAxis==='energy'?'#16877b':paint(p.z)} tabIndex={0} role="button"
        aria-label={`${p.row.directory}，ΔE ${format(p.z)} ${unit}`}
        onClick={event=>{event.stopPropagation();if(!view.wasDragged())onSelect(p.row.directory);}}
        onKeyDown={event=>{if(event.key==='Enter'||event.key===' '){event.preventDefault();onSelect(p.row.directory);}}}>
        <title>{p.row.directory} · E₀ {format(p.row.energy,8)} eV · ΔE {format(p.z)} {unit}</title>
      </circle>)}
      {mark&&<path className="eos-optimum" d={`M${x(mark.x)},${y(mark.y)-8}l8,8l-8,8l-8,-8z`}><title>拟合极小值</title></path>}
      {drafts.map(draft=>{
        const cx=x(draft.x),cy=finite(draft.y)?y(draft.y):270;
        return <path key={draft.id} className="eos-draft" d={`M${cx},${cy-5}l5,9h-10z`}><title>待计算晶格</title></path>;
      })}
      </g>
      {yAxis!=='energy'&&<g><rect x="454" y="8" width="126" height="7" fill={`url(#${colorId})`}/>
        <text x="449" y="16" textAnchor="end">0</text><text x="586" y="16">{format(maxDelta,2)} {unit}</text></g>}
    </svg>
    <Space wrap size={16} className="eos-chart-key"><span>● 已收敛算例</span><span>◎ 最低已计算点</span>
      {!!curve.length&&<span>┄ Birch–Murnaghan 拟合</span>}{mark&&<span>◆ 拟合极小值</span>}
      {!!drafts.length&&<span>△ 待算点{yAxis==='energy'?'（沿横轴标记）':''}</span>}</Space>
    {selectedRow&&<div className="eos-point-detail">{selectedRow.row.directory} · E₀ {format(selectedRow.row.energy,8)} eV
      · ΔE {format(selectedRow.z)} {unit} · V {format(selectedRow.row.metrics?.volume)} Å³
      {' · '}{(['a','b','c'] as const).map(axis=>axis+' '+format(selectedRow.row.metrics?.[axis],6)+' Å').join(' · ')}</div>}
  </section>;
}

function ReportFigure({projectId,path,label}:{projectId:string;path:string;label:string}) {
  const [open,setOpen]=useState(false),[image,setImage]=useState(''),[error,setError]=useState('');
  useEffect(()=>{
    if(!open||image||error)return;
    let active=true;
    api(`/projects/${projectId}/file?`+new URLSearchParams({path,limit:String(2*1024*1024)}))
      .then(result=>{
        if(!active)return;
        if(result.truncated||result.mime!=='image/png')setError('图片无法在此处预览，请使用 PNG 下载。');
        else setImage('data:image/png;base64,'+result.data_base64);
      }).catch(e=>{if(active)setError(e.message);});
    return ()=>{active=false;};
  },[open,image,error,path,projectId]);
  return <details className="eos-report-figure" onToggle={event=>setOpen(event.currentTarget.open)}>
    <summary>查看{label}报告图</summary>
    {image?<img src={image} alt={label+'报告图'}/>:error?<Alert type="warning" message={error}/>:open&&<Spin size="small"/>}
  </details>;
}

type FollowupProps=Pick<ComponentProps<typeof BulkScanFollowup>,
  'onLaunch'|'onSubmitPrepared'|'onShowSubmission'|'onCheckNodes'|'tasks'|'preparationId'>&{onRefit:(root:string)=>void};
export default function BulkEOSResult({result,projectId,projectRoot,followup}:{
  result:EOSResult;projectId:string;projectRoot:string;followup:FollowupProps;
}) {
  const [chosen,setChosen]=useState(''),[selected,setSelected]=useState('');
  const analysis=result.analyses.find(a=>a.root===chosen)||result.analyses[0];
  const best=useMemo(()=>analysis?.results.filter(r=>r.status==='CONVERGED'&&finite(r.energy))
    .reduce<Case|undefined>((previous,row)=>!previous||row.energy!<previous.energy!?row:previous,undefined),[analysis]);
  if(!analysis)return <Empty description="所选目录下没有体相扫描结果"/>;
  const {root,eos,lattice_response_fit:response}=analysis;
  const fitMethod=response?.applicable?'局部二次响应面':'Birch–Murnaghan EOS';
  const fitOK=response?.applicable?response.reliable:eos?.success;
  const eosScale=eos?.success&&finite(eos.v0)&&best?.metrics?.volume?(eos.v0/best.metrics.volume)**(1/3):undefined;
  const parameters=(metrics?:Record<string,number>)=>metrics?
    ['a','b','c'].map(axis=>axis+' '+format(metrics[axis])+' Å').join(' · '):'—';
  const downloadable=[{files:eos?.files,label:'体积–能量'}, {files:response?.files,label:'晶格能量响应面'}];
  const safe=projectRoot.replace(/\\/g,'/').replace(/\/$/,'')+'/';
  const link=(path?:string)=>path?.replace(/\\/g,'/').startsWith(safe)?
    '/api/projects/'+projectId+'/download?'+new URLSearchParams({path}):undefined;
  const numberCol=(label:string,axis:string)=>({title:label,key:axis,render:(_:unknown,row:Case)=>format(row.metrics?.[axis]),
    sorter:(a:Case,b:Case)=>(a.metrics?.[axis]??Infinity)-(b.metrics?.[axis]??Infinity)});
  return <article className="bulk-eos-result">
    <div className="eos-chart-heading"><div><h2>EOS 拟合与扫描分析</h2><Tag color="cyan">{fitMethod}</Tag>
      <Tag color={fitOK?'green':'gold'}>{fitOK?'拟合可用':'以最低已计算点为参考'}</Tag></div>
      {result.analyses.length>1&&<Select showSearch optionFilterProp="label" aria-label="选择扫描结果" value={root}
        options={result.analyses.map(a=>({value:a.root,label:basename(a.root)}))}
        onChange={value=>{setChosen(value);setSelected('');}}/>}</div>
    <Typography.Paragraph className="workspace-path" copyable>{root}</Typography.Paragraph>
    <div className="eos-metrics">
      <div><small>已收敛 / 总算例</small><strong>{analysis.converged_count} / {analysis.case_count}</strong>
        <small>{analysis.crystal_system||'晶系未记录'} · {(analysis.independent_parameters||[]).join(' / ')||'扫描变量未记录'}</small></div>
      <div><small>最低已计算能量</small><strong>{format(best?.energy,8)} eV</strong><small>{parameters(best?.metrics||undefined)}</small></div>
      <div><small>{response?.applicable?'拟合残差 RMSE':'拟合平衡体积 V₀'}</small><strong>{response?.applicable?
        format(response.rmse_meV_per_atom)+' meV/atom':format(eos?.v0)+' Å³'}</strong>
        <small>{response?.applicable?`R² ${format(response.r_squared)}`:`B₀ ${format(eos?.b0_GPa,2)} GPa`}</small></div>
    </div>
    {response?.reliable&&response.optimum_lattice&&<p>拟合晶格 · {parameters(response.optimum_lattice)} · V₀ {format(response.optimum_lattice.volume)} Å³ · E₀ {format(response.optimum_energy_eV,8)} eV</p>}
    {eos?.success&&finite(eos.e0)&&<p>拟合平衡能量 E₀ {format(eos.e0,8)} eV{finite(eos.b1)&&` · B₀′ ${format(eos.b1)}`}
      {eosScale&&best?.metrics&&<> · 拟合晶格 {parameters(Object.fromEntries(['a','b','c'].map(axis=>[axis,best.metrics![axis]*eosScale])))}</>}</p>}
    {eos?.interpretation&&<Alert type="info" message="固定形状的各向同性扫描。拟合优化体积，晶格比例与夹角保持固定。"/>}
    {analysis.kpoints?.consistent===false&&<Alert type="warning" message="算例的 K 点设置不一致，请核对拟合所用能量。"/>}
    {!fitOK&&!!(response?.warnings?.length||response?.message||eos?.message)&&<Alert type="warning"
      message="拟合诊断" description={response?.applicable?(response.warnings?.join(' ')||response.message):eos?.message}/>}
    <BulkScanFollowup key={followup.preparationId||root} root={root} projectId={projectId} {...followup} onRefit={()=>followup.onRefit(root)}
      renderPlot={state=><EnergyPlot analysis={analysis} selected={selected||best?.directory||''} onSelect={setSelected} followup={state}/>}/>
    {downloadable.flatMap(({files,label})=>files?.png&&link(files.png)?
      [<ReportFigure key={files.png} path={files.png} projectId={projectId} label={label}/>]:[])}
    <Space wrap>{downloadable.flatMap(({files,label})=>['png','pdf'].flatMap(ext=>{
      const href=link(files?.[ext]);return href?[<Button size="small" href={href} key={label+ext}>{label} {ext.toUpperCase()}</Button>]:[];
    }))}{link(analysis.files?.csv)&&<Button size="small" href={link(analysis.files?.csv)}>算例 CSV</Button>}</Space>
    <h3>扫描算例</h3>
    <Table<Case> size="small" rowKey="directory" dataSource={analysis.results} scroll={{x:'max-content'}}
      rowClassName={row=>row.directory===(selected||best?.directory)?'eos-active-row':''}
      pagination={{defaultPageSize:12,showSizeChanger:true,pageSizeOptions:[12,25,50]}}
      columns={[
        {title:'算例',dataIndex:'directory',render:(value:string)=><Button type="link" size="small" onClick={()=>setSelected(value)}>{value}</Button>},
        {title:'状态',dataIndex:'status',render:(value:string,row:Case)=><Tag color={value==='CONVERGED'?'green':'default'} title={row.reason}>{states[value]||value}</Tag>},
        {title:'E₀（eV）',dataIndex:'energy',sorter:(a,b)=>(a.energy??Infinity)-(b.energy??Infinity),render:value=>format(value,8)},
        numberCol('V（Å³）','volume'),...['a','b','c'].map(axis=>numberCol(axis+'（Å）',axis)),
      ]}/>
  </article>;
}

export function EOSPending({loading,error}:{loading:boolean;error:string}) {
  return <div className="bulk-eos-result">{loading?<Space><Spin size="small"/> 正在读取扫描分析结果…</Space>
    :<Alert type="warning" showIcon message={error||'暂无扫描分析结果'}/>}</div>;
}
