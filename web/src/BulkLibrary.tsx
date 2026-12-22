import {useEffect,useState} from 'react';
import {Alert,Button,Empty,Progress,Select,Space,Spin,Table,Tag,Typography} from 'antd';
import {FolderOpenOutlined,ReloadOutlined} from '@ant-design/icons';
import {api} from './api';
import './bulk-library.css';

export type LibraryLocation='project'|'inputs'|'archive'|'home';
type Lattice=Partial<Record<'a'|'b'|'c'|'alpha'|'beta'|'gamma'|'volume',number>>;
type StructureInfo={reduced_formula?:string;formula?:string;space_group_symbol?:string;space_group_number?:number;
  lattice_a?:number;lattice_b?:number;lattice_c?:number;angle_alpha?:number;angle_beta?:number;angle_gamma?:number;volume?:number};
type ExportRow={source_scan_root:string;status:string;method?:string;destination_dir?:string;poscar?:string;
  structure_info?:StructureInfo;boundary_risk?:boolean;copied_files?:Record<string,string>;
  library_archive?:{status:string;archive_dir?:string;material_dir?:string;error?:string;
    encut?:{value_eV:number};missing_plots?:string[]}};
type Scan={root:string;case_count:number;converged_count?:number;analysis_missing:boolean;analysis_error?:string;
  status_counts?:Record<string,number>;best_calculated?:{directory?:string;energy?:number;metrics?:Lattice};
  eos?:{success?:boolean;v0?:number;e0?:number};
  lattice_response_fit?:{applicable?:boolean;reliable?:boolean;optimum_lattice?:Lattice;rmse_meV_per_atom?:number}};
type ExportReport={outputs:ExportRow[];exported:number;skipped:number};
type ScanReport={roots:Scan[];scan_root:string;report?:string;message?:string};
type Task<T>={id:string;status:string;error?:string;result?:T};
type Entry={scope:'inputs'|'archive';directory:string;poscar:string;material:string;material_dir?:string;formula:string;
  space_group_symbol?:string;space_group_number?:number;cell_type?:string;encut?:number;method?:string;source_scan_root?:string};
type Inventory={input_root:string;archive_root:string;records:Entry[]};

const methods:Record<string,string>={best_calculated:'最低能量已计算点',eos_fitted:'EOS 拟合晶格',response_surface_fitted:'响应面拟合晶格'};
const exportStates:Record<string,string>={exported:'已导出',updated:'已更新',skipped_existing:'保留已有导出',
  skipped_no_converged_best:'跳过 · 无收敛算例',skipped_boundary_risk:'跳过 · 最低点在扫描边界',
  skipped_missing_best_poscar:'跳过 · 缺少最低能量点的 POSCAR'};
const caseStates:Record<string,string>={CONVERGED:'已收敛',NOT_CONVERGED:'未收敛',MISSING_OUTCAR:'缺少 OUTCAR',
  MISSING_ENERGY:'缺少能量',UNREADABLE:'读取失败'};
const number=(value?:number,digits=6)=>typeof value==='number'&&Number.isFinite(value)?value.toLocaleString('zh-CN',
  {maximumFractionDigits:digits,useGrouping:false}):'—';
const basename=(path:string)=>path.split(/[\\/]/).filter(Boolean).at(-1)||path;
const within=(path:string,root?:string)=>!!root&&(path===root||path.startsWith(root.replace(/\/$/,'')+'/'));
const exportLattice=(info:StructureInfo):Lattice=>({a:info.lattice_a,b:info.lattice_b,c:info.lattice_c,
  alpha:info.angle_alpha,beta:info.angle_beta,gamma:info.angle_gamma,volume:info.volume});
const axes=[['a','a','Å'],['b','b','Å'],['c','c','Å'],['alpha','α','°'],['beta','β','°'],['gamma','γ','°'],['volume','体积','Å³']] as const;

function LatticeTable({rows}:{rows:{label:string;lattice:Lattice}[]}) {
  return <Table size="small" className="bulk-library-lattice" pagination={false} rowKey="label" dataSource={rows}
    scroll={{x:525}} columns={[{title:'晶胞',dataIndex:'label'},...axes.map(([axis,label,unit])=>({
      title:`${label}（${unit}）`,key:axis,align:'right' as const,
      render:(_:unknown,row:typeof rows[number])=>number(row.lattice[axis],axis==='volume'?5:6),
    }))]}/>;
}

function scanLattices(scan:Scan) {
  const best=scan.best_calculated?.metrics;
  const rows=best?[{label:'最低能量已计算点',lattice:best}]:[];
  if(scan.lattice_response_fit?.reliable&&scan.lattice_response_fit.optimum_lattice){
    rows.push({label:'响应面拟合晶格',lattice:scan.lattice_response_fit.optimum_lattice});
  }else if(!scan.lattice_response_fit?.applicable&&scan.eos?.success&&scan.eos.v0&&best?.volume){
    const scale=Math.cbrt(scan.eos.v0/best.volume);
    rows.push({label:'EOS 拟合晶格',lattice:{...best,a:best.a!=null?best.a*scale:undefined,
      b:best.b!=null?best.b*scale:undefined,c:best.c!=null?best.c*scale:undefined,volume:scan.eos.v0}});
  }
  return rows;
}

function TaskState({task}:{task?:Task<unknown>}) {
  if(task?.status==='queued'||task?.status==='running')return <Space><Spin size="small"/>正在处理…</Space>;
  if(task&&task.status!=='succeeded')return <Alert type="error" showIcon message={task.error||'任务未完成'} />;
  return null;
}

function PathLine({label,path,action}:{label:string;path:string;action?:React.ReactNode}) {
  return <div className="bulk-library-path"><div><small>{label}</small>
    <Typography.Paragraph copyable className="workspace-path">{path}</Typography.Paragraph></div>{action}</div>;
}

export default function BulkLibrary({projectId,projectRoot,scanRoot,exportTask,summaryTask,onBrowse,onPreview,onUse,onSummary,onReport,onSelectScan}: {
  projectId:string;projectRoot:string;scanRoot:string;exportTask?:Task<ExportReport>;summaryTask?:Task<ScanReport>;
  onBrowse:(path:string,source:LibraryLocation)=>void;onPreview:(path:string,source:LibraryLocation)=>void;
  onUse:(path:string,source:LibraryLocation)=>void;onSummary:()=>void;onReport:(path:string)=>void;onSelectScan:(path:string)=>void;
}) {
  const [inventory,setInventory]=useState<Inventory>(),[loading,setLoading]=useState(false),[libraryError,setLibraryError]=useState('');
  const [refresh,setRefresh]=useState(0),[scope,setScope]=useState('all'),[chosen,setChosen]=useState('');
  const [measured,setMeasured]=useState<{key:string;lattice?:Lattice;error?:string}>();
  const [scanPick,setScanPick]=useState('');
  const exportResult=exportTask?.status==='succeeded'?exportTask.result:undefined;
  const scanResult=summaryTask?.status==='succeeded'?summaryTask.result:undefined;
  useEffect(()=>{
    let current=true;
    setLoading(true);setLibraryError('');
    api(`/projects/${projectId}/bulk-library`).then(value=>{if(current)setInventory(value);})
      .catch((error:Error)=>{if(current)setLibraryError(error.message);}).finally(()=>{if(current)setLoading(false);});
    return ()=>{current=false;};
  },[projectId,exportResult?exportTask?.id:undefined,refresh]);
  const records=inventory?.records||[];
  const keyOf=(row:Entry)=>row.scope+'|'+row.poscar;
  const filtered=scope==='all'?records:records.filter(row=>row.scope===scope);
  const selected=filtered.find(row=>keyOf(row)===chosen)||filtered[0];
  const selectedKey=selected?keyOf(selected):'';
  useEffect(()=>{
    if(!selected)return;
    let current=true;
    setMeasured(undefined);
    const query=new URLSearchParams({path:selected.poscar,source:selected.scope});
    api(`/projects/${projectId}/bulk-library/lattice?`+query).then(lattice=>{
      if(current)setMeasured({key:selectedKey,lattice});
    }).catch((error:Error)=>{if(current)setMeasured({key:selectedKey,error:error.message});});
    return ()=>{current=false;};
  },[projectId,selectedKey,exportResult?exportTask?.id:undefined,refresh]);

  const home=inventory?.archive_root.replace(/\/surfacekit_data\/opt_bulk\/?$/,'');
  const locationFor=(path:string):LibraryLocation|undefined=>within(path,projectRoot)?'project':
    within(path,inventory?.archive_root)?'archive':within(path,inventory?.input_root)?'inputs':within(path,home)?'home':undefined;
  const browse=(path:string,scope?:LibraryLocation)=>{
    const source=scope||locationFor(path);
    return source?<Button icon={<FolderOpenOutlined/>} size="small" onClick={()=>onBrowse(path,source)}>浏览目录</Button>:null;
  };
  const activeScan=scanResult?.roots.find(scan=>scan.root===scanPick)||scanResult?.roots[0];
  const caseTotal=(scanResult?.roots||[]).reduce((total,scan)=>total+scan.case_count,0);
  const converged=(scanResult?.roots||[]).reduce((total,scan)=>total+(scan.converged_count||0),0);

  return <article className="bulk-library">
    <header><h2>优化体相与参考库</h2><p>核对导出结果、浏览已保存的体相结构并汇总扫描计算。</p></header>
    <section>
      <h3>导出结果</h3>
      <TaskState task={exportTask}/>
      {!exportTask&&<p>在左侧选择扫描目录和导出设置，再点击「导出优化体相」。</p>}
      {exportResult&&<>
        <Space wrap><Tag color="green">导出或更新 {exportResult.exported}</Tag><Tag>跳过 {exportResult.skipped}</Tag></Space>
        {!exportResult.outputs.length&&<Empty image={Empty.PRESENTED_IMAGE_SIMPLE} description="本次没有可导出的体相扫描"/>}
        {exportResult.outputs.map(row=>{
          const info=row.structure_info;
          const archive=row.library_archive;
          return <div className="bulk-library-record" key={row.source_scan_root}>
            <Space wrap><strong>{info?.reduced_formula||info?.formula||basename(row.source_scan_root)}</strong>
              <Tag color={row.status.startsWith('skipped')?'gold':'green'}>{exportStates[row.status]||row.status}</Tag>
              {row.method&&<Tag>{methods[row.method]||row.method}</Tag>}
              {row.boundary_risk&&<Tag color="gold">最低点在扫描边界</Tag>}</Space>
            {row.destination_dir&&<PathLine label="项目导出目录" path={row.destination_dir} action={<Space wrap>
              {browse(row.destination_dir,'inputs')}
              {row.poscar&&<Button size="small" onClick={()=>onPreview(row.poscar!,'inputs')}>查看 POSCAR</Button>}
            </Space>}/>}
            {info&&<LatticeTable rows={[{label:'导出 POSCAR',lattice:exportLattice(info)}]}/>}
            {!!Object.keys(row.copied_files||{}).length&&<small>复制的计算文件 · {Object.keys(row.copied_files!).join('、')}</small>}
            <PathLine label="来源扫描目录" path={row.source_scan_root} action={browse(row.source_scan_root)}/>
            {archive?.archive_dir&&<PathLine label={`收敛计算归档 · ENCUT ${number(archive.encut?.value_eV)} eV`}
              path={archive.archive_dir} action={<Space wrap>{browse(archive.archive_dir)}
                {archive.material_dir&&locationFor(archive.material_dir)&&<Button size="small" onClick={()=>onBrowse(archive.material_dir!,locationFor(archive.material_dir!)!)}>查看材料目录与图表</Button>}
              </Space>}/>}
            {archive?.status==='failed'&&<Alert type="warning" showIcon message="项目导出完成，参考库归档失败" description={archive.error}/>}
            {!!archive?.missing_plots?.length&&<small>归档时缺少图表 · {archive.missing_plots.join('、')}</small>}
          </div>;
        })}
      </>}
    </section>
    <section>
      <div className="bulk-library-heading"><h3>已导出体相</h3><Button icon={<ReloadOutlined/>} loading={loading}
        onClick={()=>setRefresh(old=>old+1)}>刷新列表</Button></div>
      {libraryError&&<Alert type="error" showIcon message="读取体相库失败" description={libraryError}/>}
      <div className="bulk-library-selects">
        <Select aria-label="体相库范围" value={scope} onChange={setScope} options={[
          {value:'all',label:`全部来源（${records.length}）`},
          {value:'inputs',label:`当前项目导出（${records.filter(row=>row.scope==='inputs').length}）`},
          {value:'archive',label:`用户体相参考库（${records.filter(row=>row.scope==='archive').length}）`},
        ]}/>
        <Select aria-label="选择已导出体相" showSearch optionFilterProp="label" value={selectedKey||undefined}
          placeholder="按材料、目录或 ENCUT 查找" onChange={setChosen} loading={loading}
          options={filtered.map(row=>({value:keyOf(row),label:[row.material,row.encut!=null?`ENCUT ${row.encut} eV`:null,
            row.scope==='inputs'?'项目导出':basename(row.directory)].filter(Boolean).join(' · ')}))}/>
      </div>
      {selected?<div className="bulk-library-record">
        <Space wrap><strong>{selected.formula}</strong>
          {selected.space_group_symbol&&<Tag>{selected.space_group_symbol} {selected.space_group_number}</Tag>}
          {selected.method&&<Tag>{methods[selected.method]||selected.method}</Tag>}
          {selected.encut!=null&&<Tag>ENCUT {number(selected.encut)} eV</Tag>}
          {selected.scope==='archive'&&<Tag color="blue">用户体相参考库</Tag>}
        </Space>
        <PathLine label="结构目录" path={selected.directory} action={<Space wrap>{browse(selected.directory,selected.scope)}
          {selected.material_dir&&selected.material_dir!==selected.directory&&<Button size="small"
            onClick={()=>onBrowse(selected.material_dir!,'archive')}>浏览材料与图表</Button>}
          <Button size="small" onClick={()=>onPreview(selected.poscar,selected.scope)}>查看 POSCAR</Button>
          <Button size="small" onClick={()=>onUse(selected.poscar,selected.scope)}>用作体相输入</Button>
        </Space>}/>
        {measured?.key===selectedKey&&measured.lattice?<LatticeTable rows={[{label:'POSCAR',lattice:measured.lattice}]}/>:
          measured?.key===selectedKey&&measured.error?<Alert type="warning" message="读取晶格失败" description={measured.error}/>:
          <Space><Spin size="small"/>正在读取 POSCAR 晶格…</Space>}
      </div>:!loading&&!libraryError&&<Empty image={Empty.PRESENTED_IMAGE_SIMPLE} description="此范围内暂无已导出的 POSCAR"/>}
    </section>
    <section>
      <div className="bulk-library-heading"><h3>体相扫描记录</h3><Button onClick={onSummary}
        loading={summaryTask?.status==='queued'||summaryTask?.status==='running'}>生成扫描汇总</Button></div>
      <PathLine label="待汇总范围" path={scanRoot||'项目默认体相扫描目录'}/>
      <TaskState task={summaryTask}/>
      {scanResult&&<>
        {scanResult.scan_root!==scanRoot&&<PathLine label="当前报告范围" path={scanResult.scan_root}/>}
        {scanResult.report&&<PathLine label="项目最新汇总文件" path={scanResult.report}
          action={locationFor(scanResult.report)==='project'?<Button size="small" onClick={()=>onReport(scanResult.report!)}>查看 JSON</Button>:null}/>}
        {!scanResult.roots.length?<Empty image={Empty.PRESENTED_IMAGE_SIMPLE} description="此目录暂无体相扫描记录"/>:<>
          <div className="bulk-library-totals"><span><b>{scanResult.roots.length}</b> 扫描组</span><span><b>{caseTotal}</b> 算例</span>
            <span><b>{converged}</b> 已记录收敛</span></div>
          <Table<Scan> size="small" scroll={{x:510}} rowKey="root" dataSource={scanResult.roots} pagination={scanResult.roots.length>8?{pageSize:8}:false}
            rowClassName={row=>row.root===activeScan?.root?'bulk-library-active':''} columns={[
              {title:'扫描目录',key:'root',render:(_,row)=><Button type="link" size="small" title={row.root}
                onClick={()=>setScanPick(row.root)}>{basename(row.root)}</Button>},
              {title:'已收敛 / 总数',key:'progress',width:150,render:(_,row)=>row.analysis_missing?<span>{row.case_count} 算例 · 待分析</span>:
                <Progress size="small" percent={row.case_count?Math.min(100,(row.converged_count||0)/row.case_count*100):0}
                  format={()=>`${row.converged_count||0} / ${row.case_count}`}/>},
              {title:'最低 E₀（eV）',key:'energy',width:145,render:(_,row)=>number(row.best_calculated?.energy,8)},
              {title:'晶格拟合',key:'fit',width:125,render:(_,row)=>row.lattice_response_fit?.applicable?
                row.lattice_response_fit.reliable?'响应面':'待核验':row.eos?.success?'EOS':'—'},
            ]}/>
          {activeScan&&<div className="bulk-library-record">
            <PathLine label="扫描目录" path={activeScan.root} action={<Space wrap>{browse(activeScan.root)}
              <Button size="small" onClick={()=>onSelectScan(activeScan.root)}>选作导出目录</Button></Space>}/>
            {activeScan.analysis_missing&&<Alert type="info" message="尚无可读取的扫描分析，先运行 EOS 拟合与扫描分析。"
              description={activeScan.analysis_error}/>}
            {!!Object.keys(activeScan.status_counts||{}).length&&<Space wrap>{Object.entries(activeScan.status_counts!).map(([status,count])=>
              <Tag key={status}>{caseStates[status]||status} {count}</Tag>)}</Space>}
            {!!scanLattices(activeScan).length&&<LatticeTable rows={scanLattices(activeScan)}/>}
          </div>}
        </>}
      </>}
    </section>
  </article>;
}
