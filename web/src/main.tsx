import React,{useEffect,useMemo,useState} from 'react';
import {createRoot} from 'react-dom/client';
import {Alert,App as AntApp,Button,Card,Checkbox,Collapse,ConfigProvider,Drawer,Empty,Form,Input,InputNumber,Modal,Select,Space,Spin,Switch,Tabs,Tag,Tooltip,Upload} from 'antd';
import {ApartmentOutlined,ArrowRightOutlined,CheckCircleOutlined,CloudServerOutlined,CodeOutlined,DatabaseOutlined,ExperimentOutlined,FileOutlined,FolderOpenOutlined,FolderOutlined,LayoutOutlined,LoadingOutlined,PlusOutlined,ReloadOutlined,SendOutlined,SettingOutlined,UploadOutlined} from '@ant-design/icons';
import zhCN from 'antd/locale/zh_CN';
import {api,defaults,formatBytes} from './api';
import StructureEditor from './StructureEditor';
import ServerSettings from './ServerSettings';
import DeepSeekSettings from './DeepSeekSettings';
import {MPKeyEditor, MPParameters, mpQueryDefaults} from './MPParameters';
import MPDownloadPanel from './MPDownloadPanel';
import {bulkPathKey,bulkSourceKey,bulkStructureOperations,isBulkStructure,isSurfaceStructure} from './BulkSources';
import type {BulkSourceKind} from './BulkSources';
import BulkParameters from './BulkParameters';
import SurfaceParameters from './SurfaceParameters';
import {SurfaceAnalysisResult,SurfaceGenerationResult} from './SurfaceResults';
import SurfaceConvergenceResult,{SurfaceConvergenceParameters} from './SurfaceConvergence';
import SymmetryParameters,{hasSymmetrySource,symmetryOperations} from './SymmetryParameters';
import SymmetryResults from './SymmetryResults';
import {AdsorptionModelsResult,AdsorptionParameters} from './AdsorptionModels';
import type {RecentSurfaceSlab} from './SurfaceSlabSources';
import LSFResourceFields,{useResourceConfig} from './LSFResourceFields';
import type {BulkDirectoryMode} from './BulkParameters';
import BulkAnalysisResult from './BulkAnalysisResult';
import BulkEOSResult,{EOSPending,RecentBulkScans,type EOSResult} from './BulkEOSResult';
import BulkLibrary,{type LibraryLocation} from './BulkLibrary';
import MaterialWorkspace,{type MaterialSource,type MPSource} from './MaterialWorkspace';
import {cachedDirectory,cachedProjectRoot,readDirectory,rememberProjectRoot} from './directoryCache';
import ProjectConfiguration from './ProjectConfiguration';
import RemoteJobs from './RemoteJobs';
import RemoteDirectoryPicker from './RemoteDirectoryPicker';
import RuntimeDetails from './RuntimeDetails';
import JobResult from './JobResult';
import ResearchAssistant from './ResearchAssistant';
import ConversationHistory from './ConversationHistory';
import useAssistantHistory,{assistantView,saveAssistantView,rememberConversation} from './useAssistantHistory';
import './style.css';

type Obj=Record<string,any>;
const groupIcons=[SettingOutlined,DatabaseOutlined,ApartmentOutlined,ExperimentOutlined,ExperimentOutlined,ApartmentOutlined,LayoutOutlined,CloudServerOutlined,CodeOutlined];
const statusLabel:Obj={succeeded:'已完成',failed:'失败',running:'运行中',queued:'准备中',cancelled:'已取消',interrupted:'已中断'};
const configEditorOperations=new Set(['config_read','config_update','profiles']);
const resultTabs:Record<string,string>={bulk_analyze:'bulk-analysis',bulk_eos:'bulk-eos',bulk_export:'bulk-library',
  bulk_summary:'bulk-library',surface_analyze:'surface-analysis',surface_generate:'surface-generation',surface_convergence:'surface-convergence',ads_models:'adsorption-models',
  ...Object.fromEntries(Object.keys(symmetryOperations).map(op=>[op,'symmetry-results']))};
type FileSource = 'project'|'mp';
type FileLocation = LibraryLocation|'surfacekit'|'slabs';
const fileLocations = [
 {value:'project',label:'当前项目'},
 {value:'inputs',label:'项目体相输入库'},
 {value:'archive',label:'用户优化体相库'},
 {value:'surfacekit',label:'SurfaceKit 数据目录'},
 {value:'home',label:'服务器用户目录'},
];
const surfaceCalculationLocation={value:'slabs',label:'项目表面计算（POSCAR / CONTCAR）'};
const includesSurfaceCalculations=(section:string)=>section==='05'||section==='06';
type BulkSelection = {sourceKind:BulkSourceKind;file:string;directory:string;directoryMode:BulkDirectoryMode;scan:string|null};
const defaultBulkSelection:BulkSelection={sourceKind:'file',file:'',directory:'',directoryMode:'auto',scan:null};
type SurfaceSelection=Pick<BulkSelection,'sourceKind'|'file'|'directory'|'directoryMode'>;
const defaultSurfaceSelection:SurfaceSelection={sourceKind:'file',file:'',directory:'',directoryMode:'auto'};
function storedFileSource(project: string): FileSource|undefined {
 try{
   const value=sessionStorage.getItem('surfacekit.file-source.'+project);
   if(value==='project'||value==='mp')return value;
 }catch{}
}
const human:Obj={source:'来源结构／目录',poscar:'POSCAR路径',center_atom:'中心原子编号',edge_atom_count:'内三角形每边原子数',orientation:'朝向',compression_fractions:'收缩比例列表',outer_edge_atom_count:'外三角形尺寸',channel_width_ratio_bounds:'空带宽度范围 / g₀',construction_mode:'几何构造模式',prepare_potcar:'组装POTCAR',preview_only:'仅搜索预览',submit:'同时提交计算',root:'计算目录',workdir:'VASP计算目录',output_root:'输出目录',element:'元素',adsorbate_element:'吸附元素',site_types:'吸附位类型',layers:'层数',surfaces:'晶面',mode:'运行模式',symprec:'对称容差',fixed_bottom_layers:'重新固定底部层数',dry_run:'仅演练',job_ids:'作业ID列表'};

function Field({name,schema,root,label}:any){
 let s=schema;
 if(s.$ref)s=root.$defs?.[s.$ref.split('/').pop()]||s;
 if(s.anyOf)s=s.anyOf.find((x:any)=>x.type!=='null')||s.anyOf[0];
 const type=s.type;let input;
 if(s.enum)input=<Select options={s.enum.map((v:any)=>({value:v,label:String(v)}))}/>;
 else if(type==='boolean')input=<Switch/>;
 else if(type==='integer'||type==='number')input=<InputNumber style={{width:'100%'}} step={type==='integer'?1:.01}/>;
 else if(type==='string')input=<Input placeholder={name==='orientation'?'up / down':undefined}/>;
 else input=<Input.TextArea rows={2} placeholder="JSON，例如 [0.02,0.04] 或 {…}"/>;
 return <Form.Item label={label||<span>{human[name]||name}<small className="field-name">{human[name]?name:''}</small></span>} name={name} valuePropName={type==='boolean'?'checked':'value'}
  getValueProps={type==='array'||type==='object'||!type?(v:any)=>({value:v===undefined?'':JSON.stringify(v)}):undefined}
  normalize={type==='array'||type==='object'||!type?(v:any)=>{try{return JSON.parse(v);}catch{return v;}}:undefined}
  rules={[{required:root.required?.includes(name),message:'请填写此参数'}]}>{input}</Form.Item>;
}

function Workbench(){
 const {message,modal}=AntApp.useApp();
 const [ready,setReady]=useState(false),[access,setAccess]=useState(''),[catalog,setCatalog]=useState<Obj>({groups:{},operations:[]});
 const [version,setVersion]=useState('');
 const [nativeKeyPicker,setNativeKeyPicker]=useState(false),[runtime,setRuntime]=useState<Obj|null>(null);
 const [projects,setProjects]=useState<Obj[]>([]),[project,setProject]=useState<Obj|null>(null),[servers,setServers]=useState<Obj[]>([]);
 const [group,setGroup]=useState('04'),[operation,setOperation]=useState('surface_analyze'),[tab,setTab]=useState('structure-editor');
 const [files,setFiles]=useState<Obj>({entries:[],relative:'.',total:0}),[path,setPath]=useState('.'),[selectedFile,setSelectedFile]=useState('');
 const [fileLocation,setFileLocation]=useState<FileLocation>('project');
 const [readLocation,setReadLocation]=useState<FileLocation>('project');
 const [fileLoading,setFileLoading]=useState(false);
 const [fileError,setFileError]=useState('');
 const fileRequest=React.useRef(0), fileOpenRequest=React.useRef(0);
 const [fileData,setFileData]=useState<Obj|null>(null),[editor,setEditor]=useState('');
 const [structurePath,setStructurePath]=useState('');
 const [structureLocation,setStructureLocation]=useState('project');
 const [tasks,setTasks]=useState<Obj[]>([]),[task,setTask]=useState<Obj|null>(null),[busy,setBusy]=useState(false);
 const [projectModal,setProjectModal]=useState(false),[serverModal,setServerModal]=useState(false),[settingsModal,setSettingsModal]=useState(false);
 const [settings,setSettings]=useState<Obj>({model:'deepseek-flash',base_url:'https://api.deepseek.com'}),[hostKey,setHostKey]=useState<Obj|null>(null);
 const [question,setQuestion]=useState(''),[historyOpen,setHistoryOpen]=useState(false);
 const [mpKeyOpen,setMPKeyOpen]=useState(false);
 const [fileSourceOverrides,setFileSourceOverrides]=useState<Record<string,FileSource>>({});
 const [mpStructure,setMPStructure]=useState<MPSource|null>(null);
 const [materialSource,setMaterialSource]=useState<MaterialSource|null>(null);
 const [mpHistory,setMPHistory]=useState<{id:string;records:Obj[];partial:boolean}>();
 const [fileSearch,setFileSearch]=useState(''),[onlyStructures,setOnlyStructures]=useState(false);
 const [newFolder,setNewFolder]=useState<string|null>(null),[creatingFolder,setCreatingFolder]=useState(false);
 const [savedEOS,setSavedEOS]=useState<{root:string;result?:EOSResult;error?:string;preparationId?:string}|null>(null);
 const [showBulkNodes,setShowBulkNodes]=useState(false);
 const eosRequest=React.useRef(0);
 const [bulkSelection,setBulkSelection]=useState<({projectId:string}&BulkSelection)>();
 const [surfaceSelection,setSurfaceSelection]=useState<({projectId:string}&SurfaceSelection)>();
 const [adsorptionSelection,setAdsorptionSelection]=useState<{projectId:string;path:string}>();
 const [symmetrySelection,setSymmetrySelection]=useState<{projectId:string;path:string}>();
 const [symmetryPreset,setSymmetryPreset]=useState<{projectId:string;operation:string;values:Obj}>();
 const projectIdRef=React.useRef(project?.id);projectIdRef.current=project?.id;
 const [tasksProject,setTasksProject]=useState('');
 const selectProject=(next:Obj|null)=>{
   if(next?.id!==project?.id){
     ++fileOpenRequest.current;
     ++eosRequest.current;
     setMPStructure(null);setMaterialSource(null);setSelectedFile('');setStructurePath('');setFileData(null);setTask(null);setSavedEOS(null);
     setFileSearch('');setOnlyStructures(false);setNewFolder(null);setShowBulkNodes(false);
     setTasks([]);setTasksProject('');
     if(Object.values(resultTabs).includes(tab))setTab('structure-editor');
   }
   setProject(next);
 };
 const projectBatches=tasksProject===project?.id?tasks.filter(t=>t.operation==='mp_download'&&t.status==='succeeded'&&t.result?.output_dir):[];
 const recentMP=mpHistory?.id===project?.id?mpHistory:undefined;
 const batches=[...projectBatches,...(recentMP?.records||[]).filter(row=>!projectBatches.some(own=>row.project_id===project?.id&&row.id===own.id))]
   .sort((a,b)=>(b.finished||b.created)-(a.finished||a.created));
 const mpRevision=projectBatches.map(t=>t.id).join(',');
 useEffect(()=>{
   if(!project||group!=='02')return;
   let active=true;
   api(`/projects/${project.id}/mp-recent`).then(value=>{if(active)setMPHistory({id:project.id,...value});})
     .catch(()=>{if(active)setMPHistory({id:project.id,records:[],partial:true});});
   return ()=>{active=false;};
 },[project?.id,group,mpRevision]);
 const bulkInput=(bulkSelection?.projectId===project?.id&&bulkSelection)||
   (project?.material_parent_id?{...defaultBulkSelection,file:project.poscar}:defaultBulkSelection);
 const bulkSourceKind=bulkInput.sourceKind;
 const bulkSource=bulkInput[bulkSourceKind];
 const linkedScan=bulkSource&&tasksProject===project?.id?tasks.find(t=>
   t.operation==='bulk_scan'&&t.status==='succeeded'&&t.result?.roots?.length===1&&
   (bulkSourceKind==='file'||(t.parameters?.mode||'auto')===bulkInput.directoryMode)&&
   bulkSourceKey(t.parameters?.source||'',project!.root)===bulkSourceKey(bulkSource,project!.root)):undefined;
 const bulkScan=bulkInput.scan??linkedScan?.result.roots[0]??'';
 const fileSource=project&&(fileSourceOverrides[project.id]||storedFileSource(project.id));
 const showMP=group==='02'&&(fileSource==='mp'||(!fileSource&&!!batches.length));
 const chooseFileSource=(value:FileSource)=>{
   if(!project)return;
   const id=project.id;
   setFileSourceOverrides(old=>({...old,[id]:value}));
   try{sessionStorage.setItem('surfacekit.file-source.'+id,value);}catch{}
   if(value==='project')setMPStructure(null);
 };
 const fileSourceControls=<Space size={4} aria-label="结构输入文件来源">
   <Button size="small" type={showMP?'link':'default'} aria-pressed={!showMP} onClick={()=>chooseFileSource('project')}>项目文件</Button>
   <Button size="small" type={showMP?'default':'link'} aria-pressed={showMP} onClick={()=>chooseFileSource('mp')}>MP 下载文件</Button>
 </Space>;
 const editorPath=showMP?(mpStructure?.name||''):structurePath;
 const workspacePOSCAR=structurePath&&/^(POSCAR|CONTCAR)|\.vasp$/i.test(structurePath.split(/[\\/]/).at(-1)||'');
 const previewMP=React.useCallback((data:MPSource|null)=>{setMPStructure(data);if(data)setTab('structure-editor');},[]);
 const assistant=useAssistantHistory(project?.id,group);
 const [form]=Form.useForm(),[projectForm]=Form.useForm(),[serverForm]=Form.useForm(),[settingsForm]=Form.useForm();
 const projectServerId=Form.useWatch('server_id',projectForm);
 const current=catalog.operations.find((o:Obj)=>o.id===operation);
 const unavailable=current?.unavailable_reason;
 const sharedJobResources=group==='08'&&!!current?.schema.properties?.cores;
 const jobResourceConfig=useResourceConfig(sharedJobResources?project?.id:undefined);
 const bulkSourceOperation=bulkStructureOperations.has(operation);
 const bulkRootOperation=group==='03'&&!bulkSourceOperation&&!!current?.path_fields.includes('root');
 const surfaceSourceOperation=group==='04'&&['surface_analyze','surface_generate'].includes(operation);
 const surfaceInput=(surfaceSelection?.projectId===project?.id&&surfaceSelection)||defaultSurfaceSelection;
 const surfaceKind=operation==='surface_generate'?'file':surfaceInput.sourceKind;
 const surfaceSource=surfaceInput[surfaceKind];
 const adsorptionModel=operation==='ads_models';
 const adsorptionSelectedModel=Form.useWatch('model',form);
 const adsorptionPaused=adsorptionModel&&adsorptionSelectedModel==='dimer';
 const adsorptionSource=adsorptionSelection?.projectId===project?.id?adsorptionSelection?.path||'':'';
 const symmetrySource=symmetrySelection?.projectId===project?.id?symmetrySelection?.path||'':'';
 const isSymmetry=group==='06';
 const symmetryOptions=symmetryPreset?.projectId===project?.id&&symmetryPreset?.operation===operation?symmetryPreset?.values:undefined;
 const hasSlabSource=adsorptionModel||isSymmetry&&hasSymmetrySource(operation);
 const [discoveredSlabs,setDiscoveredSlabs]=useState<{project:string;options:RecentSurfaceSlab[]}>(),
   [recentSlabsLoading,setRecentSlabsLoading]=useState(false);
 useEffect(()=>{
   if(!project||!hasSlabSource)return;
   let active=true;
   setRecentSlabsLoading(true);
   api(`/projects/${project.id}/adsorption-recent-slabs`).then(rows=>{
     if(active)setDiscoveredSlabs({project:project.id,options:rows.map((row:Obj)=>({
       value:row.path.replaceAll('\\','/'),
       label:[row.formula,row.hkl,row.layers?`${row.layers} 层`:'',row.supercell].filter(Boolean).join(' · ')||row.path,
     }))});
   }).catch(()=>{}).finally(()=>{if(active)setRecentSlabsLoading(false);});
   return()=>{active=false;};
 },[project?.id,hasSlabSource]);
 const recentSurfaceSlabs=useMemo(()=>{
   if(!hasSlabSource)return [];
   const options=new Map<string,string>((discoveredSlabs?.project===project?.id?discoveredSlabs?.options:[])?.map(item=>[item.value,item.label]));
   const scanned=new Set<string>();
   for(const task of tasksProject===project?.id?tasks:[]){
     if(task.operation!=='surface_convergence'||task.status!=='succeeded')continue;
     for(const row of task.result?.rows||[]){
       if(typeof row.workdir!=='string'||!row.workdir)continue;
       const value=row.workdir.replaceAll('\\','/').replace(/\/+$/,'')+'/CONTCAR';
       if(scanned.has(value))continue;
       scanned.add(value);
       if(row.status!=='CONVERGED'||row.has_contcar===false||options.has(value))continue;
       options.set(value,[row.formula,row.surface_hkl,row.requested_layers?`${row.requested_layers} 层`:'',row.supercell_label].filter(Boolean).join(' · ')||value);
     }
   }
   return Array.from(options,([value,label])=>({value,label})).slice(0,12);
 },[hasSlabSource,project?.id,tasksProject,tasks,discoveredSlabs]);
 const scaleDefaults=useMemo(()=>{
   const scales=current?.schema.properties?.scales?.default;
   return Array.isArray(scales)?scales:typeof scales==='string'?scales.trim().split(/\s+/).map(Number):[];
 },[current]);
 const priority=['poscar','source','workdir','center_atom','edge_atom_count','orientation','compression_fractions','construction_mode','adsorbate_element','surfaces','layers','queue','nodes'];
 const fields=Object.entries(current?.schema.properties||{}).filter(([key])=>
   (!sharedJobResources||!['queue','nodes','cores'].includes(key))&&
   (!['job_submit','jobs_submit'].includes(operation)||!['dry_run','surface_inputs'].includes(key))).sort(([a],[b])=>{
   const score=(k:string)=>current?.schema.required?.includes(k)?-100+(priority.indexOf(k)<0?50:priority.indexOf(k)):priority.includes(k)?priority.indexOf(k):100;
   return score(a)-score(b);
 });
 const ops=catalog.operations.filter((o:Obj)=>o.group===group&&o.show_in_menu!==false&&
   !['config_update','bulk_optimize','bulk_refine','bulk_followup','bulk_summary'].includes(o.id));
 const visibleOperation=operation==='config_update'?'config_read':operation;
 const editingConfiguration=group==='01'&&configEditorOperations.has(operation);
 const active=tasks.filter(t=>['queued','running'].includes(t.status));
 const report=(e:any)=>message.error(e.message||String(e));
 const refresh=async()=>{
   const [c,p,s,a,h]=await Promise.all([api('/catalog'),api('/projects'),api('/servers'),api('/agent/settings'),api('/health')]);
   const remoteProjects=p.filter((value:Obj)=>value.server_id&&s.some((server:Obj)=>server.id===value.server_id));
   const saved=assistantView();
   const requested=new URLSearchParams(location.search).get('classic');
   const space=new URLSearchParams(location.search).get('space');
   if(space&&remoteProjects.some((p:Obj)=>p.id===space))saved.project_id=space;
   if(requested&&Object.hasOwn(c.groups,requested))saved.group=requested;
   setCatalog(c);setProjects(remoteProjects);setServers(s);setSettings(a);setVersion(h.version);setNativeKeyPicker(!!h.native_key_picker);
   setProject(old=>remoteProjects.find((value:Obj)=>value.id===(old?.id||saved.project_id))||remoteProjects[0]||null);
   if(!ready&&c.groups[saved.group]){
     setGroup(saved.group);
     setOperation(saved.group==='01'?'config_read':c.operations.find((o:Obj)=>o.group===saved.group)?.id||'');
     setTab(saved.group==='01'?'configuration':saved.group==='08'?'remotejobs':'structure-editor');
   }
   setReady(true);
 };
 useEffect(()=>{const token=new URLSearchParams(location.hash.slice(1)).get('token');if(token){history.replaceState(null,'',location.pathname+location.search);api('/session',{token}).then(refresh).catch(report);}else refresh().catch(()=>setReady(false));},[]);
 useEffect(()=>{if(ready&&project)saveAssistantView({project_id:project.id,group});},[ready,project?.id,group]);
 const scopedProjectId=group==='02'||group==='03'||isSymmetry||surfaceSourceOperation||operation==='surface_convergence'||adsorptionModel||sharedJobResources?project?.id:undefined;
 useEffect(()=>{if(current&&!unavailable){const d=defaults(current.schema);if('prepare_potcar' in d)d.prepare_potcar=false;
   if(operation==='mp_plan'||operation==='mp_download')Object.assign(d,mpQueryDefaults);
   if(operation==='bulk_scan')Object.assign(d,{scales:scaleDefaults,bulk_kpoints_mode:'project'});
   if(operation==='surface_generate')d.surfaces='typical';
   if(operation==='ads_models')d.prepare_potcar=true;
   if(isSymmetry){
     if('analysis_basis' in d)d.analysis_basis='input_cell_metric';
     if(operation==='symmetry_seeds')d.site_pool='physical_sites';
     if(typeof d.adsorbate_elements==='string')d.adsorbate_elements=[d.adsorbate_elements];
     Object.entries(symmetryOptions||{}).forEach(([key,value])=>{
       if(key in current.schema.properties&&value!==undefined)d[key]=value;
     });
   }
   form.resetFields();form.setFieldsValue(d);}},[operation,catalog,scopedProjectId,scaleDefaults,unavailable,form,isSymmetry,symmetryOptions]);
 const updateBulkSelection=(changes:Partial<BulkSelection>)=>{
   if(!project)return;
   setBulkSelection(previous=>({
     ...(previous&&previous.projectId===project.id?previous:
       {...defaultBulkSelection,file:project.poscar||''}),...changes,projectId:project.id,
   }));
 };
 const previewStructure=(source:string,location:string)=>{
   ++fileOpenRequest.current;
   setFileData(null);setSelectedFile(source);setStructurePath(source);setStructureLocation(location);setTab('structure-editor');
 };
 const updateSurfaceSelection=(changes:Partial<SurfaceSelection>)=>{
   if(!project)return;
   setSurfaceSelection(previous=>({...((previous?.projectId===project.id&&previous)||defaultSurfaceSelection),
     ...changes,projectId:project.id}));
 };
 const chooseSurfaceSource=(source:string,kind:BulkSourceKind,location?:string)=>{
   if(source&&location==='project'&&project&&!/^(\/|[A-Za-z]:[\\/])/.test(source))source=project.root+'/'+source;
   updateSurfaceSelection({[kind]:source,...(operation==='surface_generate'?{}:{sourceKind:kind})});
   if(kind==='file'&&source&&location)previewStructure(source,location);
   if(kind==='file'&&!source&&structurePath===surfaceInput.file){setSelectedFile('');setStructurePath('');}
 };
 const chooseAdsorptionSource=(path:string,location:FileLocation)=>{
   if(!project)return;
   const absolute=location==='project'&&!/^(\/|[A-Za-z]:[\\/])/.test(path)?project.root+'/'+path:path;
   const local=bulkSourceKey(absolute,project.root).startsWith(bulkSourceKey(project.root,project.root)+'/');
   setAdsorptionSelection({projectId:project.id,path:absolute});
   previewStructure(absolute,local?'project':location);
 };
 const chooseSymmetrySource=(path:string,location='project',preview=true)=>{
   if(!project)return false;
   const absolute=path&&location==='project'&&!/^(\/|[A-Za-z]:[\\/])/.test(path)?project.root+'/'+path:path;
   const sourceKey=bulkSourceKey(absolute,project.root);
   const allowed=[project.root,...(project.reference_roots||[])].some(root=>sourceKey.startsWith(bulkSourceKey(root,project.root)+'/'));
   if(absolute&&!allowed){message.info('请选择当前项目或已登记参考目录中的 POSCAR / CONTCAR。');return false;}
   if(absolute!==symmetrySource)setSymmetryPreset(undefined);
   setSymmetrySelection({projectId:project.id,path:absolute});
   if(location==='slabs'&&operation==='symmetry_analyze')form.setFieldValue('source_mode','slab');
   if(absolute&&preview)previewStructure(absolute,location);
   if(!absolute&&structurePath===symmetrySource){++fileOpenRequest.current;setSelectedFile('');setStructurePath('');}
   return true;
 };
 const configureSymmetry=(op:keyof typeof symmetryOperations,source:string,values:Obj)=>{
   if(!project||!chooseSymmetrySource(source,'project',false))return;
   setGroup('06');setOperation(op);
   setSymmetryPreset({projectId:project.id,operation:op,values});
 };
 const selectSlabPath=async(path:string,onResolved:(path:string,location:FileLocation)=>void,converged=false)=>{
   if(!project)return;
   const request=++fileOpenRequest.current;
   const insideProject=bulkSourceKey(path,project.root).startsWith(bulkSourceKey(project.root,project.root)+'/');
   const location=(converged||fileLocation==='slabs')&&!insideProject?'slabs':'project';
   try{
     const found=await api(`/projects/${project.id}/surface-input-path?`+new URLSearchParams({path,source:location}));
     if(converged&&found.path.split(/[\\/]/).at(-1)!=='CONTCAR')throw new Error('请选择收敛算例的优化后 CONTCAR。');
     if(projectIdRef.current===project.id&&fileOpenRequest.current===request)onResolved(found.path,location);
   }catch(e){if(projectIdRef.current===project.id&&fileOpenRequest.current===request)report(e);}
 };
 const browseSurfaceCalculations=()=>void listFiles('.',false,'slabs');
 const chooseRecentSymmetrySlab=(path:string)=>void selectSlabPath(path,(resolved,location)=>{
   if(chooseSymmetrySource(resolved,location)&&operation==='symmetry_analyze')form.setFieldValue('source_mode','slab');
 },true);
 const useAnalyzedSupercell=(path:string)=>{
   if(chooseSymmetrySource(path,'project',false)&&operation==='symmetry_analyze'){
     form.setFieldsValue({source_mode:'slab',supercell_mode:'none'});
   }
 };
 const chooseBulkSource=(source:string,sourceKind:BulkSourceKind='file',location?:string)=>{
   updateBulkSelection({sourceKind,[sourceKind]:source,scan:null,
     ...(sourceKind==='directory'&&source!==bulkInput.directory?{directoryMode:'auto'}:{})});
   if(source&&sourceKind==='file'&&location)previewStructure(source,location);
   if(!source&&sourceKind==='file'){setSelectedFile('');setStructurePath('');}
 };
 const chooseBulkScan=(scan:string)=>updateBulkSelection({scan});
 const openSavedEOS=async(root:string)=>{
   if(!project)return;
   const id=++eosRequest.current;
   setSavedEOS({root});setTab('bulk-eos');
   try{
     const result=await api(`/projects/${project.id}/bulk-saved-analysis?`+new URLSearchParams({path:root}));
     if(id===eosRequest.current)setSavedEOS({root,result});
   }catch(e){if(id===eosRequest.current)setSavedEOS({root,error:e instanceof Error?e.message:String(e)});}
 };
 const listFiles=async(p='.',refresh=false,location=fileLocation)=>{
   if(!project?.server_id)return;
   const id=++fileRequest.current, url=`/projects/${project.id}/files?`+new URLSearchParams({path:p,source:location});
   const projectRoot=p==='.'&&location==='project';
   const preceding=cachedDirectory<Obj>(url)??(projectRoot?cachedProjectRoot<Obj>(project.id):undefined);
   const stillHere=()=>id===fileRequest.current&&projectIdRef.current===project.id;
   setFileLocation(location);setFileError('');
   if(!refresh)setFileSearch('');
   setPath(preceding?.relative??p);
   setFiles(preceding||{entries:[],relative:p,total:0});
   setFileLoading(true);
   try{
     const value=await readDirectory<Obj>(url,refresh);
     if(projectRoot)rememberProjectRoot(project.id,value);
     if(stillHere()){setFiles(value);setPath(value.relative);}
   }catch(e){if(stillHere()){setFiles({entries:[],relative:p,total:0});setFileError(e instanceof Error?e.message:String(e));}}
   finally{if(stillHere())setFileLoading(false);}
 };
 const loadMoreFiles=async()=>{
   if(!project||fileLoading)return;
   const id=++fileRequest.current;
   const stillHere=()=>id===fileRequest.current&&projectIdRef.current===project.id;
   setFileLoading(true);
   try{
     const params=new URLSearchParams({path:files.relative,offset:String(files.entries.length),source:fileLocation});
     const value=await readDirectory<Obj>(`/projects/${project.id}/files?`+params);
     if(stillHere())setFiles({...value,entries:[...files.entries,...value.entries]});
   }catch(e){if(stillHere())report(e);}
   finally{if(stillHere())setFileLoading(false);}
 };
 const loadTasks=async()=>{if(!project)return;try{const values=await api(`/projects/${project.id}/tasks`);if(projectIdRef.current!==project.id)return;setTasksProject(project.id);setTasks(values);setTask(old=>old?values.find((t:Obj)=>t.id===old.id)||old:null);}catch(e){report(e);}};
 useEffect(()=>{
   if(project){void listFiles('.',false,'project');void loadTasks();}
   else{setFiles({entries:[],relative:'.',total:0});setPath('.');setFileLoading(false);setFileError('');}
 },[project?.id]);
 useEffect(()=>{
   if(projectModal&&!projectForm.getFieldValue('server_id')&&servers.length)
     projectForm.setFieldValue('server_id',project?.server_id||servers[0].id);
 },[projectModal,project?.server_id,projectForm,servers]);
 useEffect(()=>{if(!project)return;const interval=setInterval(loadTasks,4000);return()=>clearInterval(interval);},[project?.id]);
 const chooseGroup=(g:string)=>{setGroup(g);setOperation(g==='01'?'config_read':catalog.operations.find((o:Obj)=>o.group===g&&o.show_in_menu!==false)?.id||'');setTab(g==='01'?'configuration':g==='08'?'remotejobs':'structure-editor');
   if(!includesSurfaceCalculations(g)&&fileLocation==='slabs')void listFiles('.',false,'project');};
 const chooseOperation=(id:string)=>{
   setOperation(id);
   if(group==='03'&&id==='bulk_export')setTab('bulk-library');
   else if(group==='01'&&configEditorOperations.has(id))setTab('configuration');
   else if(tab==='bulk-library')setTab('structure-editor');
   else if(tab==='configuration')setTab('tasks');
 };
 const openFile=async(entry:Obj,location:FileLocation=fileLocation)=>{
   if(!project)return;
   if(entry.directory)return listFiles(entry.path,false,location);
   const source=entry.absolute||entry.path;
   if(group==='03'&&bulkSourceKind==='file'&&isBulkStructure(entry.name)){chooseBulkSource(source,'file',location);return;}
   if(surfaceSourceOperation&&isSurfaceStructure(entry.name)){chooseSurfaceSource(source,'file',location);return;}
   if(isSymmetry&&isSurfaceStructure(entry.name)){chooseSymmetrySource(source,location);return;}
   if(adsorptionModel&&isSurfaceStructure(entry.name)){
     if(location==='project'||location==='slabs')chooseAdsorptionSource(source,location);
     else {previewStructure(source,location);message.info('请选择当前项目或项目表面计算目录中的衬底。');}
     return;
   }
   if(/POSCAR|CONTCAR|\.(cif|xyz|extxyz|vasp)$/i.test(entry.name)){previewStructure(source,location);return;}
   const id=++fileOpenRequest.current;
   const stillHere=()=>id===fileOpenRequest.current&&projectIdRef.current===project.id;
   setSelectedFile(source);setReadLocation(location);setFileData(null);setStructurePath('');setTab('file');
   try{
     const data=await api(`/projects/${project.id}/file?`+new URLSearchParams({path:source,source:location}));
     if(stillHere()){setFileData(data);setEditor(data.text);}
   }catch(e){if(stillHere())report(e);}
 };
 const fileEndpoint=(name:string,extra:Record<string,string>={})=>
   `/projects/${project?.id}/${name}?`+new URLSearchParams({path:selectedFile,source:readLocation,...extra});
 const editorSaved=async(result:Obj)=>{
   setTab('structure-editor');
   if(showMP)chooseFileSource('project');
   const center=form.getFieldValue('center_atom');
   const uid=result.selected_ids?.length===1?result.selected_ids[0]:center?'a'+String(center).padStart(7,'0'):null;
   if(uid)form.setFieldValue('center_atom',result.line_map.find((row:Obj)=>row.uid===uid)?.outputAtom);
   const directory=result.path.replace(/\\/g,'/').split('/').slice(0,-1).join('/')||'.';
   await listFiles(directory,true,'project');await openFile({path:result.path,name:result.path.split(/[\\/]/).pop()},'project');
   message.success('已另存并选中新文件，可点击“使用选中文件作为输入”');
 };
 const launch=async(parameters:Obj,op=operation,preview?:string,preparedTask?:string,surfaceTask?:string,adsorptionTask?:string,keepResult=false)=>{
   const reviewedTask=surfaceTask||adsorptionTask;
   const definition=catalog.operations.find((o:Obj)=>o.id===op);
   if(definition?.unavailable_reason){message.info(definition.unavailable_reason);return;}
   if(!project){setProjectModal(true);return;}
   const effect=definition?.effect;let approved=false;
   if(['submit','terminate'].includes(effect)||parameters.submit){
     const formal=!!(preparedTask||reviewedTask)&&parameters.dry_run===false;
     approved=await new Promise<boolean>(resolve=>modal.confirm({
       title:formal?'确认正式提交到 LSF':reviewedTask?'确认模拟提交':'确认计算操作范围',
       okText:formal?'确认正式提交':undefined,
       content:<><p>{formal?`将向 LSF 正式提交 ${parameters.workdirs.length} 个算例。提交方式仅对这批生效。`:
         reviewedTask?`将检查 ${parameters.workdirs.length} 个算例并生成模拟回执。`:`操作 ${op}`}</p>
         <pre>{JSON.stringify(parameters,null,2)}</pre><p>请核对作业、队列和计算目录。</p></>,
       onOk:()=>resolve(true),onCancel:()=>resolve(false),
     }));if(!approved)return;
   }
   if(op==='mp_download')chooseFileSource('mp');
   setBusy(true);try{const value=await api('/tasks',{project_id:project.id,operation:op,parameters,idempotency_key:crypto.randomUUID(),approved,preview_task:preview||null,parent_task:preparedTask||reviewedTask||task?.id||null,followup_preparation:preparedTask,surface_generation:surfaceTask,adsorption_generation:adsorptionTask});
     if(!keepResult&&op!=='bulk_followup'&&!preparedTask&&!reviewedTask){
       ++eosRequest.current;setSavedEOS(null);setTask(value);
       setTab(resultTabs[op]||'tasks');
     }
     loadTasks();message.success('任务已交给后台执行');return value;}catch(e){report(e);}finally{setBusy(false);}
 };
 const generateInlineAsu=(source:string,values:Obj)=>launch({
   ...values,source,output_root:`analysis/surface_symmetry/asu_${values.parent_group}_${crypto.randomUUID().slice(0,12)}`,
 },'symmetry_asu',undefined,undefined,undefined,undefined,true);
 const submit=async(preview=false)=>{
   try{
     if(bulkSourceOperation&&!bulkSource){
       message.info(bulkSourceKind==='file'?'请先选择一个体相 POSCAR。':'请先选择 POSCAR 批量目录。');return;
     }
     if(bulkRootOperation&&bulkSource&&!bulkScan){message.info('请选择当前结构的扫描目录，或先生成体相扫描。');return;}
     if(surfaceSourceOperation&&!surfaceSource){message.info(surfaceKind==='file'?'请先选择 POSCAR 或 CONTCAR。':'请先选择批量分析目录。');return;}
     if(adsorptionModel&&!adsorptionSource){message.info('请先在项目文件中选择衬底 POSCAR 或 CONTCAR。');return;}
     if(isSymmetry&&hasSymmetrySource(operation)&&!symmetrySource){message.info('请先选择用于对称性分析的结构文件。');return;}
     const validated=await form.validateFields();
     const activeFieldsOnly=group==='03'||isSymmetry||surfaceSourceOperation||operation==='surface_convergence'||adsorptionModel||sharedJobResources;
     let values=activeFieldsOnly?validated:form.getFieldsValue(true);
     values=Object.fromEntries(Object.entries(values).filter(([,v])=>v!==undefined&&v!==''&&(!activeFieldsOnly||v!==null)));
     if(bulkSourceOperation)Object.assign(values,{source:bulkSource,mode:bulkSourceKind==='file'?'single':bulkInput.directoryMode});
     if(bulkRootOperation&&bulkScan)values.root=bulkScan;
     if(operation==='surface_analyze')Object.assign(values,{source:surfaceSource,mode:surfaceKind==='file'?'single':surfaceInput.directoryMode});
     if(operation==='surface_generate'){
       values.poscar=surfaceSource;
       if(typeof values.bulk_source_metadata==='string'&&values.bulk_source_metadata.trim())
         values.bulk_source_metadata=JSON.parse(values.bulk_source_metadata);
       else delete values.bulk_source_metadata;
     }
     if(adsorptionModel){
       values.source=adsorptionSource;
       if(values.coverage_text)values.coverage_values=values.coverage_text.trim().split(/[\s,，;]+/).filter(Boolean);
       if(values.coverage_repeat)values.repeat_cells=[values.coverage_repeat];
       delete values.coverage_text;delete values.coverage_repeat;
     }
     if(operation==='bulk_scan'&&values.bulk_kpoints_mode==='project')delete values.bulk_kpoints_mode;
     if(isSymmetry&&hasSymmetrySource(operation)){
       values.source=symmetrySource;
       const sourceName=symmetrySource.split(/[\\/]/).at(-1)||'POSCAR';
       const expanded=operation==='symmetry_analyze'&&values.supercell_mode&&values.supercell_mode!=='none';
       if(!values.output_root&&(expanded||/^CONTCAR/i.test(sourceName))){
         // Retain the exact expanded structure for downstream use, even after a later run.
         const label=symmetrySource.split(/[\\/]/).slice(-4).join('_').replace(/[^a-z0-9_-]+/gi,'_').slice(0,64);
         values.output_root=`analysis/surface_symmetry/${label}_${crypto.randomUUID().slice(0,12)}`;
       }
       if((operation==='symmetry_seeds'||operation==='symmetry_ads')&&values.wallpaper_group)values.parent_group=values.wallpaper_group;
       if(Array.isArray(values.physical_site_types)&&!values.physical_site_types.length)delete values.physical_site_types;
     }
     if(preview&&current.preview)values.preview_only=true;
     await launch(values);
   }catch(e:any){if(e.message)report(e);}
 };
 const send=async()=>{if(!project)return message.info('请先选择项目');const text=question.trim();if(!text)return;setQuestion('');await assistant.send(text,{selected_file:group==='03'&&bulkSource?bulkSource:selectedFile,selected_task_id:task?.id||null});};
 const canReuse=task?.preview_reusable&&task.status==='succeeded'&&
   !catalog.operations.find((o:Obj)=>o.id===task.operation)?.unavailable_reason;
 const filesShown=(files.entries as Obj[]).filter(f=>group!=='02'||(
   (!onlyStructures||f.directory||/^(POSCAR|CONTCAR)|\.(cif|xyz|extxyz|vasp)$/i.test(f.name))&&
   (!fileSearch||f.name.toLowerCase().includes(fileSearch.trim().toLowerCase()))));
 const relativeFolders=String(files.relative||'.').split('/').filter(value=>value!=='.');
 const recentScanRevision=tasks.find(t=>['bulk_scan','bulk_eos','bulk_refine','bulk_optimize','bulk_followup'].includes(t.operation)&&t.status==='succeeded')?.id||'';
 const eosResult=savedEOS?.result||(task?.operation==='bulk_eos'&&task.status==='succeeded'&&!savedEOS?task.result:undefined);
 const preparationRoot=task?.operation==='bulk_followup'?task.result?.root:undefined;
 const preparationAnalysis=preparationRoot&&tasks.find(t=>t.operation==='bulk_eos'&&t.status==='succeeded'&&
   t.result?.analyses?.some((analysis:Obj)=>analysis.root===preparationRoot));
 const libraryTask=(op:string)=>task?.operation===op?task:tasks.find(t=>t.operation===op&&
   (!bulkScan||bulkPathKey(t.parameters?.root||t.result?.scan_root||'')===bulkPathKey(bulkScan)));
 const summarizeScans=()=>{
   if(busy)return;
   if(bulkSource&&!bulkScan){message.info('请选择要汇总的体相扫描目录。');return;}
   void launch(bulkScan?{root:bulkScan}:{},'bulk_summary');
 };
 const createFolder=async()=>{
   if(creatingFolder||!project||!newFolder?.trim()||!files.path)return;
   setCreatingFolder(true);
   try{
     await api(`/servers/${project.server_id}/directories`,{path:files.path,new_directory:newFolder.trim()});
     setNewFolder(null);await listFiles(files.relative,true);message.success('文件夹已创建');
   }catch(e){report(e);}finally{setCreatingFolder(false);}
 };
 const showTask=(value:Obj)=>{
   ++eosRequest.current;setSavedEOS(null);setTask(value);
   if(group==='03'&&(value.operation==='bulk_export'||value.operation==='bulk_summary')){
     setOperation('bulk_export');setTab('bulk-library');
   }else setTab(resultTabs[value.operation]||'tasks');
 };
 const writeSymmetryPreview=()=>{
   if(!task||busy)return;
   const count=Number(task.result?.candidate_count||0);
   modal.confirm({title:`写出 ${count.toLocaleString()} 个构型目录`,okText:'确认写出',
     content:<>将以本次预览的参数重新构造并写盘。{typeof task.result?.estimated_disk_bytes==='number'&&
       `预计占用 ${formatBytes(task.result.estimated_disk_bytes)}。`}</>,
     onOk:async()=>{await launch({...task.parameters,preview_only:false,...(count>100000?{allow_large_output:true}:{})},task.operation);}});
 };
 const showPreparedEOS=()=>{
   if(!preparationAnalysis||!preparationRoot||!task?.id)return;
   const result=preparationAnalysis.result as EOSResult;
   ++eosRequest.current;
   setSavedEOS({root:preparationRoot,preparationId:task.id,
     result:{...result,analyses:result.analyses.filter(analysis=>analysis.root===preparationRoot)}});
   setTab('bulk-eos');
 };
 if(!ready)return <div className="login"><div className="login-art"><div className="orbit-logo">S</div><h1>SurfaceKit</h1><p>从结构，到发现。</p><span>Materials research, connected.</span></div><Card className="login-card"><Tag color="cyan">LOCAL WORKBENCH · A</Tag><h2>连接你的科研工作台</h2><p>使用启动命令打印的本地访问链接，或在下方输入访问令牌。</p><Input.Password value={access} onChange={e=>setAccess(e.target.value)} placeholder="本地访问令牌" onPressEnter={()=>api('/session',{token:access}).then(refresh).catch(report)}/><Button type="primary" block onClick={()=>api('/session',{token:access}).then(refresh).catch(report)}>进入工作台 <ArrowRightOutlined/></Button><small>SSH与DeepSeek密钥分别在工作台设置中配置。</small></Card></div>;
 return <div className="shell">
  <aside className="sidebar"><div className="brand"><div className="brand-mark">S</div><div>SurfaceKit<small>RESEARCH WORKBENCH</small></div></div><div className="workspace-label">工作空间 <span>SSH · 服务器</span></div>
   <div className="project-select"><Select showSearch optionFilterProp="label" value={project?.id} placeholder="选择服务器项目"
     onChange={id=>selectProject(projects.find(p=>p.id===id)||null)} options={projects.map(p=>({value:p.id,label:p.name,title:p.root}))}/>
     <Tooltip title="浏览服务器、连接项目或新建文件夹"><Button type="text" icon={<PlusOutlined/>} onClick={()=>servers.length?setProjectModal(true):setServerModal(true)} aria-label="浏览或新增工作空间"/></Tooltip></div>
   {project&&<div className="workspace-side-actions">
     <Button size="small" type="link" onClick={()=>{
       projectForm.setFieldsValue({server_id:project.server_id,root:project.root,name:project.name,reference_roots:project.reference_roots||[]});
       setProjectModal(true);
     }}>浏览目录</Button>
     <Button size="small" type="link" onClick={()=>{
       if(mpStructure){setMaterialSource(mpStructure);return;}
       if(workspacePOSCAR){setMaterialSource({path:structurePath,source:structureLocation});return;}
       chooseGroup('02');chooseFileSource('mp');message.info('请选中一个 MP POSCAR，再点击「新建材料工作空间」。');
     }}>新建材料</Button>
   </div>}
   <div className="nav-label">研究流程</div><nav>{Object.entries(catalog.groups).map(([id,label],i)=>{const Icon=groupIcons[i];return <button key={id} className={group===id?'nav-item selected':'nav-item'} onClick={()=>chooseGroup(id)}><span className="nav-num">{id}</span><Icon/><span>{String(label)}</span>{group===id&&<span className="nav-dot"/>}</button>;})}</nav>
   <div className="sidebar-bottom"><div className="connection-dot"/><div>{servers.find(server=>server.id===project?.server_id)?.name||'计算服务器'}<small>{project?.root||'请选择服务器项目'}</small></div></div>
  </aside>
  <div className="main-column"><header><div className="breadcrumbs"><a href="/">新版首页</a> <span>/</span> 工作台 <span>/</span> {catalog.groups[group]}</div><Space size={16}><Tag bordered={false} color="cyan">v{version}</Tag><Button icon={<CloudServerOutlined/>} onClick={()=>setServerModal(true)}>服务器</Button><Button icon={<SettingOutlined/>} onClick={()=>{settingsForm.setFieldsValue(settings);setSettingsModal(true);}}>设置</Button></Space></header>
   <main><div className="page-heading"><div><div className="eyebrow">SURFACEKIT / SCIENTIFIC WORKFLOWS</div><h1>{catalog.groups[group]}<span className="heading-dot">.</span></h1><p>选择结构，定义参数，连接研究的每一步。</p></div><div className="task-counter"><span className={active.length?'pulse':''}/><b>{active.length}</b> 个后台任务 <Button type="text" icon={<ArrowRightOutlined/>} onClick={()=>setTab('tasks')}/></div></div>
    <div className={'workspace-grid'+(tab==='structure-editor'&&editorPath?' editing':Object.values(resultTabs).includes(tab)&&tab!=='bulk-library'?' bulk-analysis-layout':'')}><div className="left-panels">{showMP&&project?(batches.length?<MPDownloadPanel key={project.id} project={project.id} batches={batches} onOpen={previewMP} onCreate={setMaterialSource} sourceControls={fileSourceControls}/>
      :<section className="panel file-panel"><div className="panel-head">{fileSourceControls}</div><div className="file-empty">{!recentMP?'正在读取下载记录…':recentMP.partial?'部分下载记录读取失败。可在项目文件中打开下载目录。':'当前服务器账号下暂无已完成的 MP 下载'}</div></section>):<section className="panel file-panel">
      <div className="panel-head">{group==='02'&&project?fileSourceControls:<span><FolderOpenOutlined/> 项目文件</span>}
        {project&&<Space>
          {fileLocation==='project'&&<Upload showUploadList={false} beforeUpload={async file=>{
            const data=await file.arrayBuffer();const b64=btoa(Array.from(new Uint8Array(data),b=>String.fromCharCode(b)).join(''));
            const directory=files.relative;
            try{await api(`/projects/${project.id}/file`,{path:(directory==='.'?'':directory+'/')+file.name,data_base64:b64});
              if(projectIdRef.current===project.id)await listFiles(directory,true,'project');message.success('文件已上传');
            }catch(e){report(e);}return false;
          }}><Button type="text" size="small" icon={<UploadOutlined/>} aria-label="上传到项目目录"/></Upload>}
          <Button type="text" size="small" aria-label="刷新项目文件" icon={<ReloadOutlined/>} loading={fileLoading} onClick={()=>listFiles(path,true)}/>
        </Space>}
      </div>
      {project?<><div className="remote-file-location">
        <Select size="small" aria-label="服务器文件位置" options={includesSurfaceCalculations(group)?[fileLocations[0],surfaceCalculationLocation,...fileLocations.slice(1)]:fileLocations} value={fileLocation}
          onChange={(value:FileLocation)=>void listFiles('.',false,value)}/>
        <small title={files.path}>{files.path||servers.find(server=>server.id===project.server_id)?.name}</small>
      </div>
      {fileLocation==='project'&&project.material_parent_id&&<Space wrap className="workspace-quick-paths" size={4}>
        {[['体相输入','inputs/bulk'],['体相计算','generated/bulk'],['表面','generated/surface'],['吸附','generated/adsorption'],['分析','analysis']].map(([label,p])=>
          <Button size="small" key={p} onClick={()=>void listFiles(p)}>{label}</Button>)}
      </Space>}
      {group==='02'&&<div className="project-file-helpers">
        <div className="project-file-trail" aria-label="当前目录路径">
          <button type="button" onClick={()=>void listFiles('.')}>根目录</button>
          {relativeFolders.map((folder,i)=><React.Fragment key={i}><span>/</span><button type="button"
            onClick={()=>void listFiles(relativeFolders.slice(0,i+1).join('/'))}>{folder}</button></React.Fragment>)}
        </div>
        <Input size="small" allowClear placeholder="筛选已载入文件" aria-label="筛选已载入文件" value={fileSearch} onChange={e=>setFileSearch(e.target.value)}/>
        <Space size={4} wrap><Checkbox checked={onlyStructures} onChange={e=>setOnlyStructures(e.target.checked)}>只看结构文件</Checkbox>
          {fileLocation==='project'&&<Button size="small" type="link" disabled={!files.path||!!fileError||fileLoading}
            onClick={()=>setNewFolder('')}>新建文件夹</Button>}
          {workspacePOSCAR&&<Button size="small" type="link"
            onClick={()=>setMaterialSource({path:structurePath,source:structureLocation})}>用选中 POSCAR 新建材料</Button>}</Space>
      </div>}
      <Input className="path-input" size="small" aria-label="服务器目录" value={path} onChange={e=>setPath(e.target.value)}
        onPressEnter={()=>listFiles(path)} prefix={<FolderOutlined/>}/>
      {fileError&&<Alert type="warning" showIcon message={fileError==='Select a directory'?'服务器上的目录不存在，请选择其他位置。':fileError}/>}
      <div className="file-list" aria-busy={fileLoading}>
        {fileLoading&&!files.entries.length&&<div className="file-empty"><Spin size="small"/> 正在读取服务器文件…</div>}
        {!fileLoading&&files.relative!=='.'&&!fileError&&<button className="file-row" onClick={()=>listFiles(files.relative.split('/').slice(0,-1).join('/')||'.')}>↰ 上一级</button>}
        {filesShown.map((f:Obj)=><button key={f.path} title={f.name} className={'file-row '+(selectedFile&&(selectedFile===(f.absolute||f.path)||
          (surfaceSourceOperation&&fileLocation==='project'&&selectedFile===project.root+'/'+f.path))?'file-selected':'')} onClick={()=>openFile(f)}>
          {f.directory?<FolderOutlined className="folder-icon"/>:<FileOutlined/>}<span>{f.name}</span><small>{f.directory?'':formatBytes(f.size)}</small>
        </button>)}
        {!fileLoading&&!fileError&&!filesShown.length&&<div className="file-empty">{files.entries.length?'已载入的文件中没有匹配项':'当前目录为空'}</div>}
      </div>
      {files.total>files.entries.length&&<Button size="small" type="link" onClick={loadMoreFiles} loading={fileLoading}>加载更多 ({files.entries.length}/{files.total})</Button>}</>
      :<div className="file-empty">连接计算服务器后浏览项目文件
        <Button size="small" onClick={()=>setServerModal(true)}>打开服务器工作台</Button>
      </div>}</section>}
     <section className="panel parameter-panel"><div className="panel-head"><span><ExperimentOutlined/> 操作与参数</span><Tag bordered={false}>{ops.length} 项</Tag></div><Select className="operation-select" value={visibleOperation} onChange={chooseOperation} options={ops.map((o:Obj)=>({value:o.id,label:o.id==='config_read'?'查看和编辑计算配置':o.id==='profiles'?'VASP 参数模板':symmetryOperations[o.id as keyof typeof symmetryOperations]||o.label}))}/>
      {group==='02'&&operation!=='mp_status'&&<Button type="link" size="small" disabled={!project} onClick={()=>setMPKeyOpen(true)}>设置或更换 MP 密钥</Button>}
      {unavailable&&<Alert type="info" showIcon message={unavailable} style={{margin:16}}/>}
      {current&&!editingConfiguration&&!unavailable&&<Form form={form} layout="vertical" size="small" className="parameter-form">{group==='02'
       ?<MPParameters operation={operation} projectId={project?.id}/>
       :group==='03'?<BulkParameters key={project?.id} operation={operation} form={form} projectId={project?.id}
         scanHistory={operation==='bulk_eos'&&project&&<RecentBulkScans projectId={project.id} scan={bulkScan}
           revision={recentScanRevision} onSelect={chooseBulkScan} onOpen={openSavedEOS}/>}
         latestDownload={batches[0]?.result.output_dir} source={bulkSource} sourceKind={bulkSourceKind}
         directoryMode={bulkInput.directoryMode} scan={bulkScan} onSource={chooseBulkSource} onScan={chooseBulkScan} onPreview={previewStructure}
         onSourceKind={sourceKind=>updateBulkSelection({sourceKind,scan:null})}
         onDirectoryMode={directoryMode=>updateBulkSelection({directoryMode,scan:null})} defaultScales={scaleDefaults}/>
       :surfaceSourceOperation?<SurfaceParameters key={project?.id} operation={operation} form={form} projectId={project?.id}
         source={surfaceSource} sourceKind={surfaceKind} directoryMode={surfaceInput.directoryMode}
         initialDirectory={{source:fileLocation,path:files.relative||'.'}} onSource={chooseSurfaceSource}
         onSourceKind={sourceKind=>updateSurfaceSelection({sourceKind})}
         onDirectoryMode={directoryMode=>updateSurfaceSelection({directoryMode})} onPreview={previewStructure}/>
       :operation==='surface_convergence'?<SurfaceConvergenceParameters projectRoot={project?.root} serverId={project?.server_id}/>
       :adsorptionModel?<AdsorptionParameters key={project?.id} source={adsorptionSource} recent={recentSurfaceSlabs} recentLoading={recentSlabsLoading}
         onBrowse={browseSurfaceCalculations} onSource={path=>void selectSlabPath(path,chooseAdsorptionSource)}
         onRecentSource={path=>void selectSlabPath(path,chooseAdsorptionSource,true)}/>
       :isSymmetry?<SymmetryParameters key={project?.id} operation={operation} projectId={project?.id} source={symmetrySource}
         onSource={chooseSymmetrySource} onPreview={previewStructure} properties={current.schema.properties}
         recent={recentSurfaceSlabs} recentLoading={recentSlabsLoading} onBrowseSlabs={browseSurfaceCalculations} onRecentSource={chooseRecentSymmetrySlab}
         groups={symmetryOptions?.groups} orientations={symmetryOptions?.orientations}
         renderField={(name,label)=><Field key={operation+name} name={name} label={label} schema={current.schema.properties[name]} root={current.schema}/>}/>
       :<><div className="operation-description">{current.description}</div>{fields.slice(0,7).map(([k,v])=><Field key={operation+k} name={k} schema={v} root={current.schema}/>)}
       {sharedJobResources&&<LSFResourceFields form={form} config={jobResourceConfig} nodesDefault={current.schema.properties.nodes.default}/>}
       {fields.length>7&&<Collapse ghost items={[{key:'advanced',forceRender:true,label:`更多参数 (${fields.length-7})`,children:fields.slice(7).map(([k,v])=><Field key={operation+k} name={k} schema={v} root={current.schema}/>)}]}/>}
      {selectedFile&&<Button type="link" size="small" onClick={()=>{const k=current.path_fields.find((k:string)=>['source','poscar','workdir'].includes(k));if(k)form.setFieldValue(k,selectedFile);}}>使用选中文件作为输入 ↗</Button>}</>}</Form>}
      {operation!=='mp_status'&&!unavailable&&!adsorptionPaused&&<div className="run-actions">{editingConfiguration
        ?<Button block type="primary" onClick={()=>setTab('configuration')}>打开配置编辑 <ArrowRightOutlined/></Button>
        :isSymmetry&&current?.preview?<Button type="primary" block onClick={()=>submit(true)} loading={busy} disabled={!project}>预览可行构型 <ArrowRightOutlined/></Button>
        :<>{current?.preview&&<Button onClick={()=>submit(true)} loading={busy}>搜索预览</Button>}
         <Button type="primary" block onClick={()=>submit(false)} loading={busy} disabled={!project}>
           {operation==='bulk_export'?'导出优化体相':adsorptionModel?'生成吸附候选':'运行操作'} <ArrowRightOutlined/></Button></>}</div>}
     </section></div>
     <section className="panel center-panel"><Tabs activeKey={tab} onChange={setTab} items={[
      ...(group==='01'?[{key:'configuration',label:'配置编辑',children:project
        ?<ProjectConfiguration key={project.id} project={project as {id:string;name:string;root:string;server_id?:string}} mode={operation==='profiles'?'profiles':'general'} onSaved={()=>void listFiles(path,true)}/>
        :<Empty description="请选择项目后查看计算配置"/>}]:[]),
      ...(group==='08'?[{key:'remotejobs',label:'服务器作业',children:<RemoteJobs servers={servers as any} projectId={project?.id} projectServerId={project?.server_id} onChooseDirectory={()=>setProjectModal(true)}/>}]:[]),
      ...(group==='03'?[{key:'bulk-library',label:'优化体相与参考库',children:tab==='bulk-library'&&(project
        ?<BulkLibrary key={project.id} projectId={project.id} projectRoot={project.root} scanRoot={bulkScan}
          exportTask={libraryTask('bulk_export') as React.ComponentProps<typeof BulkLibrary>['exportTask']}
          summaryTask={libraryTask('bulk_summary') as React.ComponentProps<typeof BulkLibrary>['summaryTask']}
          onBrowse={(directory,source)=>void listFiles(directory,true,source)} onPreview={previewStructure}
          onUse={(poscar,source)=>{chooseOperation('bulk_analyze');chooseBulkSource(poscar,'file',source);}}
          onSummary={summarizeScans} onReport={report=>void openFile({path:report,name:'bulk_workflow_summary.json'},'project')}
          onSelectScan={root=>{setOperation('bulk_export');chooseBulkScan(root);}}/>
        :<Empty description="请选择一个项目后查看优化体相"/>)}]:[]),
      {key:'structure-editor',label:'编辑结构',children:tab==='structure-editor'&&(project&&editorPath?
        <StructureEditor key={JSON.stringify([project.id,showMP?mpStructure:editorPath,structureLocation])}
          projectId={project.id} projectName={project.name} path={editorPath} source={showMP?'project':structureLocation}
          mp={showMP?mpStructure:null} workflow={group} onSaved={editorSaved} onSelect={(i:number)=>{if(!showMP&&'center_atom' in (current?.schema.properties||{}))form.setFieldValue('center_atom',i);}}/>
        :<Empty description={showMP?'选择左侧下载的 POSCAR 查看或编辑原子结构':'选择左侧的结构文件查看或编辑'}/>)},
      {key:'file',label:'文件查看',children:fileData?<div className="file-preview">
        <div className="result-toolbar"><span>{selectedFile} · {formatBytes(fileData.size)}{readLocation!=='project'&&' · 只读'}</span>
          <a href={'/api'+fileEndpoint('download')}>下载原文件</a>
        </div>
        {fileData.mime.startsWith('image/')?<img className="preview-image" src={`data:${fileData.mime};base64,${fileData.data_base64}`}/>:<>
          <Input.TextArea className="code-editor" value={editor} readOnly={readLocation!=='project'||fileData.truncated} onChange={e=>setEditor(e.target.value)} rows={25}/>
          {fileData.truncated?<Alert message="当前为分段预览，可下载原文件查看完整内容。" type="info"/>
            :readLocation==='project'&&<Button onClick={async()=>{
              try{await api(`/projects/${project!.id}/file`,{path:selectedFile,data_base64:btoa(unescape(encodeURIComponent(editor))),overwrite:true,expected_sha256:fileData.sha256});
                message.success('已保存');void openFile({path:selectedFile,name:selectedFile},'project');
              }catch(e){report(e);}
            }}>保存修改</Button>}
          <Button type="link" onClick={async()=>{
            const id=fileOpenRequest.current;
            try{const data=await api(fileEndpoint('file',{offset:'-65536'}));if(id===fileOpenRequest.current){setFileData(data);setEditor(data.text);}}
            catch(e){if(id===fileOpenRequest.current)report(e);}
          }}>查看末尾日志</Button>
        </>}
      </div>:<Empty description="选择一个文本、图片或结果文件"/>},
      ...(task?.operation==='bulk_analyze'?[{key:'bulk-analysis',label:'晶格分析结果',children:tab==='bulk-analysis'&&(
        task.status==='succeeded'&&project&&Array.isArray(task.result?.records)
          ?<BulkAnalysisResult key={task.id} result={task.result} projectId={project.id} projectName={project.name} projectRoot={project.root} taskId={task.id}/>
          :<div className="bulk-analysis">{['queued','running'].includes(task.status)
            ?<Space><Spin size="small"/>正在分析晶格与对称性…</Space>
            :<Alert type="warning" message={task.error||statusLabel[task.status]||'暂无结果'}/>}
            <Button size="small" onClick={()=>setTab('tasks')}>查看任务与日志</Button></div>)}]:[]),
      ...(task?.operation==='surface_analyze'?[{key:'surface-analysis',label:'表面分析结果',children:tab==='surface-analysis'&&project&&
        <SurfaceAnalysisResult key={task.id} projectId={project.id} projectName={project.name} projectRoot={project.root}
          task={task as React.ComponentProps<typeof SurfaceAnalysisResult>['task']}/>}]:[]),
      ...(task?.operation==='surface_generate'?[{key:'surface-generation',label:'slab 生成结果',children:tab==='surface-generation'&&project&&
        <SurfaceGenerationResult key={task.id} projectId={project.id} projectName={project.name} projectRoot={project.root}
          task={task as React.ComponentProps<typeof SurfaceGenerationResult>['task']}
          tasks={tasks.filter(t=>t.operation==='jobs_submit') as React.ComponentProps<typeof SurfaceGenerationResult>['tasks']}
          onNodes={()=>setShowBulkNodes(true)} onBrowse={path=>void listFiles(path,true,'project')}
          onSubmit={async(values,generation)=>await launch(values,'jobs_submit',undefined,undefined,generation)}/> }]:[]),
      ...(task?.operation==='surface_convergence'?[{key:'surface-convergence',label:'表面能与收敛',children:tab==='surface-convergence'&&project&&
        <SurfaceConvergenceResult key={task.id} projectId={project.id} projectRoot={project.root}
          task={task as React.ComponentProps<typeof SurfaceConvergenceResult>['task']}
          onBrowse={path=>void listFiles(path,true,'project')}/> }]:[]),
      ...(task&&task.operation in symmetryOperations?[{key:'symmetry-results',label:'表面对称性结果',children:tab==='symmetry-results'&&project&&
        <SymmetryResults key={task.id} task={task as React.ComponentProps<typeof SymmetryResults>['task']}
          project={{id:project.id,name:project.name,root:project.root,referenceRoots:project.reference_roots}} onConfigure={configureSymmetry}
          onGenerateAsu={generateInlineAsu} onOpenAsu={showTask}
          onUseSupercell={group==='06'?useAnalyzedSupercell:undefined}
          onBrowse={directory=>void listFiles(directory,true,'project')} onWrite={writeSymmetryPreview} onLog={()=>setTab('tasks')}/> }]:[]),
      ...(task?.operation==='ads_models'?[{key:'adsorption-models',label:'吸附候选与编辑',children:tab==='adsorption-models'&&project&&
        <AdsorptionModelsResult key={task.id} projectId={project.id} projectName={project.name} projectRoot={project.root}
          task={task as React.ComponentProps<typeof AdsorptionModelsResult>['task']}
          tasks={tasks.filter(t=>t.operation==='jobs_submit') as React.ComponentProps<typeof AdsorptionModelsResult>['tasks']}
          onBrowse={directory=>void listFiles(directory,true,'project')} onNodes={()=>setShowBulkNodes(true)}
          onSubmit={async(values,id)=>await launch(values,'jobs_submit',undefined,undefined,undefined,id)}/> }]:[]),
      ...(savedEOS||task?.operation==='bulk_eos'?[{key:'bulk-eos',label:'EOS 与扫描结果',children:tab==='bulk-eos'&&project&&(
        eosResult?<BulkEOSResult key={savedEOS?.root||task?.id} result={eosResult} projectId={project.id} projectRoot={project.root}
          followup={{preparationId:savedEOS?.preparationId,
            tasks:tasks.filter(t=>['bulk_followup','jobs_submit'].includes(t.operation)) as React.ComponentProps<typeof BulkEOSResult>['followup']['tasks'],
            onLaunch:async values=>await launch(values,'bulk_followup'),
            onSubmitPrepared:async(values,id)=>await launch(values,'jobs_submit',undefined,id),
            onShowSubmission:id=>{
              const record=tasks.find(t=>t.id===id);
              if(record){setSavedEOS(savedEOS||{root:eosResult.scan_root,result:eosResult});setTask(record);setTab('tasks');}
              else void loadTasks();
            },
            onCheckNodes:()=>setShowBulkNodes(true),
            onRefit:root=>{chooseBulkScan(root);void launch({root},'bulk_eos');}}}/>
          :<EOSPending loading={savedEOS?!savedEOS.error:['queued','running'].includes(task?.status)}
            error={savedEOS?.error||task?.error||''}/>)}]:[]),
      {key:'tasks',label:<span>任务与结果 {active.length>0&&<Tag>{active.length}</Tag>}</span>,children:<div className="tasks-view"><div className="result-toolbar"><span>独立后台进程 · 结果持久保存</span><Button size="small" icon={<ReloadOutlined/>} onClick={loadTasks}/></div><div className="task-list">{tasks.map(t=><button key={t.id} onClick={()=>showTask(t)} className={'task-row '+(t.id===task?.id?'active':'')}><span className={'status-icon '+t.status}>{t.status==='running'?<LoadingOutlined/>:<CheckCircleOutlined/>}</span><span><b>{catalog.operations.find((o:Obj)=>o.id===t.operation)?.label||t.operation}</b><small>{t.id.slice(0,12)} · {new Date(t.created*1000).toLocaleString()}</small></span><Tag color={t.status==='succeeded'?'green':t.status==='failed'?'red':'default'}>{statusLabel[t.status]||t.status}</Tag></button>)}</div>{task?<div className="task-detail"><Space><Tag>{statusLabel[task.status]}</Tag>{['running','queued'].includes(task.status)&&<Button size="small" danger onClick={async()=>{await api(`/projects/${project!.id}/tasks/${task.id}/cancel`,{});loadTasks();}}>取消此后台任务</Button>}{canReuse&&<Button size="small" type="primary" onClick={()=>launch({...task.parameters,preview_only:false},task.operation,task.id)}>复用预览并写盘</Button>}</Space>{task.error&&<Alert type="error" message={task.error}/>}<h4>执行进度</h4><pre>{(task.events||[]).map((e:Obj)=>JSON.stringify(e)).join('\n')||'工作流日志将持续更新；无可估计总数时不显示虚构百分比。'}</pre><h4>结果</h4>{task.operation==='bulk_analyze'?<Button onClick={()=>setTab('bulk-analysis')}>打开晶格分析结果</Button>:task.operation==='bulk_eos'?<Button onClick={()=>setTab('bulk-eos')}>打开 EOS 与扫描结果</Button>:task.operation==='jobs_submit'&&task.result?<JobResult result={task.result} batchSubmission/>:<>{preparationAnalysis&&<Button onClick={showPreparedEOS}>打开已准备算例的 EOS 结果</Button>}<pre>{JSON.stringify(task.result||{},null,2)}</pre></>}<h4>运行日志</h4><pre>{task.log||'等待工作进程…'}</pre>{group==='03'&&task.operation==='bulk_scan'&&task.result?.roots?.map((root:string)=><Button key={root}
        onClick={()=>{chooseBulkScan(root);chooseOperation('bulk_eos');}}>分析此扫描目录 · {bulkPathKey(root).split('/').pop()}</Button>)}
      {group==='03'&&task.operation==='bulk_export'&&task.result?.outputs?.filter((row:Obj)=>row.poscar).map((row:Obj)=><Button key={row.poscar}
        onClick={()=>{chooseBulkSource(row.poscar);chooseOperation('bulk_analyze');}}>选用优化 POSCAR · {bulkPathKey(row.destination_dir).split('/').pop()}</Button>)}
      {task.result?.output_dir&&<Button onClick={()=>listFiles(task.result.output_dir)}>浏览输出目录 ↗</Button>}</div>:<Empty description="尚无任务，运行一个操作开始"/>}</div>}
     ]}/></section>
     <ResearchAssistant settings={settings} groupLabel={catalog.groups[group]} project={project}
       selectedFile={selectedFile} selectedTask={task} chat={assistant.chat} question={question}
       thinking={assistant.thinking} executing={busy} actions={assistant.actions} catalog={catalog}
       onQuestion={setQuestion} onSend={send} onSettings={()=>setSettingsModal(true)}
       onApply={action=>{chooseOperation(action.operation);setTimeout(()=>form.setFieldsValue(action.parameters),50);}}
       onExecute={async action=>{const value=await launch(action.parameters,action.operation);if(value)try{await assistant.recordTask(action,value.id);}catch(e){report(e);}}}
       onShowTask={async id=>{try{showTask(tasks.find(t=>t.id===id)||await api(`/projects/${project!.id}/tasks/${id}`));}catch(e){report(e);}}}
       historyLoading={assistant.loading} historyError={assistant.error} conversationTitle={assistant.session?.title}
       conversationStatus={assistant.session?.status} onHistory={()=>setHistoryOpen(true)} onNewConversation={assistant.newConversation}/>
    </div><footer><span><span className="connection-dot"/> 科学接口与桌面版本共用 · 保留原始结构和审计信息</span><span>SurfaceKit Workbench / Local-first</span></footer>
   </main></div>
  <Modal open={mpKeyOpen} destroyOnHidden title="设置或更换 MP 密钥" footer={null} onCancel={()=>setMPKeyOpen(false)}>
    <MPKeyEditor key={project?.id} projectId={project?.id}/>
  </Modal>
  {showBulkNodes&&project&&<Modal open width={1040} title="队列与计算节点" footer={null} onCancel={()=>setShowBulkNodes(false)}>
    <RemoteJobs servers={servers as any} projectId={project.id} projectServerId={project.server_id} initialOperation="node_availability"/>
  </Modal>}
  {materialSource&&project&&<MaterialWorkspace projectId={project.id} source={materialSource}
    onClose={()=>setMaterialSource(null)} onCreated={created=>{
      setProjects(old=>[created,...old]);selectProject(created);chooseGroup('03');
      previewStructure(created.poscar,'project');message.success('材料工作空间已创建并选中原始 POSCAR');
    }}/>}
  <Modal open={newFolder!==null} title="新建项目文件夹" okText="创建" confirmLoading={creatingFolder}
    okButtonProps={{disabled:!newFolder?.trim()}} onCancel={()=>{if(!creatingFolder)setNewFolder(null);}} onOk={createFolder}>
    <p className="workspace-path">{files.path}</p>
    <Input aria-label="新文件夹名称" value={newFolder||''} placeholder="文件夹名称" onChange={e=>setNewFolder(e.target.value)} onPressEnter={createFolder}/>
  </Modal>
  <Modal open={projectModal} title="浏览或连接工作空间" okText="打开工作空间" onCancel={()=>setProjectModal(false)} onOk={async()=>{
    try{const v=await projectForm.validateFields();const existing=projects.find(item=>item.server_id===v.server_id&&bulkPathKey(item.root)===bulkPathKey(v.root));
      const p=existing||await api('/projects',v);if(!existing)setProjects(old=>[p,...old]);selectProject(p);setProjectModal(false);}catch(e){report(e);}
  }}>
    <Form form={projectForm} layout="vertical">
      <Form.Item name="name" label="项目名称" rules={[{required:true}]}><Input placeholder="Au(111) 表面重构"/></Form.Item>
      <Form.Item name="server_id" label="计算服务器" rules={[{required:true,message:'请选择计算服务器'}]}>
        <Select placeholder="请选择计算服务器" options={servers.map(s=>({value:s.id,label:s.name}))}
          onChange={()=>projectForm.setFieldValue('root','')}/>
      </Form.Item>
      <Form.Item name="root" label="服务器项目路径" rules={[{required:true,pattern:/^\//,message:'请选择或输入服务器上的绝对路径'}]}>
        <Input placeholder="/home/user/research/Au111"/>
      </Form.Item>
      {projectServerId&&<RemoteDirectoryPicker serverId={projectServerId} value={projectForm.getFieldValue('root')} onChange={value=>{
        const existing=projects.find(p=>p.root===value&&p.server_id===projectServerId);
        projectForm.setFieldsValue({root:value,name:existing?.name||bulkPathKey(value).split('/').pop()||'服务器工作目录',
          reference_roots:existing?.reference_roots||[]});
      }}/>}
      <Form.Item name="reference_roots" label="附加参考目录（逐项输入后按Enter）"><Select mode="tags" tokenSeparators={[';']}/></Form.Item>
    </Form>
  </Modal>
  <DeepSeekSettings open={settingsModal} settings={settings} onClose={()=>setSettingsModal(false)} onSaved={setSettings}/>
  <ConversationHistory open={historyOpen} onClose={()=>setHistoryOpen(false)} projects={projects}
    projectId={project?.id} groups={catalog.groups} activeId={assistant.session?.id} revision={assistant.revision}
    onChanged={assistant.changed} onOpen={record=>{
      const target=projects.find(p=>p.id===record.project_id);
      if(!target)return message.error('该对话的项目不在当前工作台中');
      rememberConversation(record.project_id,record.group,record.id);
      if(project?.id===record.project_id&&group===record.group)void assistant.load(record.id);
      else{selectProject(target);chooseGroup(record.group);}
      setHistoryOpen(false);
    }}/>
  <ServerSettings open={serverModal} onClose={()=>setServerModal(false)} servers={servers as any} onChange={setServers}
    nativeKeyPicker={nativeKeyPicker} project={project as any} onStarted={result=>{
      setProjects(old=>[result.project,...old.filter(p=>p.id!==result.project.id)]);selectProject(result.project);
      setRuntime(result.runtime);setServerModal(false);
    }}/>
  <Modal open={!!runtime} title="远程运行环境" onCancel={()=>setRuntime(null)} footer={<Button onClick={()=>setRuntime(null)}>进入工作台</Button>}>
    {runtime&&<RuntimeDetails runtime={runtime}/>}
  </Modal>
 </div>;
}

createRoot(document.getElementById('root')!).render(<ConfigProvider locale={zhCN} theme={{token:{colorPrimary:'#15776e',borderRadius:8,fontFamily:'Inter, "Segoe UI", "Microsoft YaHei", sans-serif',fontSize:13,colorBgLayout:'#f5f7f6'},components:{Button:{controlHeight:34},Tabs:{inkBarColor:'#15776e'}}}}><AntApp><Workbench/></AntApp></ConfigProvider>);
