import {useEffect,useRef,useState} from 'react';
import {Alert,Button,Space,Spin} from 'antd';
import {api} from './api';

type Opened = {
  state?: {session:string; revision:number};
  reason?: string;
  original_base64?: string;
  surface?: {layers:number;requested_layers:number;termination:number;termination_count:number;top:string;bottom:string};
};
type Cell = {task:string; record:number; basis:'input'|'primitive'|'conventional'; label:string; fold:number};
export type SurfaceView = {task:string; record:number; basis:'input'|'primitive'|'conventional'|'plane'|'generated';plane?:number;label:string};

export default function StructureEditor({projectId,projectName,path,researchId,expectedDigest,source='project',mp,cell,surfaceView,surfaceSlab,workflow,onSaved,onSelect,onDirty,viewportHeight}:{
  projectId:string; projectName:string; researchId?:string; expectedDigest?:string; path:string; source?:string; mp?:Record<string,unknown>|null;
  cell?:Cell; surfaceView?:SurfaceView; surfaceSlab?:boolean; workflow:string; onDirty?:(dirty:boolean)=>void; onSaved?:(result:any)=>void; onSelect?:(index:number)=>void; viewportHeight?:string;
}) {
  const [opened,setOpened]=useState<Opened>(),[error,setError]=useState('');
  const [attempt,setAttempt]=useState(0),[closed,setClosed]=useState(false);
  const [expanded,setExpanded]=useState(false);
  const frame=useRef<HTMLIFrameElement>(null);
  const task=surfaceView?.task||cell?.task, record=surfaceView?.record??cell?.record, basis=surfaceView?.basis||cell?.basis;
  const plane=surfaceView?.plane;
  useEffect(()=>{
    let alive=true;
    setOpened(undefined);setError('');setClosed(false);
    const origin=surfaceView?{surface_view:{task,record,basis,plane}}:task?{cell:{task,record,basis}}:{path,source,mp};
    api(`/projects/${projectId}/structure-editor/open`,{...origin,compact:true,expected_digest:expectedDigest})
      .then(result=>{if(alive)setOpened(result);})
      .catch(e=>{if(alive)setError(e.message);});
    return()=>{alive=false;};
  },[projectId,path,expectedDigest,source,mp?.task,mp?.group,mp?.name,mp?.revision,task,record,basis,plane,attempt]);
  useEffect(()=>{
    const receive=(event:MessageEvent)=>{
      if(event.origin!==location.origin||event.source!==frame.current?.contentWindow||
         event.data?.channel!=='surfacekit-editor')return;
      if(event.data.type==='maximize'&&researchId)setExpanded(event.data.active===true);
      if(event.data.type==='dirty')onDirty?.(!!event.data.dirty);
      if(event.data.type==='saved')onSaved?.(event.data.result);
      if(event.data.type==='closed')setClosed(true);
      if(event.data.type==='select'&&Number.isInteger(event.data.index))onSelect?.(event.data.index);
    };
    window.addEventListener('message',receive);
    return()=>window.removeEventListener('message',receive);
  },[onSaved,onSelect,researchId,onDirty]);
  if(closed||error)return <Alert type={error?'error':'info'} message={error||'已关闭结构'}
    action={<Button onClick={()=>setAttempt(n=>n+1)}>重新打开</Button>}/>;
  if(!opened)return <Spin tip={`正在用 WEAS × ASE 打开${surfaceView?.label||cell?.label||path}…`}><div style={{height:160}}/></Spin>;
  if(!opened.state)return <Space direction="vertical">
    <Alert type="warning" message="无法读取结构" description={opened.reason}/>
    {opened.original_base64&&<a download={path.split('/').pop()}
      href={'data:application/octet-stream;base64,'+opened.original_base64}>原样下载源文件</a>}
  </Space>;
  const url='/structure-editor/editor.html?'+new URLSearchParams({
    project:projectId,name:projectName,path,workflow,...(researchId?{research:researchId}:{}),session:opened.state.session,revision:String(opened.state.revision),
    ...(surfaceSlab?{surface_slab:'1'}:{}),
    ...(mp?{mp:'1'}:{}),...(cell?{snapshot:cell.label,fold:String(cell.fold)}:{}),
    ...(surfaceView?{snapshot:surfaceView.label,...(['plane','generated'].includes(surfaceView.basis)?{surface_snapshot:'1'}:{})}:{}),
  });
  return <div className={expanded?"structure-editor-workspace canvas-expanded":"structure-editor-workspace"}>{opened.surface&&<Alert type="info" showIcon
    message={`薄层预览 · ${opened.surface.layers} 层（目标 ${opened.surface.requested_layers} 层） · 代表终止 ${opened.surface.termination}/${opened.surface.termination_count}`}
    description={`上表面 ${opened.surface.top}，下表面 ${opened.surface.bottom}。在编辑器中点击「布里渊区」查看该面的二维倒易区。`}/>}
    <iframe ref={frame} src={url} title="SurfaceKit WEAS ASE 结构编辑器"
      style={{width:'100%',height:viewportHeight||'100%',minHeight:viewportHeight?0:900,border:0}}/></div>;
}
