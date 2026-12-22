import {useEffect,useState} from 'react';
import {Alert,Input,Modal,Spin} from 'antd';
import {api} from './api';

type Info={formula:string;parent:string;sha256:string;filename:string};
export type MPSource={task:string;project_id:string;group:string;name:string;revision:string};
export type MaterialSource=MPSource|{path:string;source:string};
type Project={id:string;name:string;root:string;poscar:string;server_id?:string};

export default function MaterialWorkspace({projectId,source,onClose,onCreated}:{
  projectId:string;source:MaterialSource;onClose:()=>void;onCreated:(project:Project)=>void;
}) {
  const [info,setInfo]=useState<Info>(),[name,setName]=useState(''),[error,setError]=useState('');
  const [loading,setLoading]=useState(true),[saving,setSaving]=useState(false);
  const endpoint=`/projects/${projectId}/material-workspace`;
  useEffect(()=>{
    let active=true;
    api(endpoint,'task' in source?{mp:source}:{file:source}).then((result:Info)=>{
      if(active){setInfo(result);setName(result.formula);}
    }).catch(e=>{if(active)setError(e.message);}).finally(()=>{if(active)setLoading(false);});
    return ()=>{active=false;};
  },[endpoint,source]);
  async function create(){
    if(!info)return;
    setSaving(true);setError('');
    try{onCreated(await api(endpoint,{...('task' in source?{mp:source}:{file:source}),name:name.trim(),sha256:info.sha256}));}
    catch(e){setError(e instanceof Error?e.message:String(e));}
    finally{setSaving(false);}
  }
  return <Modal title={'task' in source?'从 MP 结构新建材料工作空间':'从 POSCAR 新建材料工作空间'} open okText="创建并打开" cancelText="取消"
    confirmLoading={saving} okButtonProps={{disabled:!info||!name.trim()}} onOk={create}
    onCancel={()=>{if(!saving)onClose();}}>
    {loading&&<p><Spin size="small"/> 正在读取 POSCAR 和化学式…</p>}
    {info&&<>
      <p className="workspace-path">{info.filename}</p>
      <label htmlFor="material-directory-name">材料目录名</label>
      <Input id="material-directory-name" value={name} maxLength={80} onChange={e=>setName(e.target.value)} />
      <p className="workspace-path">{info.parent}/materials/{name.trim()||info.formula}</p>
      <p>原始 POSCAR 保存到 inputs/bulk。体相、表面和吸附分别写入 generated 下的 bulk、surface 和 adsorption。</p>
    </>}
    {error&&<Alert type="error" showIcon message={error}/>}
  </Modal>;
}
