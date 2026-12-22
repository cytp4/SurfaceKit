import {useEffect,useState,type ReactNode} from 'react';
import {Alert,Button,Input,Modal,Pagination,Select,Space} from 'antd';
import {FileOutlined,ReloadOutlined} from '@ant-design/icons';
import {api,formatBytes} from './api';
import type {MPSource} from './MaterialWorkspace';

type Row={group:string;name:string;size:number;revision:string};
type Obj=Record<string,any>;

export default function MPDownloadPanel({project,batches,sourceControls,onOpen,onCreate}:{
  project:string;batches:Obj[];sourceControls:ReactNode;onOpen:(data:MPSource|null)=>void;onCreate:(data:MPSource)=>void;
}) {
  const [chosen,setChosen]=useState('');
  const key=(b:Obj)=>(b.project_id||project)+':'+b.id;
  const batch=batches.find(b=>key(b)===chosen)||batches[0];
  const base=`/projects/${batch.project_id||project}/mp-downloads/${batch.id}`;
  const choice=(b:Obj)=>(b.result?.elements||[]).join('–')+' · '+new Date((b.finished||b.created)*1000).toLocaleString('zh-CN');
  const [rows,setRows]=useState<Row[]>([]),[directory,setDirectory]=useState('');
  const [group,setGroup]=useState(''),[page,setPage]=useState(1),[refresh,setRefresh]=useState(0);
  const [selected,setSelected]=useState<Row|null>(null),[error,setError]=useState('');
  const [edit,setEdit]=useState<'rename'|'delete'|null>(null),[name,setName]=useState('');
  const [loading,setLoading]=useState(false),[saving,setSaving]=useState(false);
  useEffect(()=>{
    let active=true;
    setSelected(null);onOpen(null);setRows([]);setDirectory('');
    setLoading(true);setError('');setEdit(null);
    api(base+'/list',{}).then(result=>{if(active){setRows(result.entries);setDirectory(result.directory);}})
      .catch(e=>{if(active)setError(e.message);}).finally(()=>{if(active)setLoading(false);});
    return ()=>{active=false;};
  },[base,refresh,onOpen]);
  function clearSelection(){setSelected(null);onOpen(null);setError('');}
  function source(row:Row){
    return {task:batch.id,project_id:batch.project_id||project,group:row.group,name:row.name,revision:row.revision};
  }
  function open(row:Row){
    setSelected(row);setError('');
    onOpen(source(row));
  }
  function choose(id:string){setChosen(id);setGroup('');setPage(1);}
  async function change(){
    if(!selected||!edit)return;
    setSaving(true);setError('');
    try{
      await api(base+'/'+edit,{...selected,new_name:name});
      clearSelection();setEdit(null);setRefresh(n=>n+1);
    }catch(e){setError(String(e));}finally{setSaving(false);}
  }
  const filtered=rows.filter(row=>!group||row.group===group);
  const current=Math.min(page,Math.max(1,Math.ceil(filtered.length/50)));
  return <section className="panel file-panel">
    <div className="panel-head">{sourceControls}<Space>
      <Button size="small" type="text" aria-label="刷新下载文件" icon={<ReloadOutlined/>} loading={loading} onClick={()=>setRefresh(n=>n+1)}/>
    </Space></div>
    <div style={{display:'grid',gap:6,padding:'8px 12px'}}>
      <details className="recent-downloads" open>
        <summary>最近下载（{Math.min(5,batches.length)}）</summary>
        {batches.slice(0,5).map(b=><button type="button" key={key(b)} onClick={()=>choose(key(b))}
          className={key(b)===key(batch)?'selected':''} aria-pressed={key(b)===key(batch)}>
          <strong>{choice(b)}</strong><small title={b.result.output_dir}>{b.result.output_dir}</small>
        </button>)}
      </details>
      {batches.length>5&&<Select aria-label="全部可用下载批次" value={key(batch)} onChange={choose}
        options={batches.map(b=>({value:key(b),label:choice(b)}))}/>}
      <small className="workspace-path" title={directory}>{directory}</small>
      <Select aria-label="元素目录" value={group} onChange={g=>{setGroup(g);setPage(1);clearSelection();}}
        options={[{value:'',label:`全部元素目录（${rows.length}）`},...Array.from(new Set(rows.map(r=>r.group))).map(g=>({value:g,label:g}))]}/>
    </div>
    <div className="file-list">{filtered.slice((current-1)*50,current*50).map(row=><button key={row.group+'/'+row.name}
      title={row.group+'/'+row.name} className={'file-row '+(selected===row?'file-selected':'')} onClick={()=>open(row)}>
      <FileOutlined/><span>{row.group}/{row.name}</span><small>{formatBytes(row.size)}</small></button>)}
      {loading&&<div className="file-empty">正在读取下载文件…</div>}
      {!loading&&!error&&!filtered.length&&<div className="file-empty">此目录中没有 POSCAR 文件</div>}</div>
    {filtered.length>50&&<Pagination size="small" simple current={current} pageSize={50} total={filtered.length}
      showSizeChanger={false} onChange={p=>{setPage(p);clearSelection();}}/>}
    {selected&&<Space wrap style={{padding:'6px 12px'}}><Button size="small" type="primary" onClick={()=>onCreate(source(selected))}>新建材料工作空间</Button>
      <Button size="small" onClick={()=>{setName(selected.name);setEdit('rename');}}>重命名</Button>
      <Button size="small" danger onClick={()=>setEdit('delete')}>删除</Button></Space>}
    {error&&!edit&&<Alert type="error" message={error}/>}
    <Modal open={!!edit} title={edit==='rename'?'重命名 POSCAR':'删除所选 POSCAR？'} okText={edit==='rename'?'保存名称':'确认删除'}
      confirmLoading={saving} okButtonProps={{danger:edit==='delete',disabled:edit==='rename'&&(!name.trim()||name===selected?.name)}}
      onOk={change} onCancel={()=>{if(!saving)setEdit(null);}}>
      <p style={{overflowWrap:'anywhere'}}>{directory}/{selected?.group}/{selected?.name}</p>
      {edit==='rename'&&<Input aria-label="新文件名" value={name} onChange={e=>setName(e.target.value)}/>}
      <p>{edit==='rename'?'请保留 POSCAR 前缀，方便后续导入和汇总。':'将从下载库中删除此文件。'} 已按旧路径登记的引用需要重新选择。</p>
      {error&&<Alert type="error" message={error}/>}
    </Modal>
  </section>;
}
