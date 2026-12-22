import {useEffect, useState} from 'react';
import {Alert, App, AutoComplete, Button, Form, Input, InputNumber, Modal, Select, Space, Tag} from 'antd';
import {FolderOpenOutlined} from '@ant-design/icons';
import {api} from './api';

export const mpQueryDefaults = {elements:'Cu P O', energy_max:0.2, num_sites_max:200, query_mode:'combinations'};
const descriptions: Record<string,string> = {
  mp_plan:'预览精确化学体系和筛选条件，计划保存在项目 inputs 中。',
  mp_download:'使用当前项目单独设置的密钥，从 Materials Project 下载匹配的结构及其 POSCAR。',
  mp_import:'递归查找来源目录内的 POSCAR*，并将结构登记到当前项目。',
  mp_summary:'递归统计所选目录的 POSCAR*，结果写入项目 analysis 目录。',
  mp_library:'查看结构库路径、下载目录及已有 POSCAR 数量。',
};

export function MPKeyEditor({projectId}: {projectId?:string}) {
  const {message, modal} = App.useApp();
  const [key,setKey] = useState('');
  const [saving,setSaving] = useState(false);
  const [configured,setConfigured] = useState<boolean | null>(null);
  const [error,setError] = useState('');
  const scope = projectId === 'offline' ? '本机工作区' : '当前项目';
  const endpoint = `/projects/${projectId}/mp-key`;
  useEffect(()=>{
    if (!projectId) return;
    let active=true;
    api(endpoint).then(status=>{if(active)setConfigured(status.configured);})
      .catch(err=>{if(active)setError(err.message);});
    return ()=>{active=false;};
  },[endpoint,projectId]);
  async function save() {
    if (!key.trim() || !projectId || configured === null) return;
    setSaving(true);
    try {
      const status = await api(endpoint, {api_key:key.trim()});
      setConfigured(status.configured);
      setKey(''); message.success('已保存' + scope + '的 MP 密钥');
    } catch (err) {message.error(String(err));}
    finally {setSaving(false);}
  }
  function clear() {
    modal.confirm({title:'移除' + scope + '的 MP 密钥？', content:'下次下载前需要重新设置。', okText:'移除', cancelText:'取消',
      onOk: async()=>{
        setSaving(true);
        try {await api(endpoint+'/clear', {}); setKey(''); setConfigured(false); message.success('已移除' + scope + '的 MP 密钥');}
        catch(err) {message.error(String(err));}
        finally {setSaving(false);}
      }});
  }
  return <Form.Item label="Materials Project API 密钥" extra={projectId === 'offline' ? '本机材料库和结构工作台共用。密钥保存在本机系统账号的私有设置中，与服务器项目分开。' : '每个项目由使用者单独设置。密钥保存在项目所在机器的系统账号私有设置中，与项目配置和发布包分开。'}>
    <div style={{marginBottom:8}}>{projectId && <Tag color={configured ? 'green' : 'default'}>
      {configured===null ? (error?'状态不可用':'正在检查…') : scope + (configured?'已设置':'未设置')}</Tag>}
      {configured && <Button size="small" type="link" danger disabled={saving} onClick={clear}>移除密钥</Button>}
    </div>
    {error && <Alert type="error" message={error} style={{marginBottom:8}}/>}
    <Space.Compact block><Input.Password aria-label="Materials Project API 密钥" value={key}
      autoComplete="new-password" placeholder={configured?'输入新密钥以替换':'粘贴自己的 MP API Key'} disabled={!projectId || saving || configured===null}
      onChange={e=>setKey(e.target.value)} onPressEnter={e=>{e.preventDefault();void save();}}/>
      <Button disabled={!key.trim() || !projectId || configured===null} loading={saving} onClick={save}>保存密钥</Button>
    </Space.Compact>
  </Form.Item>;
}

type Source = {path:string;label:string};
type Listing = {path:string;relative:string;entries:SourceEntry[];total:number;next_offset:number};
type SourceEntry = {path:string;name:string};
function SourceDirectory({projectId,value,onChange,summary}:{
  projectId?:string;value?:string;onChange?:(path?:string)=>void;summary:boolean;
}) {
  const [sources,setSources] = useState<Source[]>([]);
  const [open,setOpen] = useState(false), [source,setSource] = useState(0);
  const [listing,setListing] = useState<Listing>(), [offset,setOffset] = useState(0);
  const [busy,setBusy] = useState(false), [error,setError] = useState('');
  const form = Form.useFormInstance();
  const base = `/projects/${projectId}`;
  const automatic = '自动：最近下载目录；无下载记录时使用' + (summary?'项目输入目录':'MP 下载库');
  useEffect(()=>{
    let active=true;
    if (projectId) api(base+'/mp-sources').then(result=>{
      if (!active) return;
      setSources(result.sources);
      if (summary && result.summary_default && !form.getFieldValue('source_dir') && !form.isFieldTouched('source_dir'))
        form.setFieldValue('source_dir', result.summary_default);
    })
      .catch(err=>{if(active)setError(err.message);});
    return ()=>{active=false;};
  },[base,projectId,summary,form]);
  async function browse(index:number,path='.',start=0) {
    setBusy(true);setError('');setSource(index);
    try {
      const result = await api(base+'/mp-directories?'+new URLSearchParams({source:String(index),path,offset:String(start)}));
      setListing(result);setOffset(start);
    } catch(err) {setListing(undefined);setError(String(err));}
    finally {setBusy(false);}
  }
  const options = sources.filter((s,i)=>sources.findIndex(x=>x.path===s.path)===i)
    .map(s=>({label:s.label+' · '+s.path,value:s.path}));
  return <>
    {!value && <div>{automatic}</div>}
    <AutoComplete style={{width:'100%'}} aria-label="来源目录" allowClear value={value || ''}
      placeholder="选择常用目录或输入路径" options={options} onChange={v=>onChange?.(v || undefined)}/>
    <Button icon={<FolderOpenOutlined/>} disabled={!sources.length}
      onClick={()=>{setOpen(true);void browse(Math.max(0,sources.findIndex(s=>s.path===value)));}}>浏览目录</Button>
    {error && !open && <Alert type="warning" message={error}/>}
    <Modal title="选择 MP 结构来源目录" open={open} onCancel={()=>!busy&&setOpen(false)} okText="使用此目录"
      okButtonProps={{disabled:busy || !listing}} onOk={()=>{onChange?.(listing?.path);setOpen(false);}}>
      <Select aria-label="浏览起点" style={{width:'100%'}} disabled={busy} value={source}
        options={sources.map((s,i)=>({label:s.label+' · '+s.path,value:i}))} onChange={i=>void browse(i)}/>
      {error && <Alert type="warning" message={error}/>}
      {listing && <>
        <p style={{overflowWrap:'anywhere'}}>{listing.path}</p>
        <Button disabled={busy || listing.relative==='.'} onClick={()=>void browse(source,listing.relative.split(/[\\/]/).slice(0,-1).join('/')||'.')}>上一级</Button>
        <div style={{maxHeight:260,overflowY:'auto'}}>{listing.entries.map(e=><div key={e.path}>
          <Button type="link" disabled={busy} onClick={()=>void browse(source,e.path)}>{e.name}</Button></div>)}</div>
        {offset>0 && <Button disabled={busy} onClick={()=>void browse(source,listing.relative,Math.max(0,offset-150))}>上一页</Button>}
        {listing.next_offset<listing.total && listing.entries.length===listing.next_offset-offset &&
          <Button disabled={busy} onClick={()=>void browse(source,listing.relative,listing.next_offset)}>下一页</Button>}
      </>}
    </Modal>
  </>;
}

export function MPParameters({operation,projectId}:{operation:string;projectId?:string}) {
  return <>
    <div className="operation-description">{descriptions[operation]}</div>
    {operation==='mp_status' && <MPKeyEditor key={projectId} projectId={projectId}/>}
    {['mp_plan','mp_download'].includes(operation) && <>
      <Form.Item name="elements" label="目标元素" extra="元素符号用空格或逗号分隔，例如 Au Te。"
        rules={[{required:true,whitespace:true,message:'请填写元素符号'}]}>
        <Input/>
      </Form.Item>
      <Form.Item name="energy_max" label="凸包上方能量上限（eV/atom）" extra="范围 0–0.5，取 0 仅选择凸包上的结构。"
        rules={[{required:true,type:'number',min:0,max:0.5,message:'请输入 0 到 0.5 之间的数值'}]}>
        <InputNumber min={0} max={0.5} step={0.01} style={{width:'100%'}}/>
      </Form.Item>
      <Form.Item name="num_sites_max" label="晶胞原子数上限" extra="1–200 的整数。调小可排除较大的晶胞。"
        rules={[{required:true,type:'integer',min:1,max:200,message:'请输入 1 到 200 之间的整数'}]}>
        <InputNumber min={1} max={200} step={1} style={{width:'100%'}}/>
      </Form.Item>
      <Form.Item name="query_mode" label="查询模式" extra="例如输入 Au Te，组合查询包含 Au、Te、Au–Te；完整体系仅查询 Au–Te。">
        <Select options={[{value:'combinations',label:'所有非空元素组合'},{value:'full-system',label:'仅完整元素体系'}]}/>
      </Form.Item>
      {operation==='mp_download' && <Form.Item name="output_name" label="输出子目录（可选）"
        extra="填写 MP 下载库下的相对子目录。留空时按元素、查询模式和筛选条件自动命名。"
        rules={[{pattern:/^(?![\\/]|[A-Za-z]:|~)(?!.*(?:^|[\\/])\.\.(?:[\\/]|$)).+$/,message:'请输入库内的相对子目录名'}]}>
        <Input placeholder="例如 Au-Te-study"/></Form.Item>}
    </>}
    {['mp_summary','mp_import'].includes(operation) && <Form.Item name="source_dir" label="来源目录"
      extra="可输入路径、选择常用目录或浏览子目录。清空后恢复自动选择。">
      <SourceDirectory key={projectId} projectId={projectId} summary={operation==='mp_summary'}/>
    </Form.Item>}
    {operation==='mp_import' && <>
      <Form.Item noStyle shouldUpdate={(previous,next)=>previous.poscar_files!==next.poscar_files}>
        {({getFieldValue,setFieldValue})=>getFieldValue('poscar_files')?.length
          ?<Alert type="info" message={`操作卡指定了 ${getFieldValue('poscar_files').length} 个文件`}
            action={<Button onClick={()=>setFieldValue('poscar_files',undefined)}>改为按目录导入</Button>}/>:null}
      </Form.Item>
      <Form.Item name="mode" label="导入方式" extra="复制会写入 inputs/bulk/from_mp；引用仅登记源文件路径。">
        <Select options={[{label:'复制文件',value:'copy'},{label:'引用源文件',value:'reference'}]}/>
      </Form.Item>
      <Form.Item name="limit" label="最多导入文件数（可选）" extra="填写正整数，留空导入全部匹配文件。"
        rules={[{type:'integer',min:1,message:'请输入正整数或留空'}]}><InputNumber min={1} style={{width:'100%'}}/></Form.Item>
    </>}
  </>;
}
