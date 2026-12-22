import {useEffect, useRef, useState} from 'react';
import type {ReactNode} from 'react';
import {Alert, Button, Empty, Input, Modal, Radio, Select, Space, Spin, Typography} from 'antd';
import {FileOutlined, FolderOpenOutlined, FolderOutlined, ReloadOutlined} from '@ant-design/icons';
import {cachedDirectory, readDirectory} from './directoryCache';
import {api} from './api';

export const bulkStructureOperations = new Set(['bulk_analyze', 'bulk_scan']);
export const isBulkStructure = (name: string) => /^(POSCAR|CONTCAR)/i.test(name) || /\.(cif|vasp)$/i.test(name);
export const isSurfaceStructure = (name: string) => /^(POSCAR|CONTCAR)|\.vasp$/i.test(name);
export const bulkPathKey = (path: string) => path.replace(/\\/g, '/').replace(/\/$/, '');
export function bulkSourceKey(path: string, root: string) {
  const value = bulkPathKey(path);
  const absolute = /^(\/|[A-Za-z]:\/)/.test(value) ? value : bulkPathKey(root)+'/'+value;
  return /^(\/\/|[A-Za-z]:\/)/.test(absolute) ? absolute.toLowerCase() : absolute;
}

type Root = {id: string; label: string; path: string};
type Entry = {name: string; path: string; absolute: string; directory: boolean};
type Listing = {path: string; relative: string; entries: Entry[]; total: number; next_offset: number};
type Page = {source: string; sources: Root[]; listing_error?: string} & Partial<Listing>;
type PickerMode = 'structure'|'directory'|'scan';
export type BulkSourceKind = 'file'|'directory';

function scanRoots(roots: Root[]) {
  return roots.filter(item=>item.id==='scans'||item.id==='project'||item.id.startsWith('reference-'));
}

function absoluteDirectory(path: string, base=''): string {
  const value=path.trim().replace(/\\/g,'/');
  const prefix=value.match(/^(?:[A-Za-z]:)?\//)?.[0];
  if(!prefix)return base&&value?absoluteDirectory(base+'/'+value):'';
  const parts: string[]=[];
  for(const part of value.slice(prefix.length).split('/')){
    if(part==='..')parts.pop();
    else if(part&&part!=='.')parts.push(part);
  }
  return prefix+parts.join('/');
}

function scanLocation(path: string, roots: Root[]) {
  const key=(value: string)=>/^[A-Za-z]:\//.test(value)?value.toLowerCase():value;
  const target=key(path);
  const matching=roots.map(item=>({item,base:key(absoluteDirectory(item.path))}))
    .filter(({base})=>base&&(target===base||target.startsWith(base.endsWith('/')?base:base+'/')))
    .sort((a,b)=>b.base.length-a.base.length)[0];
  return matching?{source:matching.item.id,path}:undefined;
}

function parentDirectory(path:string) {
  const prefix=path.match(/^(?:[A-Za-z]:)?\//)?.[0];
  return prefix&&path!==prefix?path.slice(0,Math.max(prefix.length,path.lastIndexOf('/'))):'';
}

export default function BulkSources({projectId, latestDownload, kind, source, sourceKind, scan, onSource,
  onSourceKind, onScan, onPreview, scanRequired, children, variant='bulk', fileOnly=false, initialDirectory}: {
  projectId: string; latestDownload?: string; kind: 'structure'|'scan'; source: string; sourceKind: BulkSourceKind;
  scan: string; onSource: (path: string, kind: BulkSourceKind, location?: string) => void; onSourceKind: (kind: BulkSourceKind) => void;
  onPreview: (path: string, location: string) => void;
  onScan: (path: string) => void; scanRequired: boolean; children?: ReactNode;
  variant?:'bulk'|'surface'; fileOnly?:boolean; initialDirectory?:{source:string;path:string};
}) {
  const [roots, setRoots] = useState<Root[]>([]);
  const [mode, setMode] = useState<PickerMode|null>(null);
  const [root, setRoot] = useState('project');
  const [listing, setListing] = useState<Listing>();
  const [offset, setOffset] = useState(0);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState('');
  const [filter, setFilter] = useState('');
  const [typedPath, setTypedPath] = useState('');
  const [pathIssue, setPathIssue] = useState('');
  const request = useRef(0);
  const location = useRef({root:'project',path:'.',offset:0,recent:''});
  const base = `/projects/${projectId}`;
  const surface = variant==='surface';
  const choices = mode === 'scan' ? scanRoots(roots) : roots;

  useEffect(()=>{
    setFilter('');
  },[listing?.path,offset]);
  useEffect(()=>{
    if(kind==='scan')void readDirectory(directoryUrl('scans','.',0,'',true)).catch(()=>{});
  },[base,kind]);

  function directoryUrl(source: string, path='.', offset=0, recent='', scanScope=false) {
    const query = new URLSearchParams({source,path,offset:String(offset),include_sources:'true'});
    if (recent) query.set('recent',recent);
    if (scanScope) query.set('scan','true');
    return base+'/bulk-files?'+query;
  }

  async function browse(nextRoot: string, path='.', start=0, recent='', refresh=false, scanScope=mode==='scan') {
    const id = ++request.current, url = directoryUrl(nextRoot,path,start,recent,scanScope);
    location.current = {root:nextRoot,path,offset:start,recent};
    setRoot(nextRoot);
    setError('');
    setPathIssue('');
    setLoading(true);
    function show(result: Page) {
      setRoot(result.source);
      setRoots(result.sources);
      setOffset(start);
      setError(result.listing_error || '');
      setListing(result.listing_error ? undefined : result as Listing);
    }
    const cached = cachedDirectory<Page>(url);
    if (cached) show(cached);
    else setListing(undefined);
    try {
      const page = await readDirectory<Page>(url,refresh);
      if (id===request.current) show(page);
    } catch (problem) {
      if (id===request.current) setError(String(problem));
    } finally {
      if (id===request.current) setLoading(false);
    }
  }

  function startAt(nextMode: PickerMode) {
    if(surface&&initialDirectory)return {root:initialDirectory.source,path:initialDirectory.path,recent:''};
    if(nextMode==='scan')return {root:'scans',path:'.',recent:''};
    if(nextMode==='directory')return {root:'project',path:'.',recent:''};
    return {root:latestDownload?'mp':'project',path:'.',recent:latestDownload||''};
  }
  function prefetch(nextMode: PickerMode) {
    const start = startAt(nextMode);
    void readDirectory(directoryUrl(start.root,start.path,0,start.recent,nextMode==='scan')).catch(()=>{});
  }
  function open(nextMode: PickerMode) {
    const start = startAt(nextMode);
    setMode(nextMode);
    setFilter('');
    setTypedPath('');
    const scanScope=nextMode==='scan';
    if(scanScope&&scan){
      const available=cachedDirectory<Page>(directoryUrl('scans','.',0,'',true))?.sources||roots;
      const saved=scanLocation(scan,scanRoots(available));
      if(saved){void browse(saved.source,saved.path,0,'',false,true);return;}
    }
    void browse(start.root,start.path,0,start.recent,false,scanScope);
  }
  function close() {++request.current;setLoading(false);setMode(null);}
  function selectFile(path: string) {
    if(mode==='directory')onPreview(path,root);
    else onSource(path,'file',root);
    close();
  }
  const entries = listing?.entries.filter(item=>item.directory||(mode!=='scan'&&(!surface||isSurfaceStructure(item.name))))
    .filter(item=>item.directory||item.name.toLowerCase().includes(filter.trim().toLowerCase())) || [];
  const pickDirectory=mode==='scan'||mode==='directory';
  const selected=kind==='structure'?source:scan;
  const fileInput=sourceKind==='file';
  const picker:PickerMode=kind==='scan'?'scan':fileInput?'structure':'directory';
  const fileLabel=surface?'选择 POSCAR / CONTCAR':'选择体相 POSCAR';
  const pickerLabel=kind==='scan'?'选择计算目录':fileInput?fileLabel:'选择批量目录';
  const sourcePath=choices.find(item=>item.id===root)?.path||'';
  const visiblePath=mode==='scan'
    ?listing?.path||absoluteDirectory(location.current.path,sourcePath)
    :listing?.path||sourcePath;
  const upperScan=mode==='scan'?scanLocation(parentDirectory(visiblePath),choices):undefined;
  async function locateTypedPath() {
    const projectPath=choices.find(item=>item.id==='project')?.path;
    const home=choices.find(item=>item.id==='archive')?.path.replace(/\/surfacekit_data\/opt_bulk\/?$/,'')||'';
    const expand=(path:string)=>surface&&home&&/^~(?:\/|$)/.test(path)?home+path.slice(1):path;
    const allowed=surface?choices.map(item=>({...item,path:expand(item.path)})):choices;
    const target=scanLocation(absoluteDirectory(expand(typedPath.trim()),projectPath),allowed);
    if(!target){
      setPathIssue(surface?'请输入来源列表范围内的服务器路径，或相对于当前项目的路径。':
        '请输入当前项目、同一服务器上已连接的项目，或附加参考目录中的路径。');
      return;
    }
    if(surface&&mode==='structure'&&isSurfaceStructure(target.path.split('/').at(-1)||'')){
      const id=++request.current;
      setLoading(true);setPathIssue('');
      try{
        const result=await api(base+'/surface-input-path?'+new URLSearchParams(target));
        if(id===request.current){onSource(result.path,'file',target.source);close();}
      }catch(e){if(id===request.current)setPathIssue(e instanceof Error?e.message:String(e));}
      finally{if(id===request.current)setLoading(false);}
      return;
    }
    void browse(target.source,target.path);
  }
  return <div className="bulk-source-controls">
    <h3>{kind==='structure'?'输入结构':'扫描目录'}</h3>
    {kind==='structure'&&<>
      {!fileOnly&&<Radio.Group aria-label="结构来源方式" value={sourceKind} onChange={event=>onSourceKind(event.target.value)}
        options={[{value:'file',label:surface?'单个结构文件':'单个 POSCAR'},{value:'directory',label:'批量目录'}]}/>}
      <p className="bulk-source-hint">{fileInput?(surface?'可直接点击左侧的 POSCAR 或 CONTCAR，也可浏览服务器或输入路径。':
        '选择服务器上的 POSCAR，也可直接点击左侧文件。'):'选择服务器上的目录，再设置 POSCAR 扫描范围。'}</p>
    </>}
    <div className="bulk-selected-path">
      {selected?<><span>{kind==='scan'?'当前扫描目录':fileInput?'已选文件':'已选目录'}</span>
        <Typography.Paragraph copyable={{text:selected}} className="bulk-source-path">{selected}</Typography.Paragraph>
      </>:<span>{kind==='structure'?(fileInput?'尚未选择文件。':'尚未选择目录。'):scanRequired?'请选择当前结构的扫描目录。':'使用项目默认体相计算目录。'}</span>}
    </div>
    <Space wrap>
      <Button icon={picker==='structure'?<FileOutlined/>:<FolderOpenOutlined/>}
        onPointerEnter={()=>prefetch(picker)} onClick={()=>open(picker)}>{pickerLabel}</Button>
      {selected&&<Button type="text" onClick={()=>kind==='structure'?onSource('',sourceKind):onScan('')}>
        {kind==='structure'&&fileInput?'清除文件':'清除目录'}
      </Button>}
    </Space>
    {children}
    <Modal title={mode==='scan'?'选择体相扫描目录':mode==='directory'?'选择 POSCAR 批量目录':fileLabel} width={660}
      open={mode!==null} onCancel={close}
      footer={pickDirectory?<Space><Button onClick={close}>取消</Button>
        <Button type="primary" disabled={!listing||loading||!!pathIssue} onClick={()=>{
          if(!listing)return;
          if(mode==='scan')onScan(listing.path);
          else onSource(listing.path,'directory');
          close();
        }}>{mode==='scan'?'使用此扫描目录':'使用此批量目录'}</Button></Space>:null}>
      <Space.Compact block>
        <Select aria-label={surface?'服务器来源目录':'体相来源目录'} value={choices.some(item=>item.id===root)?root:undefined}
          options={choices.map(item=>({label:mode==='scan'&&item.id.startsWith('reference-')?
            item.label+' · '+item.path:item.label,value:item.id}))} disabled={!choices.length}
          onChange={id=>void browse(id)} style={{width:'100%'}}/>
        <Button aria-label="刷新体相目录" icon={<ReloadOutlined/>} onClick={()=>{
          const current=location.current;
          void browse(current.root,current.path,current.offset,current.recent,true);
        }}/>
      </Space.Compact>
      {(mode==='scan'||surface)&&<div className="bulk-scan-locate">
        <label htmlFor="bulk-scan-path">通过路径定位</label>
        <Space.Compact block>
          <Input id="bulk-scan-path" value={typedPath} allowClear status={pathIssue?'error':undefined}
            placeholder={surface&&mode==='structure'?'服务器文件或目录路径，也可相对于项目输入':'服务器绝对路径，或相对于当前项目的路径'} onChange={event=>{setTypedPath(event.target.value);setPathIssue('');}}
            onPressEnter={locateTypedPath}/>
          <Button disabled={!typedPath.trim()||!choices.length||loading} onClick={locateTypedPath}>{surface?'定位':'打开目录'}</Button>
        </Space.Compact>
        {pathIssue&&<Alert type="warning" showIcon message={pathIssue}/>}
      </div>}
      <Typography.Paragraph className="bulk-source-path" copyable={!!visiblePath}>
        {visiblePath}
      </Typography.Paragraph>
      {mode==='scan'&&<Button size="small" disabled={!upperScan||loading}
        onClick={()=>{if(upperScan)void browse(upperScan.source,upperScan.path);}}>上一级</Button>}
      {error&&<Alert type="warning" showIcon message={error} description={mode==='scan'?
        '可以返回上一级、切换来源，或输入其他路径。':'可从下拉列表切换其他来源。'}/>}
      {loading&&!listing&&<div className="file-empty"><Spin size="small"/> 正在读取目录…</div>}
      {listing&&<>
        <Space wrap>
          {mode!=='scan'&&<Button size="small" disabled={listing.relative==='.'}
            onClick={()=>void browse(root,bulkPathKey(listing.relative).split('/').slice(0,-1).join('/')||'.')}>上一级</Button>}
          {mode==='structure'&&<Input size="small" allowClear aria-label="筛选本页 POSCAR"
            placeholder="筛选本页 POSCAR" value={filter} onChange={event=>setFilter(event.target.value)}/>}
        </Space>
        <div className="bulk-source-entries" role="list" aria-label="体相文件与目录">
          {entries.map(item=><div role="listitem" key={item.path}>
            <button className={'file-row '+(item.absolute===source?'file-selected':'')} title={item.absolute}
              onClick={()=>item.directory?void browse(root,mode==='scan'?item.absolute:item.path):selectFile(item.absolute)}>
              {item.directory?<FolderOutlined className="folder-icon"/>:<FileOutlined/>}<span>{item.name}</span>
              {!item.directory&&<small>{mode==='directory'?'查看结构':'选用并查看'}</small>}
            </button>
          </div>)}
          {!entries.length&&<Empty image={Empty.PRESENTED_IMAGE_SIMPLE}
            description={mode==='scan'?'本页没有子目录':'本页没有匹配的 POSCAR 或子目录'}/>}
        </div>
        {(offset>0 || listing.next_offset<listing.total)&&<Space>
          <Button size="small" disabled={offset===0} onClick={()=>void browse(root,mode==='scan'?listing.path:listing.relative,Math.max(0,offset-150))}>上一页</Button>
          <Button size="small" disabled={listing.next_offset>=listing.total}
            onClick={()=>void browse(root,mode==='scan'?listing.path:listing.relative,listing.next_offset)}>下一页</Button>
        </Space>}
      </>}
    </Modal>
  </div>;
}
