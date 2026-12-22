import {useMemo,useState} from 'react';
import {Button,Empty,Input,Pagination,Select} from 'antd';
import {FileOutlined,SearchOutlined} from '@ant-design/icons';

type StructureRecord = {
  poscar:string;formula:string;reduced_formula?:string;
  space_group_symbol?:string;space_group_number?:number|string;
};
const pageSizes=[6,12,24];

function options(values:string[]) {
  const counts=new Map<string,number>();
  for(const value of values)counts.set(value,(counts.get(value)||0)+1);
  return [...counts].sort(([a],[b])=>a.localeCompare(b))
    .map(([value,count])=>({value,label:`${value}（${count}）`}));
}

export default function BulkStructureList({records,activeIndex,onSelect}:{
  records:StructureRecord[];activeIndex:number;onSelect:(index:number)=>void;
}) {
  const [query,setQuery]=useState('');
  const [material,setMaterial]=useState<string>();
  const [directory,setDirectory]=useState<string>();
  const [page,setPage]=useState(1);
  const [pageSize,setPageSize]=useState(pageSizes[0]);
  const {rows,materials,directories,base}=useMemo(()=>{
    const paths=records.map(record=>record.poscar.replace(/\\/g,'/').split('/'));
    const firstDirectory=paths[0].slice(0,-1);
    const commonLength=firstDirectory.findIndex((part,i)=>paths.some(path=>i>=path.length-1||path[i]!==part));
    const base=firstDirectory.slice(0,commonLength<0?firstDirectory.length:commonLength).join('/');
    const rows=records.map((record,index)=>{
      const parts=paths[index];
      const parent=parts.slice(0,-1).join('/');
      const directory=base?parent.slice(base.length+1)||'.':parent||'.';
      const material=record.reduced_formula||record.formula;
      const spaceGroup=record.space_group_symbol==='unknown'?'未识别':record.space_group_symbol||'—';
      const spaceNumber=Number(record.space_group_number);
      return {index,material,directory,filename:parts.at(-1)!,path:record.poscar,spaceGroup,spaceNumber,
        searchText:[material,record.formula,record.poscar,parts.join('/'),spaceGroup,record.space_group_number].join(' ').toLowerCase()};
    });
    return {rows,materials:options(rows.map(row=>row.material)),directories:options(rows.map(row=>row.directory)),base};
  },[records]);
  const terms=query.toLowerCase().trim().split(/\s+/).filter(Boolean);
  const filtered=rows.filter(row=>(!material||row.material===material)&&(!directory||row.directory===directory)&&
    terms.every(term=>row.searchText.includes(term)));
  const filteredBy=!!(query||material||directory);
  function reset() {
    setQuery('');setMaterial(undefined);setDirectory(undefined);setPage(1);
  }
  return <section className="bulk-analysis-card bulk-poscar-list" aria-labelledby="bulk-poscar-heading">
    <div className="bulk-analysis-section-head">
      <h3 id="bulk-poscar-heading">POSCAR 列表</h3>
      <span className="bulk-poscar-total" role="status">
        {filteredBy?`匹配 ${filtered.length} / ${rows.length}`:`${rows.length} 条`}
      </span>
    </div>
    <div className="bulk-poscar-filters">
      <Input aria-label="搜索 POSCAR" placeholder="搜索材料、文件名或空间群" prefix={<SearchOutlined/>}
        allowClear value={query} onChange={event=>{setQuery(event.target.value);setPage(1);}}/>
      {(materials.length>1||directories.length>1)&&<div>
        {materials.length>1&&<Select aria-label="按材料筛选" placeholder="全部材料" value={material}
          allowClear showSearch optionFilterProp="label" options={materials}
          onChange={value=>{setMaterial(value);setPage(1);}}/>}
        {directories.length>1&&<Select aria-label="按文件夹筛选" placeholder="全部文件夹" value={directory}
          allowClear showSearch optionFilterProp="label" options={directories}
          onChange={value=>{setDirectory(value);setPage(1);}}/>}
      </div>}
      {base&&<div className="bulk-poscar-base" title={base}>目录基准　{base}</div>}
    </div>
    {filtered.length?<ul className="bulk-poscar-entries" aria-label="已分析的 POSCAR 文件">
      {filtered.slice((page-1)*pageSize,page*pageSize).map(row=><li key={row.index}>
        <button type="button" className="bulk-poscar-entry" title={row.path}
          aria-pressed={row.index===activeIndex} onClick={()=>onSelect(row.index)}>
          <FileOutlined aria-hidden/>
          <span className="bulk-poscar-entry-label">
            <span className="bulk-poscar-name"><b>{row.material}</b><span>{row.filename}</span></span>
            <span className="bulk-poscar-folder">{row.directory==='.'?'当前目录':row.directory}</span>
          </span>
          <span className="bulk-poscar-entry-meta">
            <small>#{row.index+1}</small><span>{row.spaceGroup}{row.spaceNumber>0?` · ${row.spaceNumber}`:''}</span>
          </span>
        </button>
      </li>)}
    </ul>:<Empty image={Empty.PRESENTED_IMAGE_SIMPLE} description="没有符合筛选条件的 POSCAR">
      <Button size="small" onClick={reset}>清除筛选</Button>
    </Empty>}
    {filtered.length>pageSizes[0]&&<Pagination size="small" align="end" total={filtered.length} current={page}
      pageSize={pageSize} pageSizeOptions={pageSizes} showSizeChanger showLessItems responsive
      onChange={(next,size)=>{setPage(size===pageSize?next:1);setPageSize(size);}}/>}
  </section>;
}
