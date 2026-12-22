import {Button,Select,Space} from 'antd';
import {FolderOpenOutlined} from '@ant-design/icons';

export type RecentSurfaceSlab={value:string;label:string};

export function selectedRecentSlab(options:RecentSurfaceSlab[],source:string) {
  return options.find(item=>item.value===source.replaceAll('\\','/'));
}

export default function SurfaceSlabSources({source,recent,loading,onBrowse,onSelect}:{
  source:string;recent:RecentSurfaceSlab[];loading:boolean;onBrowse:()=>void;onSelect:(path:string)=>void;
}) {
  return <Space direction="vertical" size={8} style={{width:'100%'}}>
    <Button size="small" icon={<FolderOpenOutlined/>} onClick={onBrowse}>打开项目表面计算目录</Button>
    <Select size="small" aria-label="近期已收敛的表面（CONTCAR）" placeholder="近期已收敛的表面（CONTCAR）"
      style={{width:'100%'}} showSearch optionFilterProp="label" loading={loading}
      notFoundContent={loading?'正在读取收敛结果…':'当前项目暂无可选的收敛 CONTCAR'}
      value={selectedRecentSlab(recent,source)?.value}
      options={recent.map(item=>({...item,label:item.label+' · CONTCAR'}))} onChange={onSelect}/>
  </Space>;
}
