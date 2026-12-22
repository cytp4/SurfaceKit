import {AutoComplete,Collapse,Form,Input,InputNumber,Select,Switch} from 'antd';
import type {FormInstance} from 'antd';
import BulkSources,{type BulkSourceKind} from './BulkSources';
import type {BulkDirectoryMode} from './BulkParameters';
import {useResourceConfig} from './LSFResourceFields';
import SurfaceSupercellFields from './SurfaceSupercellFields';
import './bulk-parameters.css';

const directoryModes = [
  {value:'auto',label:'自动：优先直属 POSCAR'},
  {value:'single',label:'仅直属 POSCAR'},
  {value:'all',label:'递归查找全部 POSCAR*'},
];
const directoryHelp:Record<BulkDirectoryMode,string>={
  auto:'目录中有名为 POSCAR 的文件时只分析它，否则递归查找 POSCAR*。',
  single:'只分析当前目录下名为 POSCAR 的文件。',
  all:'分析当前目录及子目录中的 POSCAR*。要分析某个 CONTCAR，可切换到单文件。',
};

function NumberField({name,label,help,min,step=1,unit,optional=false,placeholder}:{
  name:string;label:string;help:string;min:number;step?:number;unit?:string;optional?:boolean;placeholder?:string;
}) {
  return <Form.Item name={name} label={label} extra={help} rules={[{required:!optional,message:'请输入'+label},
    {type:step===1?'integer':'number',min,message:`请输入不小于 ${min} 的${step===1?'整数':'数值'}`}]}>
    <InputNumber min={min} step={step} addonAfter={unit} placeholder={placeholder}/>
  </Form.Item>;
}

function Flag({name,label,help,disabled}:{name:string;label:string;help:string;disabled?:boolean}) {
  return <Form.Item name={name} label={label} valuePropName="checked" extra={help}><Switch disabled={disabled}/></Form.Item>;
}

function AllOrList({value='all',onChange,all,placeholder}:{value?:string;onChange?:(value:string)=>void;all:string;placeholder:string}) {
  return <div className="bulk-parameters">
    <Select aria-label={all+'或指定'} value={value==='all'?'all':'selected'}
      onChange={mode=>onChange?.(mode==='all'?'all':'')}
      options={[{value:'all',label:all},{value:'selected',label:'手动指定'}]}/>
    {value!=='all'&&<Input aria-label={placeholder} placeholder={placeholder} value={value}
      onChange={event=>onChange?.(event.target.value)}/>}
  </div>;
}

function MillerSelection({value='typical',onChange}:{value?:string;onChange?:(value:string)=>void}) {
  const mode=value==='typical'||value==='all'?value:'manual';
  return <div className="bulk-parameters">
    <Select aria-label="Miller 晶面选择" value={mode} onChange={choice=>onChange?.(choice==='manual'?'':choice)}
      options={[{value:'typical',label:'常见不等价晶面（推荐）'},{value:'manual',label:'手动指定 Miller 指数'},
        {value:'all',label:'按指数上限扩展搜索'}]}/>
    {mode==='manual'&&<Input aria-label="手动 Miller 指数" placeholder="例如 111 100 或 (1,1,1) (-1,0,2)"
      value={value} onChange={event=>onChange?.(event.target.value)}/>}
  </div>;
}

type Props={operation:string;form:FormInstance;projectId?:string;source:string;sourceKind:BulkSourceKind;directoryMode:BulkDirectoryMode;
  initialDirectory:{source:string;path:string};onSource:(path:string,kind:BulkSourceKind,location?:string)=>void;
  onSourceKind:(kind:BulkSourceKind)=>void;onDirectoryMode:(mode:BulkDirectoryMode)=>void;
  onPreview:(path:string,location:string)=>void};

export default function SurfaceParameters({operation,form,projectId,source,sourceKind,directoryMode,
  initialDirectory,onSource,onSourceKind,onDirectoryMode,onPreview}:Props){
  const generate=operation==='surface_generate';
  const config=useResourceConfig(generate?projectId:undefined);
  const surfaces=Form.useWatch('surfaces',form)||'typical';
  const queues=config?.groups['scheduler.queues']||[];
  const configQueue=config?.groups.scheduler?.find(row=>row.key==='default_queue')?.value;
  return <div className="bulk-parameters">
    <div className="operation-description">{generate?'从体相晶胞切出指定晶面，生成 slab 和所选的 VASP 输入文件。':
      '检查输入结构和体相对称性，比较用于切面的标准原胞与惯用晶胞。'}</div>
    {projectId&&<BulkSources projectId={projectId} variant="surface" kind="structure" fileOnly={generate}
      source={source} sourceKind={sourceKind} scan="" initialDirectory={initialDirectory}
      onSource={onSource} onSourceKind={onSourceKind} onPreview={onPreview} onScan={()=>{}} scanRequired={false}>
      {sourceKind==='directory'&&<Form.Item label="目录扫描方式" htmlFor="surface-directory-mode" extra={directoryHelp[directoryMode]}>
        <Select id="surface-directory-mode" value={directoryMode} options={directoryModes} onChange={onDirectoryMode}/>
      </Form.Item>}
    </BulkSources>}
    <NumberField name="symprec" label="对称容差" min={.000001} step={.001} unit="Å"
      help="识别等价原子位置时的距离容差。默认 0.01 Å。"/>
    {!generate&&<>
      <Form.Item name="max_miller" label="预览米勒指数上限" extra="按标准惯用晶胞枚举不等价晶面。默认覆盖 |h|、|k|、|l| ≤ 2。">
        <Select options={[1,2,3].map(value=>({value,label:String(value)}))}/>
      </Form.Item>
      <Form.Item name="preview_layers" label="预览目标层数" extra="只用于查看晶面。默认 4 层；部分终止会显示相邻可用层数。"
        rules={[{type:'integer',min:3,max:8,message:'请输入 3–8 层'}]}><InputNumber min={3} max={8} addonAfter="层"/></Form.Item>
    </>}
    {generate&&<>
      <h3>晶面与厚度</h3>
      <Form.Item name="surfaces" label="晶面" extra="按标准惯用晶胞标记 Miller 指数。推荐模式依晶系选常见取向，再按结构的实际点群去重。立方 Cu 默认选 (111)、(100)、(110)。"
        rules={[{required:true,whitespace:true,message:'请选择晶面模式或输入 Miller 指数'}]}>
        <MillerSelection/>
      </Form.Item>
      {surfaces==='all'&&<NumberField name="max_miller" label="最大米勒指数" min={1}
        help="每个指数绝对值的上限。高指数面的部分终止可能只支持特定层数。"/>}
      <Form.Item name="layers" label="原子层数" extra="可输入单个整数 6、列表 4 6 8，或连续范围 4-8。不同层数各生成一套。"
        rules={[{required:true,whitespace:true,message:'请输入层数'}]}><Input placeholder="6"/></Form.Item>
      <Form.Item name="terminations" label="表面终止" extra="每个晶面可能有不同切割位置。可保留全部，或输入用于每个所选晶面的终止编号，如 1 2。"
        rules={[{required:true,whitespace:true,message:'请指定终止编号或选择全部'}]}>
        <AllOrList all="所有可用终止" placeholder="例如 1 2"/>
      </Form.Item>
      <h3>更多参数</h3>
      <Collapse ghost items={[
        {key:'geometry',label:'切面晶胞、超胞与固定层',forceRender:true,children:<>
          <Form.Item name="slab_generation_cell" label="切面基准晶胞" extra="默认用标准原胞切割。也可保留输入晶胞或使用标准惯用晶胞；晶面指数仍按惯用晶胞输入。">
            <Select options={[{value:'primitive',label:'标准原胞'},{value:'input',label:'输入晶胞'},
              {value:'conventional',label:'标准惯用晶胞'}]}/>
          </Form.Item>
          <SurfaceSupercellFields/>
          <NumberField name="fixed_bottom_layers" label="固定底部原子层数" min={0} help="从 slab 最底层向上计数。0 表示释放所有原子。"/>
        </>},
        {key:'vasp',label:'VASP 文件与作业设置',forceRender:true,children:<>
          <NumberField name="kspacing" label="K 点间距" min={.000001} step={.01} unit="Å⁻¹" optional
            placeholder="沿用 surface_relax 配置" help="留空使用表面弛豫模板或项目设置。数值越小，K 网格越密；真空方向保持 1 点。"/>
          <Flag name="prepare_potcar" label="组装 POTCAR" help="开启后从项目赝势库组装。结构预览或检查时可关闭。"/>
          <Flag name="prepare_lsf" label="生成 LSF 脚本" help="为新算例生成提交脚本。队列和节点资源默认沿用项目设置。"/>
          <Form.Item name="queue" label="LSF 队列" extra="可选配置中的队列，也可输入名称。留空使用项目默认队列。">
            <AutoComplete options={queues.map(({key})=>({value:key}))} allowClear placeholder={String(configQueue||'沿用项目配置')}/>
          </Form.Item>
          <p>生成后，可在「slab 生成结果」中检查并勾选需要提交的算例，再设置队列和计算资源。</p>
        </>},
        {key:'output',label:'输出目录与记录',forceRender:true,children:<>
          <Form.Item name="output_root" label="输出目录" extra="留空使用项目的 generated/surface，也可填写当前项目内的其他路径。">
            <Input placeholder="generated/surface"/>
          </Form.Item>
          <Flag name="skip_existing" label="沿用已有结构" help="核实 POSCAR 和来源记录后沿用结构。空目录或未完成的生成会重试。已有作业或计算输出的目录受到保护。"/>
          <Flag name="reset_summary" label="重建 slab 汇总表" help="重新生成算例时可重建 slab_summary.csv。若启用跳过已有算例，则保留已有汇总记录。"/>
          <Form.Item name="bulk_source_metadata" label="体相来源补充信息" extra="选填。用于在记录中附加来源或优化方法，格式为 JSON 对象。"
            rules={[{validator:async(_,value)=>{if(!value?.trim())return;
              try{const metadata=JSON.parse(value);if(metadata&&typeof metadata==='object'&&!Array.isArray(metadata))return;}catch{}
              throw new Error('请输入有效的 JSON 对象');}}]}>
            <Input.TextArea rows={2} placeholder={'例如 {"bulk_source_type":"optimized_bulk"}'}/>
          </Form.Item>
        </>},
      ]}/>
    </>}
  </div>;
}
