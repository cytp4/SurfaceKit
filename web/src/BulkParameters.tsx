import {useEffect,useState} from 'react';
import {Button,Collapse,Form,Input,InputNumber,Select,Space,Switch} from 'antd';
import type {FormInstance} from 'antd';
import {CloseOutlined,PlusOutlined} from '@ant-design/icons';
import LSFResourceFields,{useResourceConfig} from './LSFResourceFields';
import BulkSources,{bulkStructureOperations} from './BulkSources';
import type {BulkSourceKind} from './BulkSources';
import './bulk-parameters.css';

export type BulkDirectoryMode = 'auto'|'single'|'all';
const sourceModes=[
  {value:'auto',label:'自动选择'},
  {value:'single',label:'仅直属 POSCAR'},
  {value:'all',label:'递归查找全部 POSCAR*'},
];
const sourceHints:Record<BulkDirectoryMode,string>={
  auto:'有直属 POSCAR 时只用该文件，否则向下查找所有 POSCAR*。',
  single:'只使用目录直属的 POSCAR。找不到时报告错误。',
  all:'检查当前目录和所有子目录中的 POSCAR* 文件。',
};
const cells=[
  {value:'preserve_input',label:'保留输入晶胞'},
  {value:'conventional',label:'标准惯用晶胞'},
  {value:'refined',label:'按对称性精修晶胞'},
  {value:'primitive',label:'标准原胞'},
];
const kpointModes=[
  {value:'project',label:'沿用项目计算配置'},
  {value:'fixed_kmesh_for_scan',label:'整组扫描共用网格'},
  {value:'per_structure_kspacing',label:'逐结构按间距生成'},
  {value:'manual_kmesh',label:'手动指定网格'},
];
const descriptions:Record<string,string>={
  bulk_analyze:'识别空间群，并对比输入晶胞、标准原胞和惯用晶胞。',
  bulk_scan:'按晶系与缩放倍数生成 VASP 晶格扫描算例。',
  bulk_eos:'读取已有扫描的能量，按扫描维度选择拟合方法。',
  bulk_optimize:'根据已完成的扫描生成拟合、加密和边界扩展点。',
  bulk_refine:'在已计算最低点附近按幅度与步长加密扫描。',
  bulk_export:'导出优化晶格、浏览参考库，并汇总选定目录的扫描记录。',
  bulk_summary:'汇总扫描进度、收敛状态和最低能量结果。',
};

function Numeric({name,label,help,min,step=1,optional=false,placeholder,unit,precision}:{
  name:string;label:string;help:string;min:number;step?:number;optional?:boolean;
  placeholder?:string;unit?:string;precision?:number;
}) {
  return <Form.Item name={name} label={label} extra={help}
    rules={[{required:!optional,message:'请输入'+label},{type:step===1?'integer':'number',min,message:'请输入不小于 '+min+' 的'+(step===1?'整数':'数值')}]}>
    <InputNumber min={min} step={step} precision={precision} placeholder={placeholder} addonAfter={unit}/>
  </Form.Item>;
}
function Toggle({name,label,help,disabled=false}:{name:string;label:string;help:string;disabled?:boolean}) {
  return <Form.Item name={name} label={label} extra={help} valuePropName="checked"><Switch disabled={disabled}/></Form.Item>;
}
function SymmetryTolerance() {
  return <Numeric name="symprec" label="对称容差" min={.000001} step={.001} precision={6} unit="Å"
    help="识别等价原子位置时使用的距离容差。默认 0.01 Å。"/>;
}
function MeshInput({value,onChange}:{value?:(number|null)[];onChange?:(value:(number|null)[])=>void}) {
  const mesh=value||[null,null,null];
  return <div className="bulk-numbers-grid">
    {['a*','b*','c*'].map((axis,index)=><InputNumber key={axis} aria-label={axis+' 方向 K 点数'}
      min={1} precision={0} addonBefore={axis} value={mesh[index]}
      onChange={number=>onChange?.(mesh.map((n,i)=>i===index?number:n))}/>)}
  </div>;
}
function ScaleInputs({form,defaultScales}:{form:FormInstance;defaultScales:number[]}) {
  return <Form.List name="scales" rules={[{validator:async(_,value)=>{
    if(!value?.length)throw new Error('至少保留一个缩放倍数');
  }}]}>
    {(fields,{add,remove},{errors})=><div className="bulk-scales">
      <div className="bulk-scales-heading"><span>晶格缩放倍数</span>
        <Button type="link" onClick={()=>form.setFieldValue('scales',defaultScales)}>恢复默认</Button></div>
      <p>每个独立晶格参数使用这组倍数。1.000 为原始大小，扫描会自动纳入。</p>
      <div className="bulk-numbers-grid">
        {fields.map(({key,name})=><Space.Compact key={key} block>
          <Form.Item name={name} rules={[{required:true,message:'请输入倍数'},
            {type:'number',min:.001,message:'倍数须大于 0'}]}>
            <InputNumber aria-label={'缩放倍数 '+(name+1)} min={.001} step={.01} precision={3}/>
          </Form.Item>
          <Button icon={<CloseOutlined/>} disabled={fields.length===1} aria-label={'移除缩放倍数 '+(name+1)}
            onClick={()=>remove(name)}/>
        </Space.Compact>)}
      </div>
      <Button icon={<PlusOutlined/>} onClick={()=>add()}>添加倍数</Button>
      <Form.ErrorList errors={errors}/>
    </div>}
  </Form.List>;
}

type Params = {operation:string;form:FormInstance;projectId?:string;latestDownload?:string;scanHistory?:React.ReactNode;
  source:string;sourceKind:BulkSourceKind;directoryMode:BulkDirectoryMode;scan:string;defaultScales:number[];
  onSource:(path:string,kind:BulkSourceKind,location?:string)=>void;onSourceKind:(kind:BulkSourceKind)=>void;
  onPreview:(path:string,location:string)=>void;
  onDirectoryMode:(mode:BulkDirectoryMode)=>void;onScan:(path:string)=>void;};

export default function BulkParameters({operation,form,projectId,latestDownload,source,sourceKind,directoryMode,
  scan,onSource,onSourceKind,onDirectoryMode,onScan,onPreview,defaultScales,scanHistory}:Params) {
  const [expanded,setExpanded]=useState<string[]>([]);
  const scanOperation=operation==='bulk_scan',refineOperation=operation==='bulk_refine';
  const config=useResourceConfig(scanOperation||refineOperation?projectId:undefined);
  const kpoints=Form.useWatch('bulk_kpoints_mode',form)||'project';
  const lsf=Form.useWatch('prepare_lsf',form);
  const potcar=Form.useWatch('prepare_potcar',form);
  const span=Form.useWatch('span',form);
  const archive=Form.useWatch('archive_to_library',form);
  useEffect(()=>{
    if(scanOperation&&(!potcar||!lsf)&&form.getFieldValue('submit'))form.setFieldValue('submit',false);
  },[scanOperation,potcar,lsf,form]);
  const configValue=(group:string,key:string)=>config?.groups[group]?.find(row=>row.key===key)?.value;
  const defaultStrategy=configValue('vasp','bulk_scan_kpoints_mode');
  const inheritedManual=kpoints==='project'&&defaultStrategy==='manual_kmesh';
  const manual=kpoints==='manual_kmesh'||inheritedManual;
  useEffect(()=>{
    if(scanOperation&&inheritedManual)setExpanded(keys=>keys.includes('kpoints')?keys:[...keys,'kpoints']);
  },[scanOperation,inheritedManual]);
  const strategyLabel=kpointModes.find(option=>option.value===defaultStrategy)?.label;
  const defaultSpacing=config?.profiles?.bulk_relax_isif2?.kspacing??configValue('vasp','kspacing_bulk');
  const structure=bulkStructureOperations.has(operation);

  return <div className="bulk-parameters">
    <div className="operation-description">{descriptions[operation]}</div>
    {projectId&&<BulkSources projectId={projectId} kind={structure?'structure':'scan'} latestDownload={latestDownload}
      source={source} sourceKind={sourceKind} scan={scan} scanRequired={!!source}
      onSource={onSource} onSourceKind={onSourceKind} onScan={onScan} onPreview={onPreview}>
      {structure&&source&&sourceKind==='directory'&&<Form.Item label="目录扫描范围"
        htmlFor="bulk-directory-mode" extra={sourceHints[directoryMode]}>
        <Select id="bulk-directory-mode" value={directoryMode} options={sourceModes} onChange={onDirectoryMode}/>
      </Form.Item>}
    </BulkSources>}
    {scanHistory}
    {operation==='bulk_analyze'&&<SymmetryTolerance/>}
    {scanOperation&&<>
      <Form.Item name="symmetry_mode" label="扫描晶胞" extra="决定以哪个晶胞为基准缩放晶格。">
        <Select options={cells}/>
      </Form.Item>
      <SymmetryTolerance/>
      <ScaleInputs form={form} defaultScales={defaultScales}/>
      <Collapse ghost activeKey={expanded} onChange={setExpanded} items={[
        {key:'kpoints',label:'K 点设置',forceRender:true,children:<>
          <Form.Item name="bulk_kpoints_mode" label="K 点策略"
            extra={kpoints==='project'&&strategyLabel?'项目策略为「'+strategyLabel+'」。':'可为整组扫描使用同一网格。'}>
            <Select options={kpointModes}/>
          </Form.Item>
          {manual?<Form.Item name="manual_kmesh" label="手动 K 点网格"
            extra="按 a*、b*、c* 填入三个正整数。" rules={[{validator:async(_,mesh)=>{
              if(!mesh||mesh.length!==3||mesh.some((n:number|null)=>n===null||!Number.isInteger(n)||n<1))
                throw new Error('请为三个方向各输入一个正整数');
            }}]}><MeshInput/></Form.Item>:<Numeric name="kspacing" label="K 点间距" optional min={.000001} step={.01} unit="Å⁻¹"
            placeholder={defaultSpacing==null?'沿用项目配置':String(defaultSpacing)} help="留空沿用体相弛豫模板或项目设置。数值越小，网格越密。"/>}
        </>},
        {key:'resources',label:'VASP 文件与作业资源',forceRender:true,children:<>
          <Toggle name="prepare_potcar" label="组装 POTCAR" help="开启后从项目赝势库为新算例写入 POTCAR。已有算例可在作业管理中补齐。"/>
          <Toggle name="prepare_lsf" label="生成 LSF 脚本" help="生成各扫描点的作业脚本。"/>
          {lsf&&<>
            <LSFResourceFields form={form} config={config}/>
            <Toggle name="submit" label="生成后提交作业" disabled={!potcar}
              help={potcar?'默认关闭。开启后运行时会先请你确认。':'请先开启组装 POTCAR，再选择生成后提交。'}/>
          </>}
        </>},
      ]}/>
    </>}
    {operation==='bulk_optimize'&&<>
      <Numeric name="low_energy_point_count" label="低能量采样点数" min={1} help="选择用于规划下一轮的低能量收敛点。"/>
      <Numeric name="insertions_per_segment" label="每段新增点数" min={0} help="0 表示不插入加密点。"/>
      <Numeric name="boundary_extension_count" label="边界外扩点数" min={0} help="0 表示不扩展扫描边界。"/>
    </>}
    {refineOperation&&<>
      <Numeric name="span" label="加密半幅" min={.001} step={.001} precision={3} help="例如 0.010 表示在中心倍数两侧各取 0.010。"/>
      <Form.Item name="step" label="加密步长" extra="相邻缩放倍数的间隔，最多取三位小数。"
        rules={[{required:true,message:'请输入加密步长'},{validator:async(_,value)=>{
          if(value!=null&&(value<.001||(span&&value>2*span)))throw new Error('步长应介于 0.001 与两倍半幅之间');
        }}]}><InputNumber min={.001} step={.001} precision={3}/></Form.Item>
      <LSFResourceFields form={form} config={config}/>
      <Toggle name="prepare_potcar" label="组装 POTCAR" help="使用项目配置的赝势库。"/>
    </>}
    {operation==='bulk_export'&&<>
      <Form.Item name="prefer" label="优先导出结构" extra="拟合结果不可用时，使用能量最低的收敛计算点。">
        <Select options={[{value:'eos_fitted',label:'优先拟合最优晶格'},{value:'best_calculated',label:'最低能量的已计算晶格'}]}/>
      </Form.Item>
      <SymmetryTolerance/>
      <Toggle name="allow_boundary_export" label="允许导出边界最低点" help="当最低能量落在扫描边界时仍允许导出。"/>
      <Toggle name="overwrite" label="更新已导出结构" help="允许更新同一来源已有的导出结果。"/>
      <Toggle name="archive_to_library" label="归档至优化体相库" help="另存完整计算目录和可用的扫描图。"/>
      {archive&&<Form.Item name="archive_root" label="归档位置" extra="选填。留空使用用户优化体相库。">
        <Input placeholder="使用默认归档位置"/>
      </Form.Item>}
    </>}
  </div>;
}
