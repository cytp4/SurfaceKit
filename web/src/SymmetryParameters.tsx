import type {ReactNode} from 'react';
import {AutoComplete,Collapse,Form,Input,InputNumber,Select,Switch} from 'antd';
import BulkSources from './BulkSources';
import SurfaceSlabSources,{type RecentSurfaceSlab} from './SurfaceSlabSources';
import SurfaceSupercellFields from './SurfaceSupercellFields';

export const symmetryOperations={
  symmetry_analyze:'平面群分析',symmetry_asu:'不对称单元 ASU',symmetry_subgroup:'同胞子群',
  symmetry_seeds:'ASU 种子与轨道',symmetry_ads:'对称吸附',symmetry_grid:'自由网格与参考片段',
  symmetry_summary:'产物汇总',symmetry_records:'工作流记录',
} as const;
export const wallpaperGroups=['p1','p2','pm','pg','cm','pmm','pmg','pgg','cmm','p4','p4mm','p4gm','p3','p3m1','p31m','p6','p6mm'];
export const hasSymmetrySource=(op:string)=>op in symmetryOperations&&!['symmetry_summary','symmetry_records'].includes(op);
const bases=[{value:'input_cell_metric',label:'输入面胞 · 按 a/b 度规'},{value:'atomic_primitive',label:'原子排布 · 最小平移周期'}];
const pools=[{value:'physical_sites',label:'基底高对称位点'},{value:'fixed_spacing_grid',label:'等间距自由网格'},
  {value:'physical_snap_grid',label:'网格对齐至真实位点'},{value:'lattice_aligned_grid',label:'与晶格对齐的均匀网格'}];
const descriptions: Record<string,string>={
  symmetry_analyze:'比较输入面胞允许的平面群，或用原子排布验证实际表面对称性。',
  symmetry_asu:'查看所选群的代表性区域、等价 ASU、对称元素和仿射操作。',
  symmetry_subgroup:'在相同平移晶格下寻找操作集相容的子群。',
  symmetry_seeds:'查看一个独立位点如何展开成完整轨道，可选择同时写出测试结构。',
  symmetry_ads:'按独立轨道数或最终原子数筛选表面装饰。先预览可行组合和体量。',
  symmetry_grid:'在 ASU 网格上组合原子、刚性参考片段，或两类装饰。',
  symmetry_summary:'按产物类别统计并索引输出图和报告。',
  symmetry_records:'查看项目数据库中的近期表面对称性记录。',
};
const configurable:Record<string,string>={
  xy_tolerance_A:'面内匹配容差 (Å)',z_tolerance_A:'法向匹配容差 (Å)',layer_tolerance_A:'分层容差 (Å)',
  kspacing:'K 点间距 (Å⁻¹)',min_ads_ads_dist:'吸附物最小间距 (Å)',min_ads_slab_dist:'距基底最小间距 (Å)',
  max_output_structures:'候选输出上限',bond_length_steps:'键长采样点数',bond_length_tolerance:'键长采样相对范围',
  output_root:'输出目录',root:'汇总目录',elements:'仅检查这些元素',fixed_bottom_layers:'固定底层数',
  allowed_seed_ids:'允许的种子编号',excluded_seed_ids:'排除的种子编号',topology_policy:'吸附连通性',
};

function Choice({name,label,options,help}:{name:string;label:string;options:{value:string;label:string}[];help?:string}){
  return <Form.Item name={name} label={label} extra={help}><Select aria-label={label} options={options}/></Form.Item>;
}
function NumberField({name,label,min=0,step=1,help,required=false}:{name:string|(string|number)[];label:string;min?:number;step?:number;help?:string;required?:boolean}){
  return <Form.Item name={name} label={label} extra={help}
    rules={[{required,type:step===1?'integer':'number',min,message:`请输入大于等于 ${min} 的数值`}]}>
    <InputNumber aria-label={label} min={min} step={step} style={{width:'100%'}}/>
  </Form.Item>;
}
function Toggle({name,label,help}:{name:string;label:string;help?:string}){
  return <Form.Item name={name} label={label} extra={help} valuePropName="checked"><Switch aria-label={label}/></Form.Item>;
}
function OriginField({value=[0,0],onChange}:{value?:[number,number]|string;onChange?:(value:[number,number])=>void}){
  const point=Array.isArray(value)?value:[0,0];
  return <div className="symmetry-origin">
    {['u','v'].map((axis,i)=><InputNumber key={axis} aria-label={`对称原点 ${axis}`} addonBefore={axis} step={.05}
      value={point[i]} onChange={next=>{if(next!==null)onChange?.(i===0?[Number(next),point[1]]:[point[0],Number(next)]);}}/>)}
    <button type="button" onClick={()=>onChange?.([0,0])}>胞原点</button>
    <button type="button" onClick={()=>onChange?.([.5,.5])}>胞中心</button>
  </div>;
}
const referenceOptions=[{value:'auto_principal_plane',label:'拟合片段主平面'},{value:'preserve_reference',label:'沿用参考方向'}];

export default function SymmetryParameters({operation,source,projectId,onSource,onPreview,properties,renderField,groups,orientations,
  recent,recentLoading,onBrowseSlabs,onRecentSource}:{
  operation:string;source:string;projectId?:string;onSource:(path:string,location?:string)=>void;
  onPreview:(path:string,location:string)=>void;properties:Record<string,unknown>;renderField:(name:string,label?:string)=>ReactNode;
  groups?:string[];orientations?:string[];
  recent:RecentSurfaceSlab[];recentLoading:boolean;onBrowseSlabs:()=>void;onRecentSource:(path:string)=>void;
}){
  const form=Form.useFormInstance();
  const basis=Form.useWatch('analysis_basis',form)||'input_cell_metric';
  const scope=Form.useWatch('atom_scope',form);
  const pool=Form.useWatch('site_pool',form)||(operation==='symmetry_grid'?'lattice_aligned_grid':'physical_sites');
  const spacing=Form.useWatch('lateral_spacing_mode',form);
  const height=Form.useWatch('height_mode',form);
  const fragments=Form.useWatch('decoration_mode',form);
  const countMode=Form.useWatch('occupancy_selection',form);
  const asu=operation==='symmetry_asu',subgroup=operation==='symmetry_subgroup';
  const seeds=operation==='symmetry_seeds',ads=operation==='symmetry_ads',grid=operation==='symmetry_grid';
  const analyze=operation==='symmetry_analyze';
  const decoration=ads||grid;
  const gridSpacing=grid||ads&&['physical_snap_grid','lattice_aligned_grid'].includes(pool);
  const sourceMode=Form.useWatch('source_mode',form);
  const written=Form.useWatch('generate_structures',form);
  const output=Form.useWatch('output_selection_policy',form);
  if(operation==='symmetry_summary'||operation==='symmetry_records')return <>
    <p className="operation-description">{descriptions[operation]}</p>
    {operation==='symmetry_summary'?<Form.Item name="root" label="汇总目录" extra="留空使用项目的 analysis/surface_symmetry。">
      <Input placeholder="analysis/surface_symmetry"/></Form.Item>:
      <NumberField name="limit" label="最近记录数" min={1}/>}
  </>;
  const chooseGroup=groups?.length?groups:wallpaperGroups;
  const advanced=['output_root','xy_tolerance_A','z_tolerance_A','layer_tolerance_A','elements','kspacing',
    'bulk_terminations','symprec','fixed_bottom_layers','selective_dynamics_policy','height_sampling_policy','bond_length_tolerance','bond_length_steps',
    'min_ads_ads_dist','min_ads_slab_dist','allowed_seed_ids','excluded_seed_ids','excluded_site_families',
    'allow_override','distance_policy','pair_distance_overrides','chemistry_profile','topology_policy',
    'grid_reuse_policy','grid_catalog','independent_orbit_counts_by_element','independent_orbit_ranges_by_element',
    'final_adsorbate_counts_by_element','independent_decorator_counts_by_label','physical_group_policy','hollow_orbit_policy',
    'grid_support_policy','physical_site_policy','include_special_grid_positions','dedup_basis','occupancy_count_policy','allow_special_positions'];
  return <div className="bulk-parameters symmetry-parameters">
    <p className="operation-description">{descriptions[operation]}</p>
    {projectId&&<BulkSources variant="surface" projectId={projectId} kind="structure" fileOnly sourceKind="file"
      source={source} scan="" onSource={(path,_kind,location)=>onSource(path,location)} onPreview={onPreview}
      onSourceKind={()=>{}} onScan={()=>{}} scanRequired={false}>
      <SurfaceSlabSources source={source} recent={recent} loading={recentLoading} onBrowse={onBrowseSlabs} onSelect={onRecentSource}/>
    </BulkSources>}
    {analyze&&<Choice name="source_mode" label="输入结构类型" options={[
      {value:'slab',label:'已有表面 slab'},{value:'bulk',label:'体相 POSCAR · 先切面'},
    ]}/>}
    {analyze&&sourceMode==='bulk'&&<div className="symmetry-field-pair">
      <Form.Item name="bulk_miller" label="晶面 Miller 指数"><Input placeholder="111"/></Form.Item>
      <Form.Item name="bulk_layers" label="目标层数"><Input placeholder="6"/></Form.Item>
    </div>}
    {analyze&&source&&'supercell_mode' in properties&&<section className="bulk-source-controls" aria-label="分析用表面超胞">
      <h3>分析用表面超胞</h3>
      <SurfaceSupercellFields existingSlab/>
    </section>}
    {seeds&&<p className="bulk-source-hint">需要扩胞时，可先在「平面群分析」生成超胞，再使用该结果中的 POSCAR 生成种子。</p>}
    {!grid&&<Choice name="analysis_basis" label="分析基准" options={subgroup||ads?[bases[0]]:bases}
      help={basis==='atomic_primitive'?'按实际原子位置寻找内部平移并验证平面群。':'按输入表面 a/b 允许的平面群约束新增装饰。'}/>}
    {!analyze&&<Form.Item name={grid||ads||seeds?'wallpaper_group':'parent_group'} label="平面群"
      extra={groups?.length?'根据同一输入结构的分析结果提供选项。':'建议先分析面胞，再选择适用的平面群。'}>
      <Select aria-label="平面群" showSearch allowClear options={chooseGroup.map(value=>({value,label:value}))}/>
    </Form.Item>}
    {!analyze&&(grid||basis==='input_cell_metric')&&<>
      <Form.Item name="symmetry_origin" label="对称原点（分数坐标）" initialValue={[0,0]}><OriginField/></Form.Item>
      <Form.Item name="basis_orientation" label="基矢取向" extra="可选择等价取向，或输入已记录的 Q 矩阵标记。">
        <AutoComplete aria-label="基矢取向" options={[...new Set(['standard',...(orientations||[])])].map(value=>({value}))}/>
      </Form.Item>
    </>}
    {(analyze||asu||seeds)&&basis==='atomic_primitive'&&<Choice name="atom_scope" label="参与验证的原子" options={[
      {value:'top',label:'最上表面层'},{value:'top_layers',label:'顶部多层'},{value:'all',label:'全部原子'},
    ]}/>}
    {scope==='top_layers'&&basis==='atomic_primitive'&&<NumberField name="top_layers" label="顶部层数" min={1}/>}
    {(seeds||ads)&&<Choice name="site_pool" label="种子位点来源" options={pools.filter(item=>!seeds||item.value!=='lattice_aligned_grid')}
      help="真实位点来自基底几何。网格间距控制采样密度；实际吸附物间距由几何筛选检查。"/>}
    {(seeds||ads)&&pool.startsWith('physical')&&<Form.Item name="physical_site_types" label="位点类型" extra="留空考虑全部类型。">
      <Select mode="multiple" options={[
        {value:'top',label:'顶位'},{value:'bridge',label:'桥位'},{value:'fcc_hollow',label:'FCC 空位'},{value:'hcp_hollow',label:'HCP 空位'},
      ]}/>
    </Form.Item>}
    {(seeds&&pool!=='physical_sites'||ads&&pool==='fixed_spacing_grid')&&<Form.Item name="site_spacing" label="种子间距 (Å)"
      extra="控制采样密度。可输入数值或 auto。"><Input placeholder="2.0"/></Form.Item>}
    {seeds&&pool.startsWith('physical')&&<Toggle name="strict_physical_orbits" label="只保留真实位点闭合的轨道"/>}
    {seeds&&<Toggle name="generate_structures" label="同时写出单点测试结构"
      help="测试 POSCAR 用于检查代表位点。完整轨道装饰可在「对称吸附」生成。"/>}
    {grid&&<>
      <Choice name="decoration_mode" label="装饰类型" options={[
        {value:'atomic',label:'原子'},{value:'reference_fragment',label:'刚性参考片段'},{value:'mixed',label:'原子与片段'},
      ]}/>
      {fragments!=='atomic'&&<Form.List name="fragment_specs" rules={[{validator:async(_,value)=>{
        if(!value?.length)throw new Error('请添加至少一个参考片段。');
      }}]}>{(fields,{add,remove},{errors})=><div className="symmetry-fragments">
        {fields.map(field=><section key={field.key}>
          <Form.Item name={[field.name,'reference_poscar']} label="参考片段 POSCAR" rules={[{required:true}]}>
            <Input placeholder="例如 inputs/fragments/POSCAR_CO"/></Form.Item>
          <Form.Item name={[field.name,'label']} label="片段名称"><Input placeholder="例如 CO"/></Form.Item>
          <NumberField name={[field.name,'atom_count']} label="片段原子数" min={1} required
            help="从参考结构中选取的连通原子数，例如 CO 为 2。"/>
          <Form.Item name={[field.name,'orientation_policy']} label="摆放方向"><Select options={referenceOptions}/></Form.Item>
          <Form.Item name={[field.name,'in_plane_angles_deg']} label="面内旋转角 (°)" extra="输入角度后按回车。留空使用 0°。">
            <Select mode="tags" open={false} tokenSeparators={[' ',',']}/>
          </Form.Item>
          <button type="button" onClick={()=>remove(field.name)}>移除片段</button>
        </section>)}
        <button type="button" onClick={()=>add()}>添加参考片段</button>
        <Form.ErrorList errors={errors}/>
      </div>}</Form.List>}
    </>}
    {gridSpacing&&<>
      <Choice name="lateral_spacing_mode" label="网格间距依据" options={[
        {value:'covalent_radius',label:'按共价半径估计'},{value:'manual',label:'手工给定间距'},{value:'reference',label:'参考 POSCAR'},
      ]}/>
      {spacing==='manual'&&<NumberField name="lateral_spacing_A" label="网格点间距 (Å)" min={.01} step={.1} required/>}
      {spacing==='reference'&&<Form.Item name="spacing_reference_poscars" label="间距参考 POSCAR" rules={[{required:true}]}>
        <Select mode="tags" open={false} placeholder="输入路径后按回车"/></Form.Item>}
    </>}
    {(decoration||seeds&&written)&&fragments!=='reference_fragment'&&<Form.Item name="adsorbate_elements" label="吸附元素"
      extra="可输入多个元素，每输入一个按回车。"><Select mode="tags" open={false} tokenSeparators={[' ',',','，']}/></Form.Item>}
    {(decoration||seeds&&written)&&<Choice name="height_mode" label="初始高度依据" options={[
      {value:'radius_scan',label:'共价半径估算'},{value:'manual_height',label:'手工法向高度'},
      {value:'manual_bond',label:'手工支撑键长'},{value:'reference_bond',label:'参考 POSCAR 键长'},
    ]}/>}
    {(decoration||seeds&&written)&&height==='manual_height'&&<NumberField name="adsorption_height" label="初始高度 (Å)" min={.01} step={.1}/>}
    {(decoration||seeds&&written)&&height==='manual_bond'&&<NumberField name="manual_bond_A" label="目标支撑键长 (Å)" min={.01} step={.1} required/>}
    {(decoration||seeds&&written)&&height==='reference_bond'&&<Form.Item name="reference_poscars" label="键长参考 POSCAR" rules={[{required:true}]}>
      <Select mode="tags" open={false} placeholder="输入路径后按回车"/></Form.Item>}
    {ads&&<Choice name="occupancy_selection" label="占据数的定义" options={[
      {value:'independent_orbits',label:'ASU 独立轨道数 K'},{value:'total_adsorbates',label:'整个输入胞的吸附原子数 N'},
      {value:'per_element_orbits',label:'按元素指定轨道数'},
    ]}/>}
    {decoration&&countMode!=='total_adsorbates'&&countMode!=='per_element_orbits'&&
      <Form.Item name="independent_orbit_counts" label="独立轨道数 K" extra="可填 1、1,2、1..3。展开后的原子总数由轨道重数决定。"><Input placeholder="1"/></Form.Item>}
    {decoration&&(grid||countMode==='total_adsorbates')&&<Form.Item name="target_adsorbate_counts" label="整个面胞原子数 N"
      extra="例如 6,9 或 3..12:3。"><Input placeholder={grid?'可选':'例如 6'}/></Form.Item>}
    {decoration&&<Choice name="output_selection_policy" label="输出方式" options={[
      {value:'ranked_limit',label:'按几何质量排序并限量'},{value:'exhaustive',label:'全部合格构型'},
    ]}/>}
    {(decoration&&output!=='exhaustive'||seeds&&written)&&<NumberField name="max_output_structures" label="输出上限" min={1}/>}
    {decoration&&<Toggle name="prepare_potcar" label="写出时组装 POTCAR"
      help="使用项目配置的赝势库。ENCUT 若按 ENMAX 自动确定，写出 INCAR 也需要读取参考赝势。"/>}
    {advanced.some(name=>name in properties)&&<Collapse ghost items={[{key:'advanced',label:'高级参数',forceRender:true,children:<>
      {advanced.filter(name=>name in properties&&(name!=='allow_override'||basis==='atomic_primitive'))
        .map(name=>renderField(name,configurable[name]))}
    </>}]}/>}
  </div>;
}
