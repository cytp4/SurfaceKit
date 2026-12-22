import {AutoComplete, Form, InputNumber, Select} from 'antd';

function SupercellNumbers({matrix=false,value,onChange}:{matrix?:boolean;value?:number[]|number[][];
  onChange?:(value:(number|null)[]|(number|null)[][])=>void}) {
  const numbers=(value?.flat()||(matrix?[1,0,0,1]:[2,2])) as (number|null)[];
  const labels=matrix?['m₁₁','m₁₂','m₂₁','m₂₂']:['沿 a','沿 b'];
  return <div style={{display:'grid',gridTemplateColumns:'repeat(2,minmax(0,1fr))',gap:8}}>
    {labels.map((label,i)=><InputNumber key={label} aria-label={label} addonBefore={label} precision={0}
      style={{width:'100%'}} min={matrix?undefined:1} value={numbers[i]} onChange={number=>{
        const next=numbers.map((old,j)=>i===j?number:old);
        onChange?.(matrix?[next.slice(0,2),next.slice(2)]:next);
      }}/>) }
  </div>;
}

export default function SurfaceSupercellFields({existingSlab=false}:{existingSlab?:boolean}) {
  const mode=Form.useWatch('supercell_mode')||'none';
  return <>
    <Form.Item name="supercell_mode" label="面内超胞" extra={existingSlab
      ?'所有尺寸都以当前选择的 slab 为基准。只扩展 a、b 平面，层数与真空保持来源设置。'
      :'只改变表面平面内的周期。真空厚度与 slab 高度由项目计算配置决定。'}>
      <Select options={[{value:'none',label:existingSlab?'保持来源晶胞':'保持 1×1'},{value:'diagonal',label:'沿 a、b 分别复制'},
        {value:'matrix2d',label:'输入二维整数矩阵'},{value:'named_surface_cell',label:'常见命名超胞'}]}/>
    </Form.Item>
    {mode==='diagonal'&&<Form.Item name="diagonal" initialValue={[2,2]} label="沿 a、b 的复制倍数" preserve={!existingSlab}
      extra="两个值都是正整数。a=2、b=3 时，面内面积扩大为 6 倍。"
      rules={[{validator:async(_,value)=>{if(value?.length!==2||!value.every((v:number)=>Number.isInteger(v)&&v>0))throw new Error('请输入两个正整数');}}]}>
      <SupercellNumbers/>
    </Form.Item>}
    {mode==='matrix2d'&&<Form.Item name="matrix2d" initialValue={[[1,0],[0,1]]} label="二维超胞矩阵" preserve={!existingSlab}
      extra="每行是一条新面内基矢的整数系数。行列式绝对值为面积倍数。六角表面按标准 60° 基矢输入。"
      rules={[{validator:async(_,value)=>{if(value?.flat().length!==4||!value.flat().every(Number.isInteger)||value[0][0]*value[1][1]===value[0][1]*value[1][0])
        throw new Error('请输入四个整数，且行列式不能为零');}}]}><SupercellNumbers matrix/></Form.Item>}
    {mode==='named_surface_cell'&&<Form.Item name="named_choice" label="超胞名称" preserve={!existingSlab}
      rules={[{required:true,whitespace:true,message:'请选择或输入超胞名称'}]}
      extra="方形表面可用 √2-R45、√5；六角表面可用 √3-R30、√7、√13、r111xr111。">
      <AutoComplete options={['2x2','3x3','sqrt2xsqrt2_R45','sqrt3xsqrt3_R30','sqrt5xsqrt5','sqrt7xsqrt7','sqrt13xsqrt13','r111xr111']
        .map(value=>({value}))} placeholder="例如 sqrt3xsqrt3_R30"/>
    </Form.Item>}
  </>;
}
