import {useEffect,useState} from 'react';
import {AutoComplete,Button,Form,InputNumber} from 'antd';
import type {FormInstance} from 'antd';
import {api} from './api';

type ConfigField = {key:string;value:string|number|null};
export type ResourceConfig = {
  groups:Record<string,ConfigField[]>;
  profiles?:{bulk_relax_isif2?:{kspacing?:number}};
  lsf_queue_layouts?:Record<string,'whole'|'whole_or_half'|'cores'>;
};

export function useResourceConfig(projectId?:string) {
  const [snapshot,setSnapshot]=useState<{projectId:string;config:ResourceConfig}>();
  useEffect(()=>{
    if(!projectId)return;
    let active=true;
    api('/projects/'+projectId+'/configuration').then(config=>{
      if(active)setSnapshot({projectId,config});
    }).catch(()=>{});
    return()=>{active=false;};
  },[projectId]);
  return snapshot?.projectId===projectId?snapshot?.config:undefined;
}

export default function LSFResourceFields({form,config,nodesDefault}:{
  form:FormInstance;config?:ResourceConfig;nodesDefault?:number|null;
}) {
  const queue=Form.useWatch('queue',form) as string|undefined;
  const nodes=Form.useWatch('nodes',form) as number|null|undefined;
  const cores=Form.useWatch('cores',form) as number|null|undefined;
  const scheduler=config?.groups.scheduler;
  const defaultQueue=String(scheduler?.find(item=>item.key==='default_queue')?.value||'');
  const defaultNodes=nodesDefault??Number(scheduler?.find(item=>item.key==='default_nodes')?.value||1);
  const queues=config?.groups['scheduler.queues']||[];
  const selectedQueue=queue?.trim()||defaultQueue;
  const capacity=Number((queues.find(item=>item.key===selectedQueue)||queues.find(item=>item.key===defaultQueue))?.value)||0;
  const layout=config?.lsf_queue_layouts?.[selectedQueue]||'whole';
  const half=layout==='whole_or_half', fat=layout==='cores';
  const coreStep=selectedQueue==='fat144'?18:16;
  const coreCount=fat?(cores??capacity):capacity*(nodes??defaultNodes);
  const whole=nodes==null||Number.isInteger(nodes)&&nodes>=1;
  const valid=fat?(cores==null||Number.isInteger(cores)&&cores>=1&&cores<=capacity):whole||half&&nodes===.5;
  const choices=[...new Set([defaultQueue,...queues.map(item=>item.key)])].filter(Boolean).map(value=>({value}));
  return <div className="lsf-resource-fields">
    <Form.Item name="queue" label="LSF 队列" extra="选择队列或输入名称。留空沿用项目默认队列。">
      <AutoComplete options={choices} allowClear placeholder={defaultQueue||'沿用项目配置'}
        onChange={value=>{
          const upcoming=(value||'').trim()||defaultQueue;
          if(config?.lsf_queue_layouts?.[upcoming]!=='whole_or_half'&&form.getFieldValue('nodes')===.5)
            form.setFieldValue('nodes',undefined);
        }}/>
    </Form.Item>
    {fat?<Form.Item name="cores" label="使用核数" preserve={false}
      extra={`${selectedQueue} 只有一个节点，最多 ${capacity} 核。建议使用 ${coreStep} 的倍数，留空使用全部核数。`}
      rules={[{type:'integer',min:1,max:capacity,message:`请输入 1–${capacity} 的整数`}]}>
      <InputNumber min={1} max={capacity} step={coreStep} placeholder={String(capacity)} addonAfter="核"/>
    </Form.Item>:<Form.Item name="nodes" label="节点数" preserve={false}
      extra={<>
        {capacity?`每节点 ${capacity} 核。建议按整节点申请。`:'按整节点申请。'}
        {half&&<> 小作业可选 <Button type="link" size="small" onClick={()=>form.setFieldValue('nodes',.5)}>0.5 节点</Button>
          （{capacity/2} 核）。</>}
      </>}
      rules={[{validator:async(_,value)=>{
        if(value==null||(Number.isInteger(value)&&value>=1)||(half&&value===.5))return;
        throw new Error(half?'请输入 0.5 或正整数':'请输入正整数节点数');
      }}]}>
      <InputNumber min={half ? .5 : 1} step={half&&nodes===.5 ? .5 : 1} placeholder={String(defaultNodes)}/>
    </Form.Item>}
    {capacity>0&&valid&&<output className="lsf-allocated-cores">
      {selectedQueue} · 每个作业 {coreCount} 核
    </output>}
  </div>;
}
