import {useEffect,useMemo,useRef,useState} from 'react';
import {Button,Checkbox,Empty} from 'antd';
import {displayedAsu,insideAsuFragment,type AsuGeometry,type AsuOperation,type UV} from './asuGeometry';

export type {UV} from './asuGeometry';
export type Metric={a_A:number;b_A:number;angle_deg:number;family?:string};
export type OverlayPoint={uv:UV;label?:string;id?:number};
type OperationMark={frac?:UV;segment_frac?:UV[];operation:string;order?:number};
export type Features={rotation_centers?:OperationMark[];mirror_lines?:OperationMark[];glide_lines?:OperationMark[]};
const emptyOperations:AsuOperation[]=[];
const baseView={zoom:1,x:0,y:0};
export const wrapUV=(point:number[]):UV=>[point[0]-Math.floor(point[0]),point[1]-Math.floor(point[1])];
export const formatUV=(point?:number[])=>point&&point.length>=2?point.slice(0,2).map(v=>v.toFixed(4)).join(', '):'—';
export function latticeMetric(lattice?:number[][]):Metric|undefined{
  if(!lattice?.[1])return;
  const [a,b]=lattice;
  const aLength=Math.hypot(...a),bLength=Math.hypot(...b);
  const cosine=a.reduce((total,value,i)=>total+value*b[i],0)/(aLength*bLength);
  return {a_A:aLength,b_A:bLength,angle_deg:Math.acos(Math.min(1,Math.max(-1,cosine)))*180/Math.PI};
}

export default function SymmetryDiagram({metric,asu,operations=emptyOperations,features,atoms=[],seeds=[],orbit=[],activeSeed,origin,onSeed,onOrigin}:{
  metric?:Metric;asu?:AsuGeometry;operations?:AsuOperation[];features?:Features;atoms?:OverlayPoint[];seeds?:OverlayPoint[];orbit?:UV[];
  activeSeed?:number;origin?:UV;onSeed?:(id:number)=>void;onOrigin?:(point:UV)=>void;
}){
  const [periodic,setPeriodic]=useState(false),[variant,setVariant]=useState('representative');
  const [visible,setVisible]=useState(['atoms','asu','rotations','mirrors','glides','seeds']);
  const [picked,setPicked]=useState<UV>();
  const [hovered,setHovered]=useState<number>();
  const [view,setView]=useState(baseView),[panning,setPanning]=useState(false);
  const svgRef=useRef<SVGSVGElement>(null);
  const viewCenter=useRef<UV>([0,0]);
  const pan=useRef<{client:UV;point:DOMPoint;matrix:DOMMatrix;view:typeof baseView;moved:boolean}>(undefined);
  const skipClick=useRef(false);
  const {representative,variants}=useMemo(()=>displayedAsu(asu,operations),[asu,operations]);
  const activeVariant=Number.isInteger(Number(variant))&&variants[Number(variant)]?Number(variant):undefined;
  const asuVisible=visible.includes('asu')&&representative.length>0;
  const overlayKey=asu?JSON.stringify([asu.polygon_frac,operations]):'';
  function zoomBy(factor:number,anchor?:UV){
    const [centerX,centerY]=viewCenter.current;
    setView(previous=>{
      const zoom=Math.max(.6,Math.min(12,previous.zoom*factor));
      const relative=1-previous.zoom/zoom;
      return {zoom,x:previous.x+(anchor?relative*(anchor[0]-centerX-previous.x):0),
                   y:previous.y+(anchor?relative*(anchor[1]-centerY-previous.y):0)};
    });
  }
  useEffect(()=>{
    const svg=svgRef.current;
    if(!svg)return;
    function scroll(event:WheelEvent){
      const matrix=svg?.getScreenCTM();
      if(!matrix||!event.deltaY)return;
      event.preventDefault();
      const point=new DOMPoint(event.clientX,event.clientY).matrixTransform(matrix.inverse());
      zoomBy(event.deltaY<0?1.2:1/1.2,[point.x,point.y]);
    }
    svg.addEventListener('wheel',scroll,{passive:false});
    return ()=>svg.removeEventListener('wheel',scroll);
  },[metric]);
  useEffect(()=>{
    setVariant('representative');setHovered(undefined);setPicked(undefined);
    if(overlayKey)setVisible(layers=>layers.includes('asu')?layers:[...layers,'asu']);
  },[overlayKey]);
  if(!metric?.a_A||!metric.b_A||!Number.isFinite(metric.angle_deg))return <Empty image={Empty.PRESENTED_IMAGE_SIMPLE} description="缺少可绘制的面内基矢"/>;
  const angle=metric.angle_deg*Math.PI/180;
  const bx=metric.b_A*Math.cos(angle),by=metric.b_A*Math.sin(angle),a=metric.a_A;
  if(Math.abs(by)<1e-9)return <Empty image={Empty.PRESENTED_IMAGE_SIMPLE} description="面内基矢退化"/>;
  const cell:UV[]=[[0,0],[1,0],[1,1],[0,1]];
  const repeats=periodic?[-1,0,1]:[0];
  const offsets=repeats.flatMap(u=>repeats.map(v=>[u,v] as UV));
  const toXY=([u,v]:UV):UV=>[a*u+bx*v,-by*v];
  const translated=(point:UV,offset:UV):UV=>[point[0]+offset[0],point[1]+offset[1]];
  const extent=offsets.flatMap(offset=>cell.map(point=>toXY(translated(point,offset))));
  const minX=Math.min(...extent.map(p=>p[0])),maxX=Math.max(...extent.map(p=>p[0]));
  const minY=Math.min(...extent.map(p=>p[1])),maxY=Math.max(...extent.map(p=>p[1]));
  const span=Math.max(maxX-minX,maxY-minY),pad=32*span/500,unit=span/(500*view.zoom);
  const [centerX,centerY]=viewCenter.current=[(minX+maxX)/2,(minY+maxY)/2];
  const width=(maxX-minX+2*pad)/view.zoom,height=(maxY-minY+2*pad)/view.zoom;
  const points=(items:UV[],offset:UV)=>items.map(point=>toXY(translated(point,offset)).join(',')).join(' ');
  const mark=(point:UV,offset:UV)=>toXY(translated(point,offset));
  const shown=variant==='all'?variants.map((item,index)=>({...item,index,highlight:index===hovered})):
    [{index:activeVariant??-1,operation:activeVariant===undefined?'代表 ASU':variants[activeVariant].operation,
      fragments:activeVariant===undefined?representative:variants[activeVariant].fragments,highlight:true},
      ...(hovered!==undefined&&hovered!==activeVariant&&!(activeVariant===undefined&&hovered===0)&&variants[hovered]?
        [{...variants[hovered],index:hovered,highlight:false}]:[])];
  function fromScreen(svg:SVGSVGElement,clientX:number,clientY:number){
    const matrix=svg.getScreenCTM();
    if(!matrix)return;
    const xy=new DOMPoint(clientX,clientY).matrixTransform(matrix.inverse());
    const v=-xy.y/by,u=(xy.x-bx*v)/a;
    const lower=periodic?-1:0,upper=periodic?2:1;
    if(u<lower-1e-8||u>upper+1e-8||v<lower-1e-8||v>upper+1e-8)return;
    return wrapUV([u,v]);
  }
  function variantAt(point:UV){
    if(!asuVisible)return;
    const index=variants.findIndex(item=>item.fragments.some(fragment=>insideAsuFragment(point,fragment)));
    if(index>=0)return index;
  }
  function advanceVariant(step:number){
    const start=activeVariant??0;
    setVariant(String((start+step+variants.length)%variants.length));
    setHovered(undefined);
  }
  const toggles=[
    {label:'基底原子',value:'atoms',shown:atoms.length>0},{label:'ASU',value:'asu',shown:!!asu},
    {label:'旋转中心',value:'rotations',shown:!!features?.rotation_centers?.length},
    {label:'镜线',value:'mirrors',shown:!!features?.mirror_lines?.length},{label:'滑移线',value:'glides',shown:!!features?.glide_lines?.length},
    {label:'种子与轨道',value:'seeds',shown:!!(seeds.length||orbit.length)},
  ].filter(row=>row.shown);
  return <section className="symmetry-figure">
    <div className="symmetry-tools">
      <Checkbox checked={periodic} onChange={e=>{setPeriodic(e.target.checked);setView(baseView);setHovered(undefined);}}>周期邻胞</Checkbox>
      <div className="symmetry-tools" aria-label="视图缩放">
        <Button size="small" aria-label="缩小视图" onClick={()=>zoomBy(1/1.25)}>−</Button>
        <Button size="small" aria-label="放大视图" onClick={()=>zoomBy(1.25)}>＋</Button>
        <Button size="small" onClick={()=>setView(baseView)}>适合窗口</Button>
      </div>
    </div>
    {asu&&variants.length>0&&<div className="symmetry-variant-tools">
      <select aria-label="ASU 图层" value={variant} onChange={event=>{setVariant(event.target.value);setHovered(undefined);}}>
        <option value="representative">代表 ASU</option>
        <option value="all">全部等价 ASU</option>
        {variants.map((row,i)=><option key={i} value={i}>变体 {i+1} · {row.operation}</option>)}
      </select>
      <Button size="small" aria-label="上一个等价 ASU" onClick={()=>advanceVariant(-1)}>‹</Button>
      <Button size="small" aria-label="下一个等价 ASU" onClick={()=>advanceVariant(1)}>›</Button>
      <span className="symmetry-detail">{variants.length} 个等价区域</span>
    </div>}
    <Checkbox.Group className="symmetry-overlay-toggles" value={visible} onChange={setVisible} options={toggles}/>
    <svg ref={svgRef} role="img" aria-label="表面晶格及对称元素" className={panning?'symmetry-panning':undefined}
      viewBox={`${centerX+view.x-width/2} ${centerY+view.y-height/2} ${width} ${height}`}
      onPointerDown={event=>{
        skipClick.current=false;
        if(event.button!==0)return;
        const matrix=event.currentTarget.getScreenCTM()?.inverse();
        if(!matrix)return;
        pan.current={client:[event.clientX,event.clientY],point:new DOMPoint(event.clientX,event.clientY).matrixTransform(matrix),matrix,view,moved:false};
      }}
      onPointerMove={event=>{
        const drag=pan.current;
        if(drag&&event.buttons===1&&(drag.moved||Math.hypot(event.clientX-drag.client[0],event.clientY-drag.client[1])>5)){
          if(!drag.moved){
            drag.moved=true;skipClick.current=true;setPanning(true);setHovered(undefined);
            event.currentTarget.setPointerCapture(event.pointerId);
          }
          const next=new DOMPoint(event.clientX,event.clientY).matrixTransform(drag.matrix);
          setView({...drag.view,x:drag.view.x+drag.point.x-next.x,y:drag.view.y+drag.point.y-next.y});
          return;
        }
        if(event.pointerType==='mouse'&&!event.buttons){
          const point=fromScreen(event.currentTarget,event.clientX,event.clientY);
          setHovered(point?variantAt(point):undefined);
        }
      }}
      onPointerLeave={()=>setHovered(undefined)}
      onPointerUp={()=>{pan.current=undefined;setPanning(false);}}
      onPointerCancel={()=>{pan.current=undefined;setPanning(false);}}
      onClickCapture={event=>{if(skipClick.current){skipClick.current=false;event.stopPropagation();}}}
      onClick={event=>{
        const point=fromScreen(event.currentTarget,event.clientX,event.clientY);
        if(!point)return;
        setPicked(point);
        const hit=variantAt(point);
        if(hit!==undefined)setVariant(String(hit));
      }}>
      {offsets.map(offset=><g key={offset.join(',')} opacity={offset[0]||offset[1]? .65:1}>
        <polygon points={points(cell,offset)} className="metric-cell" vectorEffect="non-scaling-stroke"/>
        {asuVisible&&shown.map(item=>item.fragments.map((polygon,i)=><polygon key={`${item.index}:${i}`}
          points={points(polygon,offset)} data-asu-variant={item.index}
          className={`metric-asu ${item.highlight?'metric-asu-highlight':'metric-asu-muted'}`} vectorEffect="non-scaling-stroke">
          <title>{item.index<0?item.operation:`变体 ${item.index+1} · ${item.operation}`}</title>
        </polygon>))}
        {visible.includes('atoms')&&atoms.map((atom,i)=>{
          const [x,y]=mark(atom.uv,offset);
          return <circle key={i} cx={x} cy={y} r={3.1*unit} className="metric-atom"><title>{atom.label} · {formatUV(atom.uv)}</title></circle>;
        })}
        {(['mirrors','glides'] as const).map(layer=>visible.includes(layer)&&
          (layer==='mirrors'?features?.mirror_lines:features?.glide_lines)?.map((line,i)=>line.segment_frac&&<polyline key={layer+i}
            points={points(line.segment_frac,offset)} vectorEffect="non-scaling-stroke" className={'metric-'+layer}><title>{line.operation}</title></polyline>))}
        {visible.includes('rotations')&&features?.rotation_centers?.map((center,i)=>{
          if(!center.frac)return null;
          const [x,y]=mark(wrapUV(center.frac),offset);
          return <g key={i} className="metric-rotation"><title>{center.operation} · {formatUV(center.frac)}</title>
            <circle cx={x} cy={y} r={7*unit}/><text x={x} y={y} dy=".34em" fontSize={9*unit}>{center.order}</text></g>;
        })}
        {visible.includes('seeds')&&seeds.map((seed,i)=>{
          const [x,y]=mark(seed.uv,offset);
          return <circle key={i} cx={x} cy={y} r={(activeSeed===seed.id?6:3.7)*unit}
            className={activeSeed===seed.id?'metric-orbit':'metric-seed'} onClick={seed.id!==undefined&&onSeed?event=>{
              event.stopPropagation();onSeed(seed.id!);setPicked(seed.uv);
            }:undefined}><title>{seed.label} · {formatUV(seed.uv)}</title></circle>;
        })}
        {visible.includes('seeds')&&orbit.map((point,i)=>{
          const [x,y]=mark(wrapUV(point),offset);
          return <circle key={i} cx={x} cy={y} r={6*unit} className="metric-orbit" pointerEvents="none"><title>轨道像 {i+1} · {formatUV(point)}</title></circle>;
        })}
        {offset[0]===0&&offset[1]===0&&<>
          <polyline points={points([[1,0],[0,0],[0,1]],[0,0])} className="metric-basis" vectorEffect="non-scaling-stroke"/>
          {([[1,0],[0,1]] as UV[]).map((point,i)=>{
            const [x,y]=toXY(point);
            return <text key={i} className="metric-label" x={x+5*unit} y={y+13*unit} fontSize={13*unit}>{i?'b':'a'}</text>;
          })}
        </>}
      </g>)}
      {[origin,picked].map((point,i)=>point&&<circle key={i} cx={toXY(point)[0]} cy={toXY(point)[1]} r={5*unit}
        className={i?'metric-cursor':'metric-origin'} pointerEvents="none"/>)}
    </svg>
    <div className="symmetry-figure-caption"><span>{picked?`分数坐标 (u, v) = (${formatUV(picked)})`:
      asu?'点击选区 · 拖动平移 · 滚轮缩放':'点击读坐标 · 拖动平移 · 滚轮缩放'}</span>
      {hovered!==undefined&&variants[hovered]&&<span>{`变体 ${hovered+1} · ${variants[hovered].operation}`}</span>}
      {onOrigin&&picked&&<Button size="small" onClick={()=>onOrigin(picked)}>设为对称原点</Button>}</div>
  </section>;
}
