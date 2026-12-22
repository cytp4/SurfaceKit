import {useEffect,useRef,useState,type PointerEvent} from 'react';

type Range=[number,number];
type Limits={x:Range;y:Range};
export const plotArea={left:70,right:650,top:28,bottom:276};
const width=plotArea.right-plotArea.left,height=plotArea.bottom-plotArea.top;

export function svgPoint(svg:SVGSVGElement,clientX:number,clientY:number) {
  const matrix=svg.getScreenCTM();
  return matrix?new DOMPoint(clientX,clientY).matrixTransform(matrix.inverse()):undefined;
}

function inside(point:{x:number;y:number}) {
  return point.x>=plotArea.left&&point.x<=plotArea.right&&point.y>=plotArea.top&&point.y<=plotArea.bottom;
}

function range(min:number,max:number,positive:boolean,previous:Range):Range {
  const span=max-min;
  if(!Number.isFinite(span)||span<1e-6)return previous;
  return positive&&min<0?[0,span]:[min,max];
}

function zoomRange(previous:Range,factor:number,anchor:number,positive:boolean) {
  const [min,max]=previous,middle=min+(max-min)*anchor;
  return range(middle+(min-middle)*factor,middle+(max-middle)*factor,positive,previous);
}

export function useEOSViewport(projection:string,automatic:Limits,positiveY:boolean,visible:boolean) {
  const element=useRef<SVGSVGElement>(null);
  const [custom,setCustom]=useState<{projection:string;limits:Limits}>();
  const [dragging,setDragging]=useState(false);
  const gesture=useRef<{id:number;x:number;y:number;clientX:number;clientY:number;limits:Limits;moved:boolean}|undefined>(undefined);
  const dragged=useRef(false);
  const limits=custom?.projection===projection?custom.limits:automatic;
  const current=useRef({projection,limits,positiveY});
  current.current={projection,limits,positiveY};

  function zoom(factor:number,x=.5,y=.5) {
    const view=current.current;
    setCustom({projection:view.projection,limits:{
      x:zoomRange(view.limits.x,factor,x,true),y:zoomRange(view.limits.y,factor,y,view.positiveY),
    }});
  }
  useEffect(()=>{
    const svg=element.current;
    if(!visible||!svg)return;
    function wheel(event:WheelEvent) {
      const point=svgPoint(svg!,event.clientX,event.clientY);
      if(!point||!inside(point))return;
      event.preventDefault();
      const delta=event.deltaY*(event.deltaMode===1?16:event.deltaMode===2?250:1);
      zoom(Math.exp(Math.max(-1,Math.min(1,delta*.002))),(point.x-plotArea.left)/width,(plotArea.bottom-point.y)/height);
    }
    svg.addEventListener('wheel',wheel,{passive:false});
    return ()=>svg.removeEventListener('wheel',wheel);
  },[visible]);

  function onPointerDown(event:PointerEvent<SVGSVGElement>) {
    if(event.button!==0||!event.isPrimary)return;
    dragged.current=false;
    const point=svgPoint(event.currentTarget,event.clientX,event.clientY);
    if(point&&inside(point))gesture.current={id:event.pointerId,x:point.x,y:point.y,clientX:event.clientX,
      clientY:event.clientY,limits,moved:false};
  }
  function onPointerMove(event:PointerEvent<SVGSVGElement>) {
    const start=gesture.current;
    if(!start||start.id!==event.pointerId)return;
    const point=svgPoint(event.currentTarget,event.clientX,event.clientY);
    if(!point)return;
    if(!start.moved){
      if(Math.hypot(event.clientX-start.clientX,event.clientY-start.clientY)<5)return;
      start.moved=true;
      dragged.current=true;
      event.currentTarget.setPointerCapture(event.pointerId);
      setDragging(true);
    }
    const {x:[xmin,xmax],y:[ymin,ymax]}=start.limits;
    const shiftX=(start.x-point.x)*(xmax-xmin)/width,shiftY=(point.y-start.y)*(ymax-ymin)/height;
    setCustom({projection,limits:{
      x:range(xmin+shiftX,xmax+shiftX,true,start.limits.x),
      y:range(ymin+shiftY,ymax+shiftY,positiveY,start.limits.y),
    }});
  }
  function stop(event:PointerEvent<SVGSVGElement>) {
    if(gesture.current?.id!==event.pointerId)return;
    gesture.current=undefined;
    setDragging(false);
  }
  return {element,limits,zoom,dragging,reset:()=>setCustom(undefined),
    onPointerDown,onPointerMove,onPointerUp:stop,onPointerCancel:stop,
    onPointerLeave:(event:PointerEvent<SVGSVGElement>)=>{if(!gesture.current?.moved)stop(event);},
    wasDragged:()=>{const value=dragged.current;dragged.current=false;return value;}};
}
