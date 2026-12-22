export type UV=[number,number];
export type AsuOperation={name:string;matrix:[UV,UV];translation:UV};
type Fragment=UV[];
export type AsuGeometry={
  polygon_frac:UV[];
  variants?:{operation:string;display_fragments?:Fragment[];polygon_frac:UV[]}[];
};

const tolerance=1e-9;
function clip(polygon:Fragment,axis:0|1,bound:number,direction:number):Fragment{
  const output:Fragment=[];
  for(let index=0;index<polygon.length;index++){
    const first=polygon[index],second=polygon[(index+1)%polygon.length];
    const a=direction*(first[axis]-bound),b=direction*(second[axis]-bound);
    if(a>=0)output.push(first);
    if((a<0)!==(b<0)){
      const t=a/(a-b);
      output.push([first[0]+t*(second[0]-first[0]),first[1]+t*(second[1]-first[1])]);
    }
  }
  return output;
}

export function asuFragmentArea(polygon:Fragment){
  return Math.abs(polygon.reduce((sum,[u,v],i)=>{
    const [nextU,nextV]=polygon[(i+1)%polygon.length];
    return sum+u*nextV-v*nextU;
  },0))/2;
}

export function periodicAsuFragments(polygon:Fragment):Fragment[]{
  if(polygon.length<3)return [];
  const uValues=polygon.map(point=>point[0]),vValues=polygon.map(point=>point[1]);
  const fragments:Fragment[]=[];
  for(let u=Math.floor(Math.min(...uValues));u<Math.ceil(Math.max(...uValues));u++){
    for(let v=Math.floor(Math.min(...vValues));v<Math.ceil(Math.max(...vValues));v++){
      const tile=polygon.map(([x,y]):UV=>[x-u,y-v]);
      const piece=clip(clip(clip(clip(tile,0,0,1),0,1,-1),1,0,1),1,1,-1);
      if(piece.length>=3&&asuFragmentArea(piece)>tolerance)fragments.push(piece);
    }
  }
  return fragments;
}

export function displayedAsu(asu:AsuGeometry|undefined,operations:AsuOperation[]){
  const polygon=asu?.polygon_frac||[];
  const representative=periodicAsuFragments(polygon);
  const seen=new Set<string>();
  const variants=operations.flatMap(({name,matrix,translation})=>{
    if(!representative.length)return [];
    const [x,y]=matrix;
    const transformed=polygon.map(([u,v]):UV=>[x[0]*u+x[1]*v+translation[0],y[0]*u+y[1]*v+translation[1]]);
    // Keep vertices together under a single periodic translation before clipping.
    const center=([0,1] as const).map(axis=>Math.floor(transformed.reduce((sum,point)=>sum+point[axis],0)/transformed.length+tolerance));
    const normalized=transformed.map(([u,v]):UV=>[u-center[0],v-center[1]]);
    const key=normalized.map(point=>point.map(value=>Math.round(value/tolerance)).join(',')).sort().join(';');
    if(seen.has(key))return [];
    seen.add(key);
    return [{operation:name,fragments:periodicAsuFragments(normalized)}];
  });
  return {representative,variants:variants.length?variants:(asu?.variants||[]).map(item=>({
    operation:item.operation,fragments:item.display_fragments?.length?item.display_fragments:periodicAsuFragments(item.polygon_frac),
  }))};
}

export function insideAsuFragment([u,v]:UV,polygon:Fragment){
  let inside=false;
  for(let i=0;i<polygon.length;i++){
    const [x,y]=polygon[i],[endX,endY]=polygon[(i+1)%polygon.length];
    const dx=endX-x,dy=endY-y,du=u-x,dv=v-y;
    const squared=dx*dx+dy*dy;
    const along=du*dx+dv*dy;
    if(squared>tolerance*tolerance&&Math.abs(dx*dv-dy*du)<=tolerance*Math.sqrt(squared)&&
      along>=-tolerance&&along<=squared+tolerance)return true;
    if((y>v)!==(endY>v)&&u<x+dx*(v-y)/dy)inside=!inside;
  }
  return inside;
}
