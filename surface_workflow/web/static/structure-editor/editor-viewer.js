import {placementGuides} from './placement-guides.js';
import * as T from './vendor/three/build/three.module.min.js';
import {WEAS,Atoms} from './vendor/weas/dist/index.mjs';
import {cart,elementColor,norm,radius,sub} from './core.js';
import {capturePng,styledSegments,trackballControls} from './view-tools.js';
const root=document.querySelector('#root'),loading=document.querySelector('#loading'),box=document.querySelector('#box');
const annotations=document.createElement('div');
annotations.className='annotations';
root.after(annotations);
const send=(type,data={})=>parent.postMessage({channel:'atom-editor',type,...data},location.origin);
let v,avr,scene=null,options={},selection=new Set(),view='iso',boxMode=false,extras=null,shell=null,preview=[],busy=false,pending=null;
let pointer=null,boxStart=null,hasFit=false,renderedEdges=[],cellFrame=null;
let measurementMode='off', angleAtoms=[], measurementLine=null, measurementLabel=null, fixedAtoms=[];
const elementTint=element=>options.elementColors?.[element]||elementColor(element);
const points=()=>scene.atoms.concat(preview.map((a,i)=>({...a,uid:'preview-'+i,preview:true,shift:[0,0,0]})));
function cellPoints(){
  const corners=[];
  for(let k=0;k<8;k++){
    corners.push([0,1,2].map(axis=>scene.cell.reduce((position,row,i)=>
      position+((scene.frameOrigin||scene.repeatOrigin)[i]+((k>>i)&1)*scene.repeat[i])*row[axis],0)));
  }
  return corners;
}
const projectPoint=new T.Vector3();
const labels=[];
let siteButtons=[];
function showSites(markers){
  for(const {button} of siteButtons)button.remove();
  siteButtons=markers.map(({pos,title,blocked,key},index)=>{
    const button=document.createElement('button');
    button.className='desk-marker';
    button.type='button';
    button.textContent=String(index+1);
    button.title=blocked||title;
    button.setAttribute('aria-label',title);
    button.disabled=!!blocked;
    button.onclick=()=>send('site',{key,index});
    annotations.append(button);
    return {button,pos};
  });
  drawAnnotations();
}
function drawAnnotations(){
  if(!v||!scene)return;
  let index=0;
  const occupied=new Set(),halfWidth=root.clientWidth/2,halfHeight=root.clientHeight/2;
  function place(position,label,type){
    const p=projectPoint.fromArray(position).project(v.tjs.camera);
    if(Math.abs(p.x)>1||Math.abs(p.y)>1||Math.abs(p.z)>1)return;
    const x=(1+p.x)*halfWidth,y=(1-p.y)*halfHeight;
    if(type==='fixed'){
      const bucket=Math.floor(x/12)+':'+Math.floor(y/12);
      if(occupied.has(bucket))return;
      occupied.add(bucket);
    }
    let node=labels[index++];
    if(!node){node=document.createElement('span');labels.push(node);annotations.append(node);}
    node.hidden=false;node.className=type;node.textContent=label;
    node.style.transform=`translate(${x+6}px,${y-16}px)`;
  }
  for(const {button,pos} of siteButtons){
    const point=projectPoint.fromArray(pos).project(v.tjs.camera);
    button.hidden=Math.abs(point.z)>1;
    button.style.transform='translate('+((1+point.x)*halfWidth-14)+'px,'+((1-point.y)*halfHeight-14)+'px)';
  }
  if(options.showFixed!==false)for(const atom of fixedAtoms)place(atom.pos,'F','fixed');
  if(measurementLabel)place(measurementLabel.point,measurementLabel.text,'measurement');
  for(let i=index;i<labels.length;i++)labels[i].hidden=true;
}
let guides;
function render(){
  if(!v)return;
  guides?.update(options);
  v.render();
  if(scene){
    drawAnnotations();
    if(researchView)drawAxes();
    guides?.draw(options);
  }
}

let researchView=false, axes;
function drawAxes(){
  if(!scene?.cell||!v)return;
  if(!axes){
    axes=document.createElement('canvas');
    axes.style.cssText='position:absolute;bottom:12px;left:10px;width:74px;height:74px;pointer-events:none;z-index:3';
    axes.width=axes.height=148;
    axes.setAttribute('aria-label','晶格方向 a、b、c');
    root.after(axes);
  }
  const pen=axes.getContext('2d');
  pen.setTransform(2,0,0,2,37,37);
  pen.clearRect(-37,-37,74,74);
  pen.textAlign='center';
  pen.textBaseline='middle';
  pen.font='bold 11px sans-serif';
  pen.lineWidth=2;
  const rotation=v.tjs.camera.quaternion.clone().invert();
  scene.cell.forEach((axis,i)=>{
    const vec=new T.Vector3(...axis).normalize().applyQuaternion(rotation);
    const x=vec.x,y=-vec.y;
    pen.fillStyle=pen.strokeStyle=['#da704d','#138e80','#537ad1'][i];
    pen.beginPath();pen.moveTo(0,0);pen.lineTo(23*x,23*y);pen.stroke();
    pen.beginPath();pen.arc(23*x,23*y,2.5,0,Math.PI*2);pen.fill();
    pen.fillText('abc'[i],31*x,31*y);
  });
}
function fit(){if(!scene||!v)return;const all=points().map(a=>a.pos).concat((scene.boundaryBonds||[]).map(b=>b.end));if(options.cell||!all.length)all.push(...cellPoints());if(options.showAxes)all.push([0,0,0]);if(guides?.point)all.push(guides.point);const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];for(const p of all)p.forEach((x,k)=>{lo[k]=Math.min(lo[k],x);hi[k]=Math.max(hi[k],x);});const center=lo.map((x,k)=>(x+hi[k])/2);
  const latticeAxis=['a','b','c'].indexOf(view);
  const direction=latticeAxis>=0?scene.cell[latticeAxis]:view==='x'?[1,0,0]:view==='y'?[0,-1,0]:view==='z'?[0,0,1]:view==='top'?(options.normal||[0,0,1]):[1.35,-1.8,1.25];
  const d=new T.Vector3(...direction).normalize(),up=new T.Vector3(...(view==='z'||view==='top'?[0,1,0]:[0,0,1]));if(Math.abs(d.dot(up))>.98)up.set(1,0,0);
  const right=new T.Vector3().crossVectors(d,up).normalize(),vertical=new T.Vector3().crossVectors(right,d).normalize(),c=new T.Vector3(...center),aspect=root.clientWidth/root.clientHeight;
  let extent=1,half=1;for(const p of all){const q=new T.Vector3(...p).sub(c);extent=Math.max(extent,q.length());half=Math.max(half,Math.abs(q.dot(vertical)),Math.abs(q.dot(right))/aspect);}half=half*1.12+.5;
  // Allow room for the floating controls even on short laptop screens.
  if(researchView)half*=1+Math.max(0, 130/Math.max(300,root.clientHeight)-.075);
  const camera=v.tjs.camera;camera.up.copy(vertical);camera.position.copy(c).addScaledVector(d,extent*4);v.tjs.controls.target.copy(c);camera.left=-half*aspect;camera.right=half*aspect;camera.top=half;camera.bottom=-half;camera.near=.01;camera.far=Math.max(10000,extent*10);camera.zoom=1;camera.lookAt(c);camera.updateProjectionMatrix();v.tjs.controls.update();hasFit=true;render();
}
function disposeExtra(){if(extras){v.tjs.scene.remove(extras);extras.traverse(o=>{if(o.isInstancedMesh)o.dispose();o.geometry?.dispose();o.material?.dispose();});extras=null;}shell=null;cellFrame=null;measurementLine=null;}
function makeCell(){
  if(cellFrame){extras.remove(cellFrame);cellFrame.geometry.dispose();cellFrame.material.dispose();cellFrame=null;}
  if(!options.cell||!extras)return;
  const corners=cellPoints(),positions=[];
  for(let k=0;k<8;k++)for(let axis=0;axis<3;axis++)if(!(k&(1<<axis)))positions.push(...corners[k],...corners[k|(1<<axis)]);
  const scale=Math.max(...scene.cell.map((vector,axis)=>Math.hypot(...vector)*scene.repeat[axis]));
  cellFrame=styledSegments(positions,{color:options.cellColor||'#526e7b',style:options.cellStyle,scale,opacity:.9});
  extras.add(cellFrame);
}
function drawBoundaryBonds(){
  const bonds=scene.boundaryBonds;
  if(!bonds?.length)return;
  const geometry=new T.CylinderGeometry(1,1,1,12);
  const material=options.material==='Phong'?new T.MeshPhongMaterial():new T.MeshStandardMaterial({roughness:.5});
  const mesh=new T.InstancedMesh(geometry,material,2*bonds.length);
  mesh.name='boundary-bonds';
  const axis=new T.Vector3(0,1,0),start=new T.Vector3(),end=new T.Vector3(),delta=new T.Vector3();
  const helper=new T.Object3D(),color=new T.Color();
  let index=0;
  for(const bond of bonds){
    const atom=scene.atoms[bond.i];
    start.fromArray(atom.pos);end.fromArray(bond.end);
    delta.subVectors(end,start);
    const length=delta.length();
    if(length<1e-8)continue;
    helper.quaternion.setFromUnitVectors(axis,delta.multiplyScalar(1/length));
    helper.scale.set(options.bondWidth,length/2,options.bondWidth);
    for(const [fraction,element] of [[.25,atom.elem],[.75,bond.element]]){
      helper.position.lerpVectors(start,end,fraction);
      helper.updateMatrix();
      mesh.setMatrixAt(index,helper.matrix);
      mesh.setColorAt(index++,color.set(elementTint(element)));
    }
  }
  mesh.count=index;
  extras.add(mesh);
}
function measurement(text='',segments=[],label=null){
  measurementLabel=label;
  if(measurementLine){
    extras.remove(measurementLine);
    measurementLine.geometry.dispose();
    measurementLine.material.dispose();
    measurementLine=null;
  }
  if(segments.length&&extras){
    measurementLine=styledSegments(segments.flat(),{color:'#8d4285',style:'solid'});
    measurementLine.material.depthTest=false;
    measurementLine.renderOrder=10;
    extras.add(measurementLine);
  }
  send('measurement',{text});
  render();
}
const atomLabel=atom=>(atom.id===undefined?atom.elem:`#${atom.id+1} ${atom.elem}`)+
  (atom.shift?.some(Boolean)?` [${atom.shift.join(',')}]`:'');
function measureBond(ray, rect, atomDepth){
  const start=new T.Vector3(),end=new T.Vector3(),onRay=new T.Vector3(),onBond=new T.Vector3();
  const camera=v.tjs.camera;
  const tolerance=Math.max(options.bondWidth, 5*(camera.top-camera.bottom)/(rect.height*camera.zoom));
  let nearest=null,depth=atomDepth+(options.bondWidth||0);
  const consider=(from,to)=>{
    start.fromArray(from.pos);
    end.fromArray(to.pos);
    const distance=ray.distanceSqToSegment(start,end,onRay,onBond);
    if(distance>tolerance*tolerance)return;
    const along=ray.origin.distanceTo(onRay);
    if(along<depth){depth=along;nearest=[from,to];}
  };
  for(const {i,j} of scene.edges)consider(scene.atoms[i],scene.atoms[j]);
  for(const bond of scene.boundaryBonds||[]){
    const atom=scene.atoms[bond.i];
    const shift=atom.shift.map((value,i)=>value+bond.shift[i]);
    consider(atom,{id:bond.endId,elem:bond.element,pos:bond.end,shift});
  }
  if(nearest){
    const [a,b]=nearest;
    if(b.id===undefined){
      // Older sessions provide a clipped endpoint without its record index.
      const base=sub(b.pos,cart(b.shift,scene.cell));
      b.id=scene.atoms.slice(0,scene.baseCount).find(atom=>atom.elem===b.elem&&norm(sub(atom.pos,base))<1e-6)?.id;
    }
    const length=new T.Vector3(...a.pos).distanceTo(new T.Vector3(...b.pos));
    const text=`${length.toFixed(4)} Å`;
    measurement(`${atomLabel(a)} – ${atomLabel(b)} · ${text}`,[a.pos,b.pos],
      {point:a.pos.map((x,i)=>(x+b.pos[i])*.5),text});
  }else measurement('未点中连键。请点击两个原子之间的键棒。');
}
function measureAngle(atom){
  if(!atom||atom.preview)return;
  if(angleAtoms.length===3)angleAtoms=[];
  if(angleAtoms.includes(atom))return;
  angleAtoms.push(atom);
  const labels=angleAtoms.map(atomLabel).join(' – ');
  if(angleAtoms.length<3){
    measurement(`${labels} · ${angleAtoms.length===1?'请选择顶点 B':'请选择第三个原子 C'}`,
      angleAtoms.length===2?angleAtoms.map(a=>a.pos):[]);
    return;
  }
  const [a,b,c]=angleAtoms;
  const origin=new T.Vector3(...b.pos);
  const left=new T.Vector3(...a.pos).sub(origin),right=new T.Vector3(...c.pos).sub(origin);
  if(Math.min(left.lengthSq(),right.lengthSq())<1e-16){
    measurement('所选点重合，无法测量键角。');
    return;
  }
  const angle=T.MathUtils.radToDeg(left.angleTo(right));
  const text=`${angle.toFixed(3)}°`;
  measurement(`${labels} · ${text}（顶点 ${atomLabel(b)}）`,[a.pos,b.pos,b.pos,c.pos],{point:b.pos,text});
}
function saveCamera(){
  if(!hasFit)return;
  const c=v.tjs.camera;
  send('camera',{camera:{position:c.position.toArray(),up:c.up.toArray(),target:v.tjs.controls.target.toArray(),zoom:c.zoom,
    left:c.left,right:c.right,top:c.top,bottom:c.bottom,near:c.near,far:c.far}});
}
function highlight(){if(!scene||!avr?.atomManager?.meshes?.atom)return;if(shell){extras.remove(shell);shell.geometry.dispose();shell.material.dispose();shell=null;}const selected=points().filter(a=>!a.preview&&selection.has(a.uid));if(selected.length){shell=new T.InstancedMesh(new T.SphereGeometry(1,18,12),new T.MeshBasicMaterial({color:'#e8b954',side:T.BackSide}),selected.length);const dummy=new T.Object3D();selected.forEach((a,i)=>{dummy.position.set(...a.pos);dummy.scale.setScalar((a.radius||radius(a.elem))*options.atomScale+.055);dummy.updateMatrix();shell.setMatrixAt(i,dummy.matrix);});shell.instanceMatrix.needsUpdate=true;extras.add(shell);}render();}
async function update(data){busy=true;const start=performance.now();try{
  researchView=!!data.research;
  scene=data.scene;options=data.options;preview=data.preview||[];selection=new Set(data.selection||[]);view=data.view||view;
  measurementLabel=null;
  fixedAtoms=scene.atoms.filter(atom=>atom.flags?.some(flag=>flag===false));
  v.tjs.controls.sensitivity=options.rotateSpeed||1;
  renderedEdges=scene.edges.slice();const anchorIndex=new Map(scene.atoms.slice(0,scene.baseCount).map((a,i)=>[a.uid,i]));
  preview.forEach((a,k)=>{const previous=preview[k-1],j=scene.atoms.length+k,i=a.elem==='H'&&previous?.elem==='O'&&previous.anchor===a.anchor?j-1:anchorIndex.get(a.anchor);if(i!==undefined)renderedEdges.push({i,j});});
  const all=points(),atoms=new Atoms({symbols:all.map(a=>a.elem),positions:all.map(a=>a.pos.slice()),cell:[[0,0,0],[0,0,0],[0,0,0]],pbc:[false,false,false]});
  const draw=avr.drawModels;avr.drawModels=()=>{};try{avr.updateAtoms([atoms]);}finally{avr.drawModels=draw;}
  avr.beginUpdate();avr._syncingState=true;try{avr.modelStyle=1;avr.atomScale=options.atomScale;avr.materialType=options.material||'Standard';avr.backgroundColor=options.background;}finally{avr._syncingState=false;}
  avr._atomScales=all.map(()=>options.atomScale);avr._modelSticks=all.map(()=>1);avr._modelPolyhedras=all.map(()=>0);avr._selectedAtomsIndices=[];
  for(const [e,s] of Object.entries(avr.atomManager.settings)){s.radius=all.find(a=>a.elem===e)?.radius||radius(e);s.color=elementTint(e);}
  const symbols=[...new Set(all.map(a=>a.elem))];avr.bondManager.settings={};for(const a of symbols)for(const b of symbols)avr.bondManager.addSetting({specie1:a,specie2:b,min:0,max:1e6,color1:elementTint(a),color2:elementTint(b),type:0});
  avr.bondManager.bondRadius=options.bondWidth;avr.bondManager.hideLongBonds=false;avr.bondManager.showOutBoundaryBonds=true;avr.endUpdate({redraw:false});avr.drawModels();
  const mesh=avr.atomManager.meshes.atom;
  all.forEach((a,i)=>{
    const color=a.preview?'#70bd90':options.atomColors?.[a.uid]||options.elementColors?.[a.elem]||
      (options.changes&&a.new?'#79adca':options.changes&&(a.moved||a.replaced)?'#c9906f':null);
    if(color)mesh.setColorAt(i,new T.Color(color));
  });if(mesh?.instanceColor)mesh.instanceColor.needsUpdate=true;
  v.tjs.scene.background=new T.Color(options.background);disposeExtra();extras=new T.Group();v.tjs.scene.add(extras);makeCell();drawBoundaryBonds();highlight();
  angleAtoms=[];
  if(measurementMode!=='off')send('measurement',{text:''});
  if(data.resetCamera||!hasFit){fit();if(data.camera){const c=data.camera;v.tjs.camera.position.fromArray(c.position);v.tjs.camera.up.fromArray(c.up);v.tjs.controls.target.fromArray(c.target);for(const k of ['zoom','left','right','top','bottom','near','far'])if(Number.isFinite(c[k]))v.tjs.camera[k]=c[k];
    if(researchView){
      const cam=v.tjs.camera;
      cam.right=cam.top*root.clientWidth/Math.max(1,root.clientHeight);
      cam.left=-cam.right;
    }
    v.tjs.camera.updateProjectionMatrix();v.tjs.controls.update();}}render();loading.hidden=true;
  if(researchView)send('elements',{colors:symbols.map(symbol=>[symbol,elementTint(symbol)])});
  const boundaryBonds=scene.boundaryBonds?.length||0;
  send('rendered',{ms:performance.now()-start,atoms:scene.displayCount??all.length,images:scene.ghostCount||0,
    bonds:scene.edges.length+boundaryBonds,boundaryBonds});
}catch(e){console.error(e);loading.hidden=false;loading.textContent='WEAS 显示失败：'+e.message;send('error',{error:e.message});}finally{busy=false;if(pending){const next=pending;pending=null;update(next);}}}

window.addEventListener('message',e=>{if(e.source!==parent||e.origin!==location.origin||e.data?.channel!=='atom-editor')return;const d=e.data;
  if(d.type==='desk-sites')showSites(d.markers);
  if(d.type==='update'){if(!v||busy)pending=d;else update(d);}
  if(d.type==='selection'){selection=new Set(d.ids);highlight();}
  if(d.type==='measure-mode'){
    measurementMode=d.mode;
    angleAtoms=[];
    measurement();
  }
  if((d.type==='box-mode'||d.type==='measure-mode')&&v){
    if(d.type==='box-mode')boxMode=d.enabled;
    v.tjs.controls.enabled=!boxMode;
    v.tjs.renderers.MainRenderer.renderer.domElement.style.cursor=boxMode||measurementMode!=='off'?'crosshair':'grab';
  }
  if(d.type==='placement'&&guides){
    guides.set(d.candidate);
    if(scene)render();
  }
  if(d.type==='pan'&&v)v.tjs.controls.panMode=!!d.enabled;
  if(d.type==='zoom'&&hasFit){
    const camera=v.tjs.camera;
    camera.zoom=T.MathUtils.clamp(camera.zoom*(d.increase?1.2:1/1.2),.15,30);
    camera.updateProjectionMatrix();
    render();
    saveCamera();
  }
  if(d.type==='view'){view=d.view;fit();saveCamera();}
  if(d.type==='appearance'&&scene){Object.assign(options,d.options);v.tjs.controls.sensitivity=options.rotateSpeed||1;makeCell();render();}
  if(d.type==='png'&&scene){
    guides.capture(()=>capturePng(v.tjs.renderers.MainRenderer.renderer,render,d.longSide)).then(result=>send('png',result))
      .catch(error=>send('png-error',{error:error.message}));
  }
});
// Block native edit shortcuts: all structural changes must pass through ASE and the POSCAR ledger.
root.addEventListener('dblclick',event=>{
  if(measurementMode!=='off'||!scene||!avr?.atomManager?.meshes?.atom)return;
  const rect=root.getBoundingClientRect(),ray=new T.Raycaster();
  ray.setFromCamera(new T.Vector2((event.clientX-rect.left)*2/rect.width-1,1-(event.clientY-rect.top)*2/rect.height),v.tjs.camera);
  const hit=ray.intersectObject(avr.atomManager.meshes.atom,false)[0],atom=hit&&points()[hit.instanceId];
  if(atom&&!atom.preview)send('center',{uid:atom.uid});
});
window.addEventListener('keydown',e=>{
  e.stopImmediatePropagation();
  if(e.key==='Escape'){
    if(researchView)send('escape');
    if(measurementMode!=='off'){angleAtoms=[];measurement();}
    else send('select',{ids:[],mode:'set'});
  }
  if(measurementMode!=='off')return;
  if((e.ctrlKey||e.metaKey)&&e.key.toLowerCase()==='z'){e.preventDefault();send('shortcut',{action:e.shiftKey?'redo':'undo'});}
  if(e.key==='Delete'){e.preventDefault();send('shortcut',{action:'delete'});}
},true);
window.addEventListener('pointerdown',e=>{if(e.button!==0||e.target.closest?.('.desk-marker'))return;pointer={x:e.clientX,y:e.clientY,ctrl:e.ctrlKey||e.metaKey,shift:e.shiftKey};if(boxMode){boxStart=pointer;v.tjs.controls.enabled=false;e.preventDefault();e.stopImmediatePropagation();box.style.display='block';box.style.left=e.clientX+'px';box.style.top=e.clientY+'px';box.style.width='0';box.style.height='0';root.setPointerCapture(e.pointerId);}},true);
window.addEventListener('pointermove',e=>{if(pointer&&Math.hypot(e.clientX-pointer.x,e.clientY-pointer.y)>=4)pointer.dragged=true;if(!boxStart)return;box.style.left=Math.min(boxStart.x,e.clientX)+'px';box.style.top=Math.min(boxStart.y,e.clientY)+'px';box.style.width=Math.abs(e.clientX-boxStart.x)+'px';box.style.height=Math.abs(e.clientY-boxStart.y)+'px';e.stopImmediatePropagation();},true);
window.addEventListener('pointercancel',()=>{
  if(boxStart)box.style.display='none';
  boxStart=null;pointer=null;
},true);
window.addEventListener('pointerup',e=>{
  if(e.button!==0||!pointer||!scene)return;
  const rect=root.getBoundingClientRect();
  if(boxStart){
    const loX=Math.min(boxStart.x,e.clientX)-rect.left,hiX=Math.max(boxStart.x,e.clientX)-rect.left;
    const loY=Math.min(boxStart.y,e.clientY)-rect.top,hiY=Math.max(boxStart.y,e.clientY)-rect.top,ids=new Set();
    for(const a of scene.atoms){
      const p=new T.Vector3(...a.pos).project(v.tjs.camera),x=(p.x+1)*rect.width/2,y=(1-p.y)*rect.height/2;
      if(p.z>=-1&&p.z<=1&&x>=loX&&x<=hiX&&y>=loY&&y<=hiY)ids.add(a.uid);
    }
    send('select',{ids:[...ids],mode:boxStart.shift?'add':'set'});
    boxStart=null;box.style.display='none';e.preventDefault();e.stopImmediatePropagation();
  }else if(!pointer.dragged&&Math.hypot(e.clientX-pointer.x,e.clientY-pointer.y)<4&&avr.atomManager.meshes.atom){
    const mouse=new T.Vector2((e.clientX-rect.left)/rect.width*2-1,-(e.clientY-rect.top)/rect.height*2+1),ray=new T.Raycaster();
    ray.setFromCamera(mouse,v.tjs.camera);
    const hit=ray.intersectObject(avr.atomManager.meshes.atom,false)[0],atom=hit&&points()[hit.instanceId];
    if(measurementMode==='bond')measureBond(ray.ray,rect,hit?.distance??Infinity);
    else if(measurementMode==='angle')measureAngle(atom);
    else if(atom&&!atom.preview)send('select',{ids:[atom.uid],mode:pointer.ctrl?'toggle':pointer.shift?'add':'set'});
    else if(!pointer.ctrl&&!pointer.shift)send('select',{ids:[],mode:'set'});
  }
  pointer=null;
},true);



try{
 v=new WEAS({domElement:root,atoms:[new Atoms({symbols:['Cu'],positions:[[0,0,0]],cell:[[0,0,0],[0,0,0],[0,0,0]],pbc:[false,false,false]})],guiConfig:{controls:{enabled:false},buttons:{enabled:false},timeline:{enabled:false},atomLegend:{enabled:false},meshLegend:{enabled:false}},viewerConfig:{modelStyle:1,atomScale:.48,backgroundColor:'#f5f7f8',continuousUpdate:false,autoResetCameraOnAtomsUpdate:false,cellSettings:{showCell:false,showAxes:false},bondSettings:{hideLongBonds:false,showHydrogenBonds:false,showOutBoundaryBonds:true}}});
 avr=v.avr;avr.bondManager.buildNeighborList=function(){this.buildBondDict();const map={};for(const b of renderedEdges)(map[b.i]??=[]).push([b.j,[0,0,0]]);this.viewer.neighbors={map,list:[]};};
 guides=placementGuides(root,v.tjs,render);
 v.tjs.controls.dispose();
 v.tjs.controls=trackballControls(v.tjs.camera,v.tjs.renderers.MainRenderer.renderer.domElement,render,saveCamera);
 v.tjs.scene.traverse(o=>{if(o.isAmbientLight){o.color.set('#ffffff');o.intensity=.9;}if(o.isDirectionalLight)o.intensity=2.4;});
 window.addEventListener('pagehide',()=>{avr.pause?.();guides?.dispose();disposeExtra();v.tjs.controls.dispose?.();v.tjs.scene.traverse(o=>{o.geometry?.dispose();const materials=Array.isArray(o.material)?o.material:[o.material];materials.forEach(m=>m?.dispose());});for(const entry of Object.values(v.tjs.renderers)){entry.renderer?.dispose?.();entry.renderer?.forceContextLoss?.();}});
 window.__editorViewer={v,get scene(){return scene;},get preview(){return preview;},get selection(){return [...selection];},get boxMode(){return boxMode;},get boxStart(){return boxStart;},get pointer(){return pointer;},project(uid){const a=scene.atoms.find(a=>a.uid===uid),p=new T.Vector3(...a.pos).project(v.tjs.camera);return {x:(p.x+1)*root.clientWidth/2,y:(1-p.y)*root.clientHeight/2,z:p.z};}};
 send('ready');if(pending){const data=pending;pending=null;update(data);}
}catch(e){console.error(e);loading.textContent='无法初始化 WEAS：'+e.message;send('error',{error:e.message});}
