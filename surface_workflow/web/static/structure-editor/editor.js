import {add,cart,dot,elementColor,norm,reciprocal,sub} from './core.js';
import {placementPanel} from './placement-panel.js';
import {setupResearchLayout} from './research-layout.js';
import {showPeriodicTable} from './periodic-table.js';
const $=id=>document.getElementById(id),viewer=$('viewer');
const context=new URLSearchParams(location.search),projectId=context.get('project');
const desk=context.get('desk')==='1';
const integrated=desk&&context.get('inline')==='1';
let deskSites=[],panelName='',deskCamera=null;
function notifyDesk(type,data={}){
  if(integrated)parent.postMessage({channel:'surfacekit-editor',session:state.session,type,...data},location.origin);
}
function drawDeskSites(){
  if(!integrated||!ready||!state.atoms)return;
  const visible=!cellPreview && state.report.byteIdentical && scene?.repeat?.every(n=>n===1);
  const markers=[];
  if(visible&&deskSites.length){
    const top=state.atoms.reduce((z,a)=>Math.max(z,a.pos[2]),-Infinity);
    const origin=scene.frameOrigin||scene.repeatOrigin||[0,0,0];
    for(const item of deskSites){
      const [u,v]=item.xy.map((x,i)=>x-Math.floor(x-origin[i]));
      const pos=[0,1].map(i=>u*state.cell[0][i]+v*state.cell[1][i]);
      pos.push(top+item.height);
      markers.push({...item,pos});
    }
  }
  send('desk-sites',{markers});
}
function syncDeskAtoms(){
  if(!integrated||!state.atoms)return;
  const counts={};
  for(const a of state.atoms)counts[a.elem]=(counts[a.elem]||0)+1;
  notifyDesk('desk-atoms',{counts,sites:state.atoms.slice(0,2000).map(a=>[a.elem,...a.pos,a.flags?.some(f=>!f)||false])});
}

const researchId=context.get('research') || (desk?'desk':null);
function reportDesk(){
  if(desk&&state.atoms)parent.postMessage({channel:'surfacekit-editor',type:'desk',session:state.session,
    revision:state.revision,atoms:state.atoms.length,busy,derived:!!cellPreview,changed:!state.report.byteIdentical},location.origin);
}
const workflow=context.get('workflow');
const snapshot=context.get('snapshot');
const surfaceSnapshot=context.get('surface_snapshot')==='1';
const showCellForms=!snapshot&&(['02','03'].includes(workflow)||(!workflow&&context.get('mp')==='1'));
const cellNames={input:'输入晶胞',primitive:'原胞',conventional:'惯用晶胞',surface:'输入 a/b 平面'};
const cellButtons=[...document.querySelectorAll('[data-cell]')];
let crystalInfo=null, cellPreview=null, zoneChoices=[];
$('cell-forms').hidden=!showCellForms;
let state={session:context.get('session'),revision:Number(context.get('revision'))},scene=null,selection=new Set(),preview=null,ready=false,resetPending=true,busy=false,page=0,onlySelected=false,exportData=null,sceneRequest=0,readOnly=false;
let placement;
let hasLattice=true, originalAvailable=true;
const pageSize=35;
let display={atomScale:.48,bondWidth:.10,material:'Standard',background:'#f5f7f8',cell:true,changes:false,
  showFixed:true,showAxes:true,elementColors:{},atomColors:{},
  cellColor:'#526e7b',cellStyle:'solid',rotateSpeed:1,pngSize:0},cameraState=null;
let bondOptions={show:true,mode:'radii',factor:1.15,min:.4,max:2.8,rules:{}};
let crystalRevision=null, bzRequest=0, bzViewer=null;
const defaultZoneStyle={fillColor:'#54a899',opacity:.28,lineColor:'#166759',lineStyle:'solid',labels:true,labelBackground:true,pngSize:0};
let zoneStyles={surface:{...defaultZoneStyle},volume:{...defaultZoneStyle}};
const zoneStyleKey=()=>$('bz-basis').value==='surface'?'surface':'volume';
const repeatInputs=['a','b','c'].map(axis=>$('repeat-'+axis));
const moveButtons=[...document.querySelectorAll('[data-move]')];
const measurementHints={off:'',bond:'点击画面中的连键。距离按当前显示的周期像计算。',angle:'依次点击 A、B、C，第二个原子 B 为顶点。'};
const hasGeometryTools=()=>Object.hasOwn(scene||{},'vacuumAxis');
let surfaceGeometry=false;
const isSurface=()=>surfaceSnapshot || context.get('surface_slab')==='1' || surfaceGeometry;
const mutationButtons=['load-sample','replace-btn','delete-btn','add-btn','translate-btn','position-btn','rotate-btn','flags-btn','pass-preview-btn','pass-apply','undo','redo'];
function status(message,error=false){
  const output=$('status');
  output.classList.toggle('error',error);
  if(researchId){
    output.classList.remove('notice');
    if(!error&&message!=='可编辑')requestAnimationFrame(()=>output.classList.add('notice'));
  }
  $('status').lastElementChild.textContent=message;if(error&&$('export-dialog').open&&$('save-error'))$('save-error').textContent=message;if(error&&$('view-settings-dialog').open)$('display-settings-error').textContent=message;}
function setBusy(value){busy=value;reportDesk();document.body.classList.toggle('busy',value);for(const id of [...mutationButtons,'bond-update'])$(id).disabled=value;updateDisabled();if(!value)placement?.refresh();}
function updateDisabled(){if(!state?.atoms)return;$('undo').disabled=busy||!state.undo.length;$('redo').disabled=busy||!state.redo.length;$('pass-apply').disabled=busy||!preview?.atoms.length;$('flags-btn').disabled=busy||!state.selective;if(readOnly||cellPreview)for(const id of mutationButtons)$(id).disabled=true;
  for(const button of [...moveButtons,$('translate-btn'),$('position-btn')]){
    button.disabled=busy||readOnly||Boolean(cellPreview)||selection.size===0||(button.id==='position-btn'&&selection.size!==1);
  }
  $('add-estimate').disabled=busy||readOnly||Boolean(cellPreview);
  updateCellControls();
}
async function api(path,data={}){const response=await fetch(`/api/projects/${encodeURIComponent(projectId)}/structure-editor/`+path.replace('/api/',''),{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({session:state?.session,revision:state?.revision,...(workflow==='05'&&{drop_empty_groups:true}),...data})});const result=await response.json();if(!response.ok)throw new Error(result.detail||'结构编辑接口调用失败；草稿保留');return result;}
async function run(fn){if(busy)return;setBusy(true);try{return await fn();}catch(e){console.error(e);status(e.message,true);}finally{setBusy(false);}}
function send(type,data={}){viewer.contentWindow?.postMessage({channel:'atom-editor',type,...data},location.origin);}
function renderScene(reset=false){
  placement?.refresh();
  resetPending ||= reset;
  if(!ready||!scene||!state?.atoms)return;
  if(integrated){
    const images=$('desk-images');
    images.disabled=!!cellPreview;
    images.setAttribute('aria-pressed',String(!cellPreview&&['faces','images'].includes(bondOptions.boundary)));
    notifyDesk('image-count',{count:cellPreview?0:scene.ghostCount||0});
  }
  drawDeskSites();
  if(cellPreview){
    send('update',{research:!!researchId,scene:cellPreview.scene,options:{...display,normal:state.normal},selection:[],preview:[],
      resetCamera:resetPending,view:$('view').value});
    resetPending=false;
    return;
  }
  const byId=new Map(state.atoms.map(a=>[a.uid,a]));
  const augmented={...scene,atoms:scene.atoms.map(a=>{
    const atom=byId.get(a.uid);
    return {...a,new:atom?.new,moved:atom?.moved,replaced:atom?.replaced,flags:atom?.flags};
  })};
  const base=new Map(scene.atoms.slice(0,scene.baseCount).map(a=>[a.uid,a.pos]));
  const candidates=(preview?.atoms||[]).map(a=>{
    const drawn=base.get(a.anchor), original=byId.get(a.anchor)?.pos;
    return drawn&&original?{...a,pos:a.pos.map((value,axis)=>value+drawn[axis]-original[axis])}:a;
  });
  send('update',{research:!!researchId,scene:augmented,options:{...display,cell:hasLattice&&display.cell,normal:state.normal},selection:[...selection],preview:candidates,
    resetCamera:resetPending,view:$('view').value,camera:cameraState});
  resetPending=false;
}
function accept(result,newDocument=false){
  if(newDocument)cameraState=integrated?deskCamera:result.view?.camera||null;
  state=result.state;scene=result.scene;readOnly=result.editable===false;preview=null;selection=new Set([...selection].filter(uid=>state.atoms.some(a=>a.uid===uid)));
  hasLattice=result.has_lattice!==false;
  surfaceGeometry=hasLattice&&(hasGeometryTools()?scene.vacuumAxis==='c':hasLegacySurfaceVacuum());
  originalAvailable=result.original_available!==false;
  document.body.classList.toggle('readonly-structure',readOnly);
  document.body.classList.toggle('without-lattice',!hasLattice);
  document.body.classList.toggle('lattice-outline',!state.atoms.length);
  $('cell-forms').hidden=!showCellForms||!hasLattice||isSurface();
  if(newDocument&&workflow==='05'&&isSurface())$('add-mode').value='surface-top';
  updateAddControls();
  if(readOnly){
    document.querySelector('.intro h1').textContent='查看结构';
    document.querySelector('.intro p').textContent='选择原子，查看坐标与距离。';
    $('close-draft').textContent='关闭预览';
    $('export-btn').textContent='↓ 下载源文件';
    $('export-btn').hidden=!originalAvailable;
  }
  showRepeat(scene.repeat);
  refreshCrystal();
  if(newDocument){selection.clear();page=0;bondOptions=state.bondOptions||{show:true,mode:'radii',factor:1.15,min:.4,max:2.8,rules:{}};syncBondControls();}
  $('file-name').textContent=state.filename;$('coord-mode').textContent=state.coordinateMode;$('ase-badge').textContent='ASE '+state.aseVersion;
  $('structure-title').textContent=state.filename==='POSCAR'?'表面结构工作台':state.filename;
  $('structure-subtitle').textContent=readOnly
    ? `${state.atoms.length} 个原子 · 只读`
    : `原始 ${state.report.originalAtoms} 个原子 · ${state.coordinateMode} 坐标 · 原始晶格与坐标模式保留`;
  updateDisplayMetrics();
  $('flags-help').textContent=state.selective?'只修改已有的 T/F 字段。这些标记用于后续计算，不锁定本页手动编辑。':'原文件没有 Selective dynamics 行；为保留原文件框架，本页不自动插入该行。';
  ['x','y','z'].forEach((k,i)=>$('pbc-'+k).checked=state.pbc[i]);
  const elements=[...new Set(state.atoms.map(a=>a.elem))].sort();const old=$('selection-element').value;$('selection-element').replaceChildren(...elements.map(e=>new Option(e,e)));if(elements.includes(old))$('selection-element').value=old;
  updateGroups();buildPairRules();drawTable();updateSelection();updateIntegrity();updateHistory();updateDisabled();renderScene(newDocument);
  $('preview-info').textContent='候选原子以绿色显示，应用前不修改结构。';
  syncDeskAtoms();
  reportDesk();
  if(researchId)parent.postMessage({channel:'surfacekit-editor',type:'dirty',dirty:!state.report.byteIdentical},location.origin);
  if(result.message)status(result.message);
  window.__editor={get state(){return state;},get scene(){return scene;},get selection(){return [...selection];},get preview(){return preview;},api};
}
function updateIntegrity(){const r=state.report;const lines=[r.latticeTextPreserved?'缩放行与晶格矢量：原文保留':'晶格检查未通过',r.coordinateModePreserved?'坐标模式：原文保留':'坐标模式检查未通过',`未移动原子：${r.unchangedPositionRecords} 个，坐标文本${r.unchangedCoordinateText?'保持不变':'检查未通过'}`,state.selective?'Selective dynamics：保留原有标记':'原文件未启用 Selective dynamics'];if(state.tailKind==='velocities')lines.push('标准离子速度块：按原子 ID 关联');if(state.tailKind==='unsupported')lines.push('含未支持的动态扩展块：仅允许原样导出');$('integrity').replaceChildren(...lines.map(text=>{const li=document.createElement('li');li.textContent=text;return li;}));}
function updateHistory(){$('history-list').replaceChildren(...state.undo.slice(-8).map(label=>{const li=document.createElement('li');li.textContent=label;return li;}));}
function updateGroups(){if(!state)return;const symbol=$('replace-element').value.trim(),previous=$('replace-group').value;$('replace-group').replaceChildren(new Option('自动选择 / 新建元素组',''));for(const g of state.groups.filter(g=>g.symbol===symbol))$('replace-group').append(new Option(`${g.label} · 原元素组 ${+g.id.slice(1)+1}`,g.id));if([...$('replace-group').options].some(o=>o.value===previous))$('replace-group').value=previous;}
let selectionRequest=0;
function updateSelection(){
  const validIds=new Set(state?.atoms.map(a=>a.uid));selection=new Set([...selection].filter(uid=>validIds.has(uid)));
  if(integrated)notifyDesk('desk-selection',{indices:state.atoms.slice(0,2000).flatMap((a,i)=>selection.has(a.uid)?[i]:[])});
  $('selected-count').textContent=selection.size;$('metric-selected').textContent=selection.size;
  const selected=state?.atoms.filter(a=>selection.has(a.uid))||[];
  let text='尚未选择原子';if(selected.length===1){const a=selected[0];const fractional=hasLattice?`\nDirect: ${a.frac.map(x=>x.toFixed(6)).join(', ')}`:'';text=`#${a.index} ${a.elem} · ${a.uid}\nCartesian: ${a.pos.map(x=>x.toFixed(6)).join(', ')}${fractional} Å\n固定标记: ${a.flags?a.flags.map(f=>f?'T':'F').join(' '):'未启用'}`;if(a.flags)['x','y','z'].forEach((k,i)=>$('free-'+k).checked=a.flags[i]);}else if(selected.length){const counts={};selected.forEach(a=>counts[a.elem]=(counts[a.elem]||0)+1);text=`选中 ${selected.length} 个原子\n${Object.entries(counts).map(([e,n])=>e+' × '+n).join('，')}`;}
  $('selection-details').textContent=text;send('selection',{ids:[...selection]});drawTable();
  updateDisabled();
  $('add-estimate-result').textContent='';
  placement?.selectionChanged();
  const request=++selectionRequest,ids=[...selection];
  if(ids.length===2)api('/api/pair',{ids}).then(r=>{
    if(request===selectionRequest)$('selection-details').textContent=`两原子距离 ${r.distance.toFixed(6)} Å\n周期像偏移 [${r.shift.join(', ')}]`;
  }).catch(()=>{});
  if(ids.length===3){
    const numbers=ids.map(id=>'#'+selected.find(atom=>atom.uid===id).index);
    const result=hasGeometryTools()?api('/api/angle',{ids}).then(r=>r.angle):legacyAngle(ids);
    result.then(angle=>{
      if(request===selectionRequest)$('selection-details').textContent=`${numbers.join(' – ')} · 键角 ${angle.toFixed(3)}°\n顶点 ${numbers[1]} · 周期最短像`;
    }).catch(error=>{if(request===selectionRequest)$('selection-details').textContent=error.message;});
  }
}
function setSelection(ids,mode='set'){if(mode==='set')selection=new Set(ids);else if(mode==='add')ids.forEach(id=>selection.add(id));else if(mode==='toggle')ids.forEach(id=>selection.has(id)?selection.delete(id):selection.add(id));updateSelection();}
function filteredAtoms(){const q=$('table-filter').value.trim().toLowerCase();return state?.atoms.filter(a=>(!onlySelected||selection.has(a.uid))&&(!q||a.elem.toLowerCase()===q||String(a.index)===q||a.uid.toLowerCase().includes(q)))||[];}
function drawTable(){if(!state)return;const atoms=filteredAtoms();page=Math.max(0,Math.min(page,Math.ceil(atoms.length/pageSize)-1));const rows=atoms.slice(page*pageSize,(page+1)*pageSize);const fragment=document.createDocumentFragment();for(const atom of rows){const tr=document.createElement('tr');tr.classList.toggle('active',selection.has(atom.uid));const check=document.createElement('input');check.type='checkbox';check.checked=selection.has(atom.uid);check.setAttribute('aria-label',`选择原子 ${atom.index}`);check.addEventListener('change',()=>setSelection([atom.uid],'toggle'));const td=document.createElement('td');td.append(check);tr.append(td);const values=[atom.index,atom.elem,...atom.pos.map(x=>x.toFixed(4)),atom.flags?atom.flags.map(v=>v?'T':'F').join(''):'—',atom.new?'新增':atom.moved?'已移动':atom.replaced?'已替换':'原始'];for(const [i,value] of values.entries()){const cell=document.createElement('td');cell.textContent=value;if(i===1)cell.style.color=elementColor(atom.elem);if(i===6&&(atom.new||atom.moved||atom.replaced))cell.style.color=atom.new?'#6296ad':'#b28962';tr.append(cell);}tr.addEventListener('click',e=>{if(e.target!==check)setSelection([atom.uid],e.ctrlKey||e.metaKey?'toggle':e.shiftKey?'add':'set');});fragment.append(tr);}$('atom-table').replaceChildren(fragment);$('table-info').textContent=`${atoms.length? page*pageSize+1:0}–${Math.min(atoms.length,(page+1)*pageSize)} / ${atoms.length} 条`;$('page-prev').disabled=page===0;$('page-next').disabled=(page+1)*pageSize>=atoms.length;$('select-page').checked=rows.length>0&&rows.every(a=>selection.has(a.uid));}
function switchTab(name){
  document.querySelectorAll('[data-tab]').forEach(button=>{
    const active=button.dataset.tab===name;
    button.classList.toggle('active',active);
    button.setAttribute('aria-pressed',String(active));
    $('panel-'+button.dataset.tab).hidden=!active;
  });
  if(researchId)document.querySelector('aside.controls').scrollTop=0;
}
async function choose(params){await run(async()=>{const r=await api('/api/select',{params});setSelection(r.ids);status(`已选中 ${r.ids.length} 个原子。`);});}
async function operation(action,params={}){if(!readOnly&&!cellPreview)return run(async()=>{
  const previous=action==='add'?new Set(state.atoms.map(atom=>atom.uid)):null;
  const r=await api('/api/operate',{action,params,ids:[...selection]});accept(r);
  if(previous)setSelection(state.atoms.filter(atom=>!previous.has(atom.uid)).map(atom=>atom.uid));
  return true;
});}
function inputVector(prefix){return ['x','y','z'].map(k=>{const v=Number($(prefix+'-'+k).value);if(!Number.isFinite(v))throw new Error('请输入有效数值。');return v;});}
// A running desktop gateway can still have open drafts from an earlier build.
function hasLegacySurfaceVacuum(){
  if(!state.atoms.length)return false;
  const reciprocalVectors=reciprocal(state.cell);
  const gaps=reciprocalVectors.map((direction,axis)=>{
    const points=state.atoms.map(atom=>((atom.frac[axis]%1)+1)%1).sort((a,b)=>a-b);
    let gap=1+points[0]-points.at(-1);
    for(let i=1;i<points.length;i++)gap=Math.max(gap,points[i]-points[i-1]);
    return gap/norm(direction);
  });
  return gaps[2]>=5&&gaps[2]-Math.max(gaps[0],gaps[1])>=1;
}
async function legacyAngle(ids){
  const vertex=state.atoms.find(atom=>atom.uid===ids[1]);
  const endpoints=[ids[0],ids[2]].map(id=>state.atoms.find(atom=>atom.uid===id));
  const cell=state.cell;
  const pairs=await Promise.all(endpoints.map(atom=>api('/api/pair',{ids:[vertex.uid,atom.uid]})));
  const [a,b]=endpoints.map((atom,i)=>add(sub(atom.pos,vertex.pos),cart(pairs[i].shift,cell)));
  const product=norm(a)*norm(b);
  if(product<1e-12)throw new Error('存在重合的周期位置，无法计算键角。');
  return Math.acos(Math.max(-1,Math.min(1,dot(a,b)/product)))*180/Math.PI;
}
let legacyRadii;
async function estimateAddPosition(element,ids){
  if(hasGeometryTools())return api('/api/add-position',{element,ids});
  if(ids.length>1)throw new Error('顶位放置需要恰好一个支撑原子，或清空选择以自动选择。');
  let anchor=state.atoms.find(atom=>atom.uid===ids[0]);
  if(!anchor){
    const highest=state.atoms.reduce((height,atom)=>Math.max(height,atom.height),-Infinity);
    const center=cart([.5,.5,0],state.cell);
    const lateralDistance=atom=>{
      const offset=sub(atom.pos,center);
      return norm(sub(offset,state.normal.map(x=>x*dot(offset,state.normal))));
    };
    for(const atom of state.atoms){
      if(atom.height>=highest-.35&&(!anchor||lateralDistance(atom)<lateralDistance(anchor)))anchor=atom;
    }
  }
  if(!anchor)throw new Error('请选择一个表面支撑原子。');
  if(!legacyRadii){
    const response=await fetch('./ase-covalent-radii.json');
    if(!response.ok)throw new Error('共价半径表加载失败。');
    legacyRadii=await response.json();
  }
  if(!Object.hasOwn(legacyRadii,element))throw new Error('请输入有效元素符号。');
  const length=legacyRadii[element]+anchor.radius;
  return {position:add(anchor.pos,state.normal.map(x=>length*x)),length,support:anchor.elem,index:anchor.index};
}
function updateAddControls(){
  const automatic=$('add-mode').value==='surface-top';
  $('add-vector').hidden=automatic;
  $('add-top').hidden=!automatic;
  $('add-estimate-result').textContent='';
}
function moveParams(values){
  const mode=$('move-mode').value;
  return {mode:mode==='cartesian'?'cartesian':'direct',
    values:mode==='percent'?values.map(value=>value/100):values};
}
function move(action,values){
  const {mode,values:coordinates}=moveParams(values);
  return operation(action,{mode,[action==='translate'?'vector':'position']:coordinates});
}
function updateMoveControls(){
  const mode=$('move-mode').value;
  const axes=mode==='cartesian'?['X','Y','Z']:['a','b','c'];
  $('move-step-label').textContent='单步位移 / '+({cartesian:'Å',direct:'分数',percent:'%'}[mode]);
  $('move-step').value={cartesian:'0.10',direct:'0.01',percent:'1'}[mode];
  const directions=['左','右','后','前','下','上'];
  moveButtons.forEach((button,i)=>button.textContent=`${directions[i]} ${i%2?'+':'−'}${axes[Math.floor(i/2)]}`);
  document.querySelectorAll('[data-move-axis]').forEach((label,i)=>label.textContent=`${axes[i]} / Δ${axes[i]}`);
}
function downloadBytes(data,name,type='application/octet-stream'){const blob=new Blob([data],{type}),url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),3000);}
function fromBase64(text){const value=atob(text);return Uint8Array.from(value,c=>c.charCodeAt(0));}
function toBase64(buffer){const bytes=new Uint8Array(buffer);let binary='';for(let i=0;i<bytes.length;i+=32768)binary+=String.fromCharCode(...bytes.subarray(i,i+32768));return btoa(binary);}
async function loadSample(){await run(async()=>{const result=await api('/api/sample',{kind:$('sample-kind').value,size:Number($('sample-size').value)});accept(result,true);$('structure-title').textContent=$('sample-kind').value==='si111'?'Si(111) · 理想表面示例':'Cu(111) · 理想表面示例';});}
async function importFile(file){await run(async()=>{if(file.size>20*1024*1024)throw new Error('文件超过 20 MB。');if(file.name.toLowerCase().endsWith('.json')){accept(await api('/api/restore-project',{project:JSON.parse(await file.text())}),true);}else{accept(await api('/api/import',{base64:toBase64(await file.arrayBuffer()),filename:file.name}),true);}});}
function enableBondControls(){
  $('factor-field').hidden=$('bond-mode').value!=='radii';
  $('maximum-field').hidden=$('bond-mode').value!=='fixed';
}
function syncBondControls(options=bondOptions){
  $('show-bonds').checked=options.show!==false;
  $('bond-mode').value=options.mode||'radii';
  $('bond-factor').value=options.factor??1.15;
  $('bond-max').value=options.max??2.8;
  $('bond-min').value=options.min??.4;
  $('display-periodic').value=options.periodicMode||'auto';
  $('display-boundary').value=options.boundary||'inside';
  $('frame-origin').value=options.frameOrigin||'input';
  enableBondControls();
}
function buildPairRules(){if(!state)return;const elems=[...new Set(state.atoms.map(a=>a.elem))].sort();const wrap=$('pair-rules');wrap.replaceChildren();for(let i=0;i<elems.length;i++)for(let j=i;j<elems.length;j++){const key=[elems[i],elems[j]].join('-'),old=bondOptions.rules[key],row=document.createElement('div');row.className='pair-rule';const label=document.createElement('label'),check=document.createElement('input');check.type='checkbox';check.checked=old?.enabled!==false;label.append(check,document.createTextNode(key));const lo=document.createElement('input'),hi=document.createElement('input');for(const input of [lo,hi]){input.type='number';input.min='0';input.max='12';input.step='.05';}lo.value=old?.min??bondOptions.min;hi.value=old?.max??(bondOptions.mode==='radii'?Number((bondOptions.factor*(state.atoms.find(a=>a.elem===elems[i]).radius+state.atoms.find(a=>a.elem===elems[j]).radius)).toFixed(3)):bondOptions.max);lo.title=key+' 最小距离';hi.title=key+' 最大距离';lo.setAttribute('aria-label',key+' 最小距离');hi.setAttribute('aria-label',key+' 最大距离');for(const input of [check,lo,hi])input.addEventListener('change',()=>{if(Number(lo.value)>Number(hi.value)){status('元素对的最小距离不能大于最大距离。',true);return;}bondOptions.rules[key]={enabled:check.checked,min:Number(lo.value),max:Number(hi.value)};});row.append(label,lo,hi);wrap.append(row);}}
function showRepeat(repeat){
  repeatInputs.forEach((input,i)=>input.value=repeat[i]);
  $('view-label').textContent=hasLattice
    ? (cellPreview?cellNames[cellPreview.basis]:snapshot||'以输入晶胞为基准')+' · '+repeat.join(' × ')
    : '分子结构';
  const periodic=((cellPreview?.scene||scene).displayPbc||state.pbc).map((on,i)=>on?'abc'[i]:null).filter(Boolean).join(' / ');
  $('display-bond-note').textContent='当前显示周期：'+(periodic||'无')+'。跨界键沿实际周期近邻方向显示。';
}
const bondCount=current=>current.edges.length+(current.boundaryBonds?.length||0);

async function updateBonds(repeat=(cellPreview?.scene||scene)?.repeat){
  if(!scene)return;
  await run(async()=>{
    $('display-settings-error').textContent='';
    const options={...bondOptions,show:$('show-bonds').checked,mode:$('bond-mode').value,
      factor:Number($('bond-factor').value),max:Number($('bond-max').value),min:Number($('bond-min').value),repeat,
      periodicMode:$('display-periodic').value,boundary:$('display-boundary').value,frameOrigin:$('frame-origin').value};
    if(cellPreview){
      const {scene:old,basis}=cellPreview;
      const result=await api('/api/cell-preview',{basis,options});
      cellPreview={basis,scene:result.scene,options};
      showRepeat(result.scene.repeat);
      updateDisplayMetrics();
      renderScene(old.repeat.some((n,i)=>n!==repeat[i])||old.frameOrigin.some((n,i)=>n!==result.scene.frameOrigin[i]));
      $('display-bond-note').textContent=`已显示 ${result.scene.displayCount} 个框内原子，${bondCount(result.scene)} 条几何连线。 `+$('display-bond-note').textContent;
      return;
    }
    const seq=++sceneRequest;
    const pbc=['x','y','z'].map(k=>$('pbc-'+k).checked);
    const sizeChanged=scene.repeat.some((n,i)=>n!==repeat[i]) || options.frameOrigin!==(bondOptions.frameOrigin||'input')
      || options.periodicMode!==(bondOptions.periodicMode||'auto') || options.boundary!==(bondOptions.boundary||'inside');
    const view={...currentView(),camera:sizeChanged?null:cameraState};
    const result=await api('/api/scene',{options,pbc,view});
    if(seq!==sceneRequest)return;
    bondOptions=options;state.pbc=result.pbc;scene=result.scene;preview=null;
    showRepeat(scene.repeat);buildPairRules();$('pass-apply').disabled=true;
    $('preview-info').textContent='连键或周期参数已更新。如需钝化，请重新生成预览。';
    $('metric-bonds').textContent=bondCount(scene).toLocaleString();
    if(sizeChanged){cameraState=null;notifyDesk('camera',{camera:null});}
    renderScene(sizeChanged);
    const note='已显示 '+(scene.displayCount??scene.atoms.length)+' 个框内原子，'+bondCount(scene)+' 条几何连线。';
    status(researchId?'可编辑':note);
    $('display-bond-note').textContent=note+' '+$('display-bond-note').textContent;
  });
}

function updateDisplayMetrics(){
  const current=cellPreview?.scene||scene;
  $('metric-atoms').textContent=current.baseCount.toLocaleString();
  $('metric-bonds').textContent=bondCount(current).toLocaleString();
  $('metric-preserved').textContent=cellPreview?'—':state.report.unchangedPositionRecords.toLocaleString();
  $('metric-revision').textContent=state.revision;
  $('metric-selected').textContent=cellPreview?0:selection.size;
  $('edit-count').textContent=readOnly?'只读':cellPreview?'晶胞预览':state.report.byteIdentical?'与原文件一致':`${state.undo.length} 步编辑 · ${desk?'独立副本':researchId?'待保存':'待导出'}`;
}
function updateCellControls(){
  const active=cellPreview?.basis||'input';
  for(const button of cellButtons){
    const basis=button.dataset.cell;
    button.disabled=busy||basis!=='input'&&!crystalInfo?.[basis+'_cell'];
    button.setAttribute('aria-pressed',String(basis===active));
  }
  const fold=cellPreview?.basis==='conventional'&&crystalInfo?.conventional_multiplicity>1;
  $('cell-preview-note').textContent=cellPreview
    ? `${cellNames[active]} · ${cellPreview.scene.baseCount} 个原子 · 预览，可下载转换后的 POSCAR${fold?' · 布里渊区为折叠后的倒易区':''}`
    : '';
}
async function selectCell(basis){
  if(busy||basis===(cellPreview?.basis||'input'))return;
  await run(async()=>{
    let converted=null;
    if(basis!=='input'){
      const options=cellPreview?.options||{...bondOptions,repeat:scene.repeat};
      const result=await api('/api/cell-preview',{basis,options});
      converted={basis,scene:result.scene,options};
    }
    cellPreview=converted;
    document.body.classList.toggle('derived-cell',!!converted);
    if(researchId){
      for(const tab of document.querySelectorAll('.control-tabs button'))tab.disabled=!!converted&&tab.dataset.tab!=='crystal';
    }else document.querySelector('aside.controls').inert=!!converted;
    $('export-btn').textContent=converted?`↓ 下载${cellNames[basis]} POSCAR`:readOnly?'↓ 下载源文件':desk?'预览 / 导出 POSCAR':researchId?'保存结构':'↓ 导出 POSCAR';
    send('box-mode',{enabled:!converted&&$('box-select').checked});
    syncBondControls(converted?.options||bondOptions);
    showRepeat((converted?.scene||scene).repeat);
    updateDisplayMetrics();
    renderScene(true);
    status(converted?`当前显示${cellNames[basis]}。`:'已切回输入结构。');
  });
}

function equivalentBases(a,b){
  return crystalInfo?.equivalent_bases?.some(pair=>pair.includes(a)&&pair.includes(b))??false;
}
function rebuildZoneChoices(){
  zoneChoices=[];
  if(crystalInfo?.primitive_cell)
    zoneChoices.push({basis:'primitive',members:['primitive'],label:'原胞第一布里渊区'});
  if(showCellForms&&crystalInfo?.conventional_cell){
    if(equivalentBases('primitive','conventional')){
      zoneChoices[0].members.push('conventional');
      zoneChoices[0].label='原胞／惯用晶胞第一布里渊区';
    }else{
      const folded=crystalInfo.conventional_multiplicity>1;
      zoneChoices.push({basis:'conventional',members:['conventional'],
        label:folded?'惯用晶胞折叠倒易区':'惯用晶胞第一布里渊区'});
    }
  }
  const inputMatch=zoneChoices.find(choice=>choice.members.some(basis=>equivalentBases('input',basis)));
  if(inputMatch)inputMatch.members.push('input');
  else zoneChoices.push({basis:'input',members:['input'],
    label:crystalInfo?.multiplicity>1?'输入晶胞折叠倒易区':'输入晶胞倒易区'});
  $('bz-basis').replaceChildren(...zoneChoices.map(({basis,label})=>new Option(label,basis)));
  $('bz-basis-field').hidden=false;
}
function displayedBasis(){return cellPreview?.basis||'input';}
function selectedZoneBasis(){
  const choice=zoneChoices.find(item=>item.basis===$('bz-basis').value);
  return choice?.members.includes(displayedBasis())?displayedBasis():choice?.basis;
}

async function refreshCrystal(){
  const revision=state.revision,key=`${state.session}:${revision}`;
  if(crystalRevision===key)return;
  crystalRevision=key;
  crystalInfo=null;
  updateCellControls();
  $('cell-details').textContent='';
  $('open-bz').disabled=true;
  if(!hasLattice||!state.atoms.length){
    $('cell-kind').textContent=hasLattice?'晶胞轮廓':'分子坐标';
    return;
  }
  const slab=isSurface();
  if(snapshot||slab){
    $('cell-kind').textContent=snapshot?snapshot+' · 分析快照':'表面 slab · 面内周期';
    if(slab)$('cell-details').textContent='倒易区基于输入 a、b 晶格矢量。';
    zoneChoices=slab?[{basis:'surface',members:['surface'],label:'表面二维第一布里渊区'}]:
      [{basis:'input',members:['input'],label:snapshot}];
    $('bz-basis').replaceChildren(...zoneChoices.map(item=>new Option(item.label,item.basis)));
    $('bz-basis-field').hidden=slab;
    $('open-bz').disabled=false;
    return;
  }
  $('cell-kind').textContent='正在识别输入晶胞…';
  try{
    const info=await api('/api/crystal');
    if(crystalRevision!==key)return;
    crystalInfo=info;
    const n=info.multiplicity,c=info.conventional_multiplicity;
    $('cell-kind').textContent=n===1?'输入结构 · 原胞':equivalentBases('input','conventional')
      ?'输入结构 · 惯用晶胞':n>1?'输入结构 · 非原胞':'无法可靠识别原胞';
    $('cell-details').textContent=n?
      `输入 ${info.input_atoms} 个原子 · 原胞 ${info.primitive_atoms} 个${c&&showCellForms?' · 惯用晶胞 '+info.conventional_atoms+' 个':''} · 输入与原胞体积比 ${n}:1 · 容差 ${info.symprec} Å`:
      `判定容差 ${info.symprec} Å`;
    rebuildZoneChoices();
    updateCellControls();
    $('open-bz').disabled=false;
  }catch(e){
    if(crystalRevision===key){
      $('cell-kind').textContent='晶胞分析失败：'+e.message;
      rebuildZoneChoices();
      $('open-bz').disabled=false;
    }
  }
}

async function loadZone(){
  const request=++bzRequest;
  const basis=selectedZoneBasis();
  if(!basis)return;
  const fold=basis==='surface'?null:snapshot?Number(context.get('fold')):basis==='conventional'?crystalInfo?.conventional_multiplicity:basis==='input'?crystalInfo?.multiplicity:1;
  $('bz-title').textContent=basis==='surface'?'表面二维第一布里渊区':fold>1?'折叠倒易区':fold===1?'第一布里渊区':'输入晶胞倒易区';
  $('bz-status').textContent='正在计算倒易区…';
  $('bz-fit').disabled=true;
  $('bz-png').disabled=true;
  syncZoneControls();
  bzViewer?.dispose();bzViewer=null;
  try{
    const [zone,{drawZone}]=await Promise.all([api('/api/brillouin',{basis}),import('./editor-brillouin.js')]);
    if(request!==bzRequest||!$('bz-dialog').open)return;
    bzViewer=drawZone($('bz-view'),zone,zoneStyles[zoneStyleKey()]);
    $('bz-fit').disabled=false;
    $('bz-png').disabled=false;
    const measure=zone.dimension===2?'面积':'体积',units=zone.dimension===2?'Å⁻²':'Å⁻³';
    const convention=zone.bravais?`${zone.bravais} · ${zone.point_convention}`:'晶格分类不可用';
    const caption=fold>1?` · 原胞布里渊区体积的 1/${fold}`:'';
    $('bz-status').textContent=`${cellNames[basis]}基底 · ${measure} ${zone.measure.toPrecision(6)} ${units} · ${convention}${caption}`;
  }catch(e){
    if(request===bzRequest)$('bz-status').textContent='无法显示布里渊区：'+e.message;
  }
}
function syncZoneControls(){
  const style=zoneStyles[zoneStyleKey()];
  $('bz-fill').value=style.fillColor;
  $('bz-opacity').value=style.opacity;
  $('bz-edge-color').value=style.lineColor;
  $('bz-edge-style').value=style.lineStyle;
  $('bz-labels').checked=style.labels;
  $('bz-label-background').checked=style.labelBackground;
  $('bz-label-background').disabled=!style.labels;
  $('bz-png-size').value=style.pngSize;
}
function updateZoneStyle(){
  const style={fillColor:$('bz-fill').value,opacity:Number($('bz-opacity').value),lineColor:$('bz-edge-color').value,
    lineStyle:$('bz-edge-style').value,labels:$('bz-labels').checked,
    labelBackground:$('bz-label-background').checked,pngSize:Number($('bz-png-size').value)};
  $('bz-label-background').disabled=!style.labels;
  zoneStyles[zoneStyleKey()]=style;
  bzViewer?.setStyle(style);
}
function passParams(){return {source:$('pass-source').value,species:$('pass-species').value,direction:$('pass-direction').value,vector:inputVector('pass'),coverage:Number($('coverage').value)/100,length:Number($('pass-length').value),minimum:Number($('pass-min').value),tolerance:Number($('layer-tol').value)};}
async function showExport(){await run(async()=>{exportData=await api('/api/export-preview');const r=exportData.report;const facts=[['原子数',`${r.originalAtoms} → ${r.currentAtoms}`],['未移动坐标原文',r.unchangedCoordinateText?'保留':'检查失败'],['晶格与缩放行',r.latticeTextPreserved?'保留':'检查失败'],['坐标模式',r.coordinateModePreserved?'保留':'检查失败']];$('export-report').replaceChildren(...facts.map(([label,value])=>{const div=document.createElement('div');div.textContent=label;const strong=document.createElement('strong');strong.textContent=value;div.append(strong);return div;}));$('species-note').textContent=`导出的元素 / POTCAR 分组顺序：${r.speciesOrder.join(' → ')}；计数：${r.counts.join(' / ')}。${r.reorderedRecords?'为了符合元素分组，部分坐标行的行号会改变；未移动的坐标文本保持原样。':''}`;$('truncated-note').textContent=exportData.truncated?'界面仅预览前 350,000 个字符；下载文件始终包含完整内容。':'';showOutput(false);$('export-dialog').showModal();});}
function showOutput(diff){$('export-text').textContent=diff?(exportData.diff||'没有差异：将逐字节返回原始 POSCAR。'):exportData.text;$('show-output').classList.toggle('active',!diff);$('show-diff').classList.toggle('active',diff);const check=exportData.report.compatibility;if(check)$('compatibility-note').textContent='分组兼容性检查：'+(check.standard_groups?'标准元素分组。':check.warnings.join('；'))+(check.potcar_reassembly_required?' 元素分组已变更，请重新组装/核对POTCAR。':' 请核对POTCAR顺序。');}

document.querySelectorAll('[data-tab]').forEach(b=>b.addEventListener('click',()=>switchTab(b.dataset.tab)));
$('go-edit').onclick=()=>switchTab('edit');$('load-sample').onclick=loadSample;
$('file').onchange=async()=>{const f=$('file').files[0];if(f)await importFile(f);$('file').value='';};
document.querySelector('.upload').onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();$('file').click();}};
document.querySelector('.upload').ondragover=e=>e.preventDefault();document.querySelector('.upload').ondrop=e=>{e.preventDefault();if(e.dataTransfer.files[0])importFile(e.dataTransfer.files[0]);};
$('select-all').onclick=()=>setSelection(state.atoms.map(a=>a.uid));$('select-clear').onclick=()=>setSelection([]);$('select-invert').onclick=()=>setSelection(state.atoms.filter(a=>!selection.has(a.uid)).map(a=>a.uid));
$('select-element').onclick=()=>choose({mode:'element',element:$('selection-element').value});
for(const [id,mode] of [['select-top','top'],['select-bottom','bottom'],['select-both','both']])$(id).onclick=()=>choose({mode,tolerance:Number($('layer-tol').value)});
$('select-indices').onclick=()=>{try{const indices=[];for(const part of $('indices').value.split(/[,，\s]+/).filter(Boolean)){if(/^\d+-\d+$/.test(part)){const [a,b]=part.split('-').map(Number);if(b<a||b-a>100000)throw new Error('编号范围无效');for(let i=a;i<=b;i++)indices.push(i);}else if(/^\d+$/.test(part))indices.push(Number(part));else throw new Error('编号格式应为 1,3,8-12');}choose({mode:'ids',indices});}catch(e){status(e.message,true);}};
$('box-select').onchange=()=>{
  if($('box-select').checked){
    $('measure-mode').value='off';
    updateMeasureControls();
  }
  send('box-mode',{enabled:$('box-select').checked});
};
$('replace-element').oninput=updateGroups;$('replace-btn').onclick=()=>operation('replace',{element:$('replace-element').value.trim(),group:$('replace-group').value||null});$('delete-btn').onclick=()=>operation('delete');
$('move-mode').onchange=updateMoveControls;
$('translate-btn').onclick=()=>move('translate',inputVector('move'));
$('position-btn').onclick=()=>move('set-position',inputVector('move'));
for(const button of moveButtons)button.onclick=()=>{
  const field=$('move-step'),step=field.valueAsNumber;
  if(!field.reportValidity()||!(step>0))return;
  const [axis,sign]=button.dataset.move.split(',').map(Number);
  const delta=[0,0,0];
  delta[axis]=sign*step;
  move('translate',delta);
};
function updateMeasureControls(){
  const mode=$('measure-mode').value;
  $('measure-clear').hidden=mode==='off';
  $('measure-result').textContent=measurementHints[mode];
  send('measure-mode',{mode});
}
$('measure-mode').onchange=()=>{
  if($('measure-mode').value!=='off'){
    $('box-select').checked=false;
    send('box-mode',{enabled:false});
  }
  updateMeasureControls();
};
$('measure-clear').onclick=updateMeasureControls;
$('rotate-btn').onclick=()=>operation('rotate',{axis:$('rotate-axis').value.split(',').map(Number),angle:Number($('rotate-angle').value)});$('flags-btn').onclick=()=>operation('flags',{flags:['x','y','z'].map(k=>$('free-'+k).checked)});
$('undo').onclick=()=>operation('undo');$('redo').onclick=()=>operation('redo');
$('pass-direction').onchange=()=>$('pass-vector').hidden=$('pass-direction').value!=='custom';
$('pass-preview-btn').onclick=()=>run(async()=>{const result=await api('/api/passivate-preview',{params:passParams(),ids:[...selection]});preview=result.preview;const reasons=[...new Set(preview.skipped.map(s=>s.reason))];$('preview-info').textContent=`检查 ${preview.targets} 个位点，可用 ${preview.acceptedSites} 个，候选原子 ${preview.atoms.length} 个。${preview.skipped.length?'跳过 '+preview.skipped.length+' 个：'+reasons.join('；'):''}`;updateDisabled();renderScene();status('候选仅作预览。检查位置后，点击“应用到结构”才能导出这些原子。');});
$('pass-apply').onclick=()=>operation('apply-preview',{token:preview?.token});$('pass-cancel').onclick=()=>{preview=null;$('preview-info').textContent='预览已取消，结构未改变。';updateDisabled();renderScene();};
let styleTimer;for(const id of ['atom-scale','bond-width','material','background','show-cell','show-changes'])$(id).oninput=()=>{display={...display,atomScale:Number($('atom-scale').value),bondWidth:Number($('bond-width').value),material:$('material').value,background:$('background').value,cell:$('show-cell').checked,changes:$('show-changes').checked};$('atom-scale-out').textContent=display.atomScale.toFixed(2);$('bond-width-out').textContent=display.bondWidth.toFixed(2);clearTimeout(styleTimer);styleTimer=setTimeout(()=>renderScene(),140);};
for(const id of ['view-settings','bond-settings'])$(id).onclick=()=>{
  $('display-settings-error').textContent='';
  const elements=[...new Set((cellPreview?.scene||scene)?.atoms.map(atom=>atom.elem)||[])].sort();
  const current=$('color-element').value;
  $('color-element').replaceChildren(...elements.map(e=>new Option(e,e)));
  if(elements.includes(current))$('color-element').value=current;
  $('show-fixed').checked=display.showFixed;
  syncColors();
  $('view-settings-dialog').showModal();
};
function syncColors(){
  const selected=$('color-scope').value==='selected';
  $('color-element-field').hidden=selected;
  $('color-value').value=(selected?display.atomColors[[...selection][0]]:display.elementColors[$('color-element').value])||
    elementColor($('color-element').value);
}
function changeColor(reset=false){
  const selected=$('color-scope').value==='selected';
  const keys=selected?[...selection]:[$('color-element').value].filter(Boolean);
  if(!keys.length||selected&&cellPreview){$('display-settings-error').textContent='请先选择要着色的原子。';return;}
  const map=selected?display.atomColors:display.elementColors;
  for(const key of keys){
    if(reset)delete map[key];
    else map[key]=$('color-value').value;
  }
  $('display-settings-error').textContent='';
  renderScene();
  api('/api/view',{view:currentView()}).catch(error=>status(error.message,true));
}
$('color-scope').onchange=syncColors;
$('color-element').onchange=syncColors;
$('color-apply').onclick=()=>changeColor();
$('color-reset').onclick=()=>changeColor(true);
$('show-fixed').onchange=()=>{
  display.showFixed=$('show-fixed').checked;
  send('appearance',{options:{showFixed:display.showFixed}});
  api('/api/view',{view:currentView()}).catch(error=>status(error.message,true));
};
for(const id of ['replace-element','add-element']){
  const input=$(id),button=document.createElement('button');
  button.type='button';button.className='periodic-editor-button';button.textContent='元素周期表';
  button.onclick=()=>showPeriodicTable(symbol=>{input.value=symbol;input.dispatchEvent(new Event('input',{bubbles:true}));},input.value);
  const field=input.closest('label'),wrap=document.createElement('div');
  field.before(wrap);
  wrap.append(field,button);
}
$('bond-mode').onchange=enableBondControls;
$('bond-update').onclick=()=>updateBonds();$('pair-apply').onclick=()=>updateBonds();
for(const id of ['pbc-x','pbc-y','pbc-z'])$(id).onchange=()=>updateBonds();
for(const id of ['cell-style','cell-color','rotate-speed','png-size'])$(id).oninput=()=>{
  display={...display,cellStyle:$('cell-style').value,cellColor:$('cell-color').value,rotateSpeed:Number($('rotate-speed').value),pngSize:Number($('png-size').value)};
  $('rotate-speed-out').textContent=display.rotateSpeed.toFixed(2)+'×';
  send('appearance',{options:display});
};
$('rotate-view').onclick=()=>{$('box-select').checked=false;send('box-mode',{enabled:false});viewer.focus();};
$('repeat-form').onsubmit=e=>{e.preventDefault();updateBonds(repeatInputs.map(input=>input.valueAsNumber));};
document.querySelectorAll('[data-repeat]').forEach(button=>{
  button.onclick=()=>updateBonds(button.dataset.repeat.split(',').map(Number));
});
for(const button of cellButtons)button.onclick=()=>selectCell(button.dataset.cell);
$('open-bz').onclick=()=>{
  const initial=zoneChoices.find(choice=>choice.members.includes(displayedBasis()));
  if(initial)$('bz-basis').value=initial.basis;
  $('bz-dialog').showModal();
  loadZone();
};
$('bz-basis').onchange=loadZone;
$('bz-fit').onclick=()=>bzViewer?.fit();
$('bz-png').onclick=async()=>{
  if(!bzViewer)return;
  const basis=selectedZoneBasis();
  $('bz-png').disabled=true;
  try{
    const {blob,width,height}=await bzViewer.png(Number($('bz-png-size').value));
    downloadBytes(blob,`brillouin-${basis}-${width}x${height}.png`,'image/png');
  }catch(e){$('bz-status').textContent=e.message;}
  finally{$('bz-png').disabled=!bzViewer;}
};
for(const id of ['bz-fill','bz-opacity','bz-edge-color','bz-edge-style','bz-labels','bz-label-background','bz-png-size']){
  $(id).addEventListener('input',updateZoneStyle);
  $(id).addEventListener('change',()=>{if(state?.atoms)api('/api/view',{view:currentView()}).catch(e=>status(e.message,true));});
}
$('bz-dialog').onclose=()=>{++bzRequest;bzViewer?.dispose();bzViewer=null;};
$('fit').onclick=()=>send('view',{view:$('view').value});$('view').onchange=()=>send('view',{view:$('view').value});
$('png').onclick=()=>{if(ready&&scene){$('png').disabled=true;send('png',{longSide:Number($('png-size').value)});}};
$('table-filter').oninput=()=>{page=0;drawTable();};$('show-selected').onclick=()=>{onlySelected=!onlySelected;$('show-selected').textContent=onlySelected?'显示全部':'只看选中';page=0;drawTable();};$('page-prev').onclick=()=>{page--;drawTable();};$('page-next').onclick=()=>{page++;drawTable();};$('select-page').onchange=()=>{const ids=filteredAtoms().slice(page*pageSize,(page+1)*pageSize).map(a=>a.uid);if($('select-page').checked)ids.forEach(id=>selection.add(id));else ids.forEach(id=>selection.delete(id));updateSelection();};
$('check-btn').onclick=()=>run(async()=>{const result=await api('/api/check',{minimum:Number($('check-min').value)});const c=result.check;$('check-result').textContent=c.count?`发现 ${c.count} 对过近原子：${c.pairs.slice(0,5).map(p=>`#${p.a}–#${p.b} ${p.distance.toFixed(3)} Å`).join('；')}`:`未发现距离小于 ${c.minimum} Å 的原子对。`;status(c.count?'已标出近接检查结果；未自动调整任何坐标。':'间距检查通过；原子坐标未改变。');});
$('export-btn').onclick=()=>{
  if(readOnly&&!cellPreview)return run(async()=>{
    const result=await api('/api/original');
    downloadBytes(fromBase64(result.base64),result.filename);
  });
  if(!cellPreview)return showExport();
  const {basis}=cellPreview;
  return run(async()=>{
    const result=await api('/api/cell-export',{basis});
    downloadBytes(fromBase64(result.base64),'POSCAR_'+basis);
    status(`已下载${cellNames[basis]} POSCAR。`);
  });
};
$('preview-export').onclick=showExport;$('show-output').onclick=()=>showOutput(false);$('show-diff').onclick=()=>showOutput(true);
$('download-poscar').onclick=()=>run(async()=>{
  const result=await api('/api/export');
  downloadBytes(fromBase64(result.base64),'POSCAR');
  if(desk)parent.postMessage({channel:'surfacekit-editor',type:'downloaded',session:state.session,revision:state.revision},location.origin);
  status('已生成更新后的 POSCAR 下载文件。原始文件未被覆盖。');
});
$('save-project').onclick=()=>run(async()=>{const r=await api('/api/project');downloadBytes(JSON.stringify(r.project,null,2),'surface-project.json','application/json');status('工程已下载，包含原始 POSCAR 和当前结构。');});
$('help-btn').onclick=()=>$('help-dialog').showModal();document.querySelectorAll('.close-dialog').forEach(b=>b.onclick=()=>b.closest('dialog').close());
window.addEventListener('message',e=>{
  if(e.source!==viewer.contentWindow||e.origin!==location.origin||e.data?.channel!=='atom-editor')return;
  const d=e.data;
  if(integrated&&d.type==='site'&&!cellPreview&&state.report?.byteIdentical)notifyDesk('site',{index:d.index,key:d.key});
  if(d.type==='ready'){ready=true;renderScene(true);send('box-mode',{enabled:!cellPreview&&$('box-select').checked});updateMeasureControls();}
  if(d.type==='measurement')$('measure-result').textContent=d.text||measurementHints[$('measure-mode').value];
  if(d.type==='rendered')$('render-status').textContent=d.atoms+' 个框内原子'+(d.images?' · '+d.images+' 个外侧镜像':'')+
    ' · '+d.bonds+' 条连线'+(d.boundaryBonds?'（含 '+d.boundaryBonds+' 条跨界键）':'')+' · 更新 '+d.ms.toFixed(0)+' ms';
  if(d.type==='error')status(d.error,true);
  if(d.type==='select'&&!cellPreview)setSelection(d.ids,d.mode);
  if(d.type==='shortcut'&&!cellPreview)operation(d.action);
  if(d.type==='png'){
    $('png').disabled=false;
    downloadBytes(d.blob,'surface-weas-'+d.width+'x'+d.height+'.png','image/png');
    status('PNG 已导出 · '+d.width+' × '+d.height+' px');
  }
  if(d.type==='png-error'){$('png').disabled=false;status(d.error,true);}
});
window.addEventListener('keydown',e=>{if(readOnly||cellPreview||$('bz-dialog').open||e.target.matches('input,textarea,select'))return;if((e.ctrlKey||e.metaKey)&&e.key.toLowerCase()==='z'){e.preventDefault();operation(e.shiftKey?'redo':'undo');}if(e.key==='Delete'&&selection.size){e.preventDefault();operation('delete');}});
if(researchId){
  document.body.classList.add('research');
  setupResearchLayout(send,switchTab);
  if(integrated){
    document.body.classList.add('integrated','model-panel');
    $('display-boundary').add(new Option('补全晶胞边界原子','faces'));
    const quick=document.createElement('div');
    quick.className='desk-quick';
    function shortcut(text,action){
      const button=document.createElement('button');
      button.textContent=text;
      button.onclick=action;
      quick.append(button);
      return button;
    }
    for(const [text,mode] of [['立体','iso'],['俯视','top'],['侧视','y']]){
      shortcut(text,()=>{$('view').value=mode;$('view').dispatchEvent(new Event('change'));});
    }
    const faces=context.get('bulk')==='1';
    const images=shortcut(faces?'边界原子':'周期邻胞',async()=>{
      if(!scene||busy||cellPreview)return;
      $('display-boundary').value=['faces','images'].includes(bondOptions.boundary)?'inside':faces?'faces':'images';
      await updateBonds();
    });
    images.id='desk-images';
    images.title='显示或隐藏周期像，导出和保存时只使用输入晶胞';
    document.querySelector('.study-dock .metrics').before(quick);
    $('go-edit').onclick=()=>notifyDesk('tab',{name:'edit'});
    document.body.classList.remove('side-closed');
    window.addEventListener('message',event=>{
      const d=event.data;
      if(event.origin!==location.origin||event.source!==parent||d?.channel!=='desk-control'||d.session!==state.session)return;
      if(d.type==='camera'&&d.camera){
        deskCamera=d.camera;
        if(state.atoms){cameraState=deskCamera;renderScene(true);}
      }
      if(d.type==='panel'){
        const edit=['selection','edit','passivation','crystal','display'].includes(d.name);
        document.body.classList.toggle('model-panel',!edit);
        if(edit&&panelName!==d.name)switchTab(d.name);
        panelName=d.name;
      }
      if(d.type==='pick'&&state.atoms&&!cellPreview){
        const a=state.atoms[d.index];
        if(a)setSelection([a.uid],d.toggle?'toggle':selection.size===1&&selection.has(a.uid)?'toggle':'set');
      }
      if(d.type==='sites'){deskSites=d.items;drawDeskSites();}
    });
    notifyDesk('desk-ready');
  }
}
placement=placementPanel({
  getContext:()=>({state,scene,selection,busy,blocked:!!cellPreview||readOnly}),
  send,estimate:estimateAddPosition,
  commit:async({element,mode,vector,position,minimum,top})=>{
    if(mode==='surface-top'&&hasGeometryTools())return operation('add',{element,mode,minimum});
    if(mode==='direct'||mode==='relative')return operation('add',{element,mode,position:vector,minimum});
    return operation('add',{element,mode:'cartesian',position,minimum:top?Math.max(minimum,.8*top.length):minimum});
  },
  saveAxes:showAxes=>{
    display.showAxes=showAxes;
    send('appearance',{options:{showAxes}});
    if(state?.atoms)api('/api/view',{view:currentView()}).catch(e=>status(e.message,true));
  }
});
try{
  const result=await api('/api/state');
  // A running gateway may still use centered frames for an unconfigured draft.
  // Preserve any explicit choice, including a previously saved centered view.
  const complete=integrated&&context.get('bulk')==='1'&&result.state.atoms.length<=256;
  if(result.has_lattice!==false&&(!result.state.bondOptions.frameOrigin||complete)){
    const options={...result.state.bondOptions,frameOrigin:'input',...(complete?{boundary:'faces'}:{})};
    const updated=await api('/api/scene',{session:result.state.session,revision:result.state.revision,options});
    result.state.bondOptions=options;
    result.scene=updated.scene;
  }
  const preferences=result.view||{};
  display={...display,...preferences.display};
  for(const key of Object.keys(zoneStyles))zoneStyles[key]={...zoneStyles[key],...preferences.zoneStyles?.[key]};
  for(const [id,value] of Object.entries({'atom-scale':display.atomScale,'bond-width':display.bondWidth,
    material:display.material,background:display.background,'cell-color':display.cellColor,'cell-style':display.cellStyle,
    'rotate-speed':display.rotateSpeed,'png-size':display.pngSize,view:preferences.view||'iso'}))$(id).value=value;
  $('atom-scale-out').textContent=display.atomScale.toFixed(2);
  $('bond-width-out').textContent=display.bondWidth.toFixed(2);
  $('rotate-speed-out').textContent=display.rotateSpeed.toFixed(2)+'×';
  $('show-cell').checked=display.cell;
  $('show-changes').checked=display.changes;
  accept(result,true);
  placement.init(display.showAxes!==false);
  $('connection').textContent=researchId?'已连接':('● '+context.get('name')+' · '+(snapshot||result.source));
  if(researchId&&!result.reason&&!result.message)status('可编辑');
  if(result.reason)status(result.reason);
}catch(e){notifyDesk('desk-error',{message:e.message});status(e.message,true);$('connection').textContent='编辑草稿连接失败';$('connection').classList.add('error');}

// SurfaceKit owns project selection and file IO. The nested frame owns only WebGL.
const compatibilityNote=document.createElement('p');compatibilityNote.id='compatibility-note';compatibilityNote.className='hint';$('export-report').after(compatibilityNote);
const saveError=document.createElement('p');saveError.id='save-error';saveError.setAttribute('role','alert');saveError.style.color='#ae4b39';$('save-target').parentElement.after(saveError);
for(const id of ['load-sample','file','save-project'])$(id).disabled=true;
document.querySelector('.file-section').hidden=true;
document.querySelector('.brand').href='#';
$('save-target').value=(()=>{const parts=context.get('path').replace(/\\/g,'/').split('/');parts.pop();return [...parts.slice(0,-1),(parts.pop()||'slab')+'-edited','POSCAR'].join('/');})();
let savedVersion=false;
if(desk){
  $('save-target').parentElement.hidden=true;
  $('save-to-project').hidden=true;
  $('close-draft').hidden=true;
  $('export-btn').textContent='预览 / 导出 POSCAR';
  document.querySelector('#export-dialog h2').textContent='预览与导出 POSCAR';
}else if(researchId){
  window.addEventListener('beforeunload',e=>{
    if(!savedVersion && state?.report?.byteIdentical===false){e.preventDefault();e.returnValue='';}
  });
  $('save-target').parentElement.hidden=true;
  $('save-to-project').textContent='保存为新版本';
  $('export-btn').textContent='保存结构';
  document.querySelector('#export-dialog .dialog-footer span').textContent='在当前任务中保存新版本，保留原始结构。';
}
if(context.get('mp')==='1')$('save-target').value='inputs/bulk/edited/'+context.get('path').split('/').pop();
window.addEventListener('message',e=>{
  if(e.origin!==location.origin||e.source!==viewer.contentWindow||e.data?.channel!=='atom-editor'||e.data.type!=='center')return;
  const atom=!cellPreview&&state.atoms?.find(a=>a.uid===e.data.uid);
  if(atom)parent.postMessage({channel:'surfacekit-editor',type:'select',index:atom.index},location.origin);
});
$('save-to-project').onclick=()=>run(async()=>{
  const result=await api('/api/save',{research_id:researchId,target:$('save-target').value,ids:[...selection]});
  savedVersion=true;
  $('export-dialog').close();
  parent.postMessage({channel:'surfacekit-editor',type:'saved',result},location.origin);
  status(researchId?'已保存新版本。':'已另存到项目。');
});
$('close-draft').onclick=()=>{if(readOnly||confirm('关闭此草稿？未另存的结构编辑将被丢弃。'))run(async()=>{await api('/api/close');parent.postMessage({channel:'surfacekit-editor',type:'closed'},location.origin);location.replace('about:blank');});};
for(const id of ['pair-show','pair-hide','pair-reset'])$(id).onclick=()=>run(async()=>{const result=await api('/api/pair',{ids:[...selection]});const key=[...selection].sort().join('|');bondOptions.overrides={...(bondOptions.overrides||{})};if(id==='pair-reset')delete bondOptions.overrides[key];else bondOptions.overrides[key]={ids:result.ids,show:id==='pair-show',shift:result.shift};await api('/api/scene',{options:bondOptions,view:{display,view:$('view').value}}).then(r=>{scene=r.scene;renderScene();});status(`两原子距离 ${result.distance.toFixed(6)} Å；周期像偏移 [${result.shift.join(', ')}]`);});
// Save visual controls without changing structure revision or POSCAR bytes.
function currentView(){return {display,view:$('view').value,camera:cameraState,zoneStyles};}
for(const id of ['atom-scale','bond-width','material','background','show-cell','show-changes','view',
  'cell-style','cell-color','rotate-speed','png-size']){
  $(id).addEventListener('change',()=>{if(state?.atoms)api('/api/view',{view:currentView()}).catch(e=>status(e.message,true));});
}
window.addEventListener('message',e=>{if(!cellPreview&&e.origin===location.origin&&e.source===viewer.contentWindow&&e.data?.channel==='atom-editor'&&e.data.type==='camera'){cameraState=e.data.camera;notifyDesk('camera',{camera:cameraState});api('/api/view',{view:currentView()}).catch(()=>{});}});
