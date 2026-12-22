export const ELEMENTS = {
  H:[0.31,'#e5e7eb'], C:[0.76,'#475569'], N:[0.71,'#6179d8'], O:[0.66,'#dc625c'],
  F:[0.57,'#83c9a0'], P:[1.07,'#ad83c9'], S:[1.05,'#e3c25d'], Cl:[1.02,'#77b69a'],
  Cu:[1.32,'#ca9461'], Fe:[1.32,'#b88474'], Ni:[1.24,'#82ad8c'], Co:[1.26,'#7e9ac1'],
  Zn:[1.22,'#8c9ca8'], Si:[1.11,'#adacbd'], Ti:[1.60,'#9d91ba'], Sr:[1.95,'#89bba1'],
  Na:[1.66,'#a998cf'], K:[2.03,'#a89ac8'], Ca:[1.76,'#9bb690'], Al:[1.21,'#9baab7'],
  Au:[1.36,'#d4b969'], Ag:[1.45,'#afb8c2'], Pt:[1.36,'#b9b8af'], Mg:[1.41,'#96bfa7'],
  B:[0.84,'#c39b91'], Li:[1.28,'#aa92c8'], Se:[1.20,'#c99b62'], Br:[1.20,'#b6766c'],
};
export const radius = e => (ELEMENTS[e] || [1.25])[0];
export const elementColor = e => (ELEMENTS[e] || [0,'#94a3b8'])[1];
export const dot = (a,b) => a.reduce((s,x,k)=>s+x*b[k],0);
export const add = (a,b) => a.map((x,k)=>x+b[k]);
export const sub = (a,b) => a.map((x,k)=>x-b[k]);
export const cross = (a,b) => [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
export const norm = a => Math.hypot(...a);
export const cart = (s,cell) => [0,1,2].map(k=>s.reduce((v,x,i)=>v+x*cell[i][k],0));
export function reciprocal(cell) {
  const det=dot(cell[0],cross(cell[1],cell[2]));
  if(Math.abs(det)<1e-9) throw new Error('周期晶胞体积为零，请检查晶格矢量。');
  return [cross(cell[1],cell[2]),cross(cell[2],cell[0]),cross(cell[0],cell[1])].map(v=>v.map(x=>x/det));
}
export function validateStructure(s) {
  if(!s.atoms?.length || s.atoms.length>100000) throw new Error('请载入 1–100,000 个原子的结构。');
  if(s.atoms.some(a=>!a.elem || !a.pos || a.pos.length!==3 || !a.pos.every(Number.isFinite))) throw new Error('原子元素或坐标无效。');
  s.pbc=s.pbc||[false,false,false];
  s.cell=s.cell||[[30,0,0],[0,30,0],[0,0,30]];
  if(s.cell.length!==3 || s.cell.some(v=>v.length!==3 || !v.every(Number.isFinite))) throw new Error('晶胞必须是 3×3 有限数值矩阵。');
  if(s.pbc.some(Boolean)) {
    const rec=reciprocal(s.cell);
    s.atoms=s.atoms.map(a=>{
      const f=rec.map(r=>dot(a.pos,r));
      const shift=f.map((x,k)=>s.pbc[k]?-Math.floor(x+1e-9):0);
      return {...a,pos:add(a.pos,cart(shift,s.cell))};
    });
  }
  return s;
}
function crystal(name,cell,basis,repeat) {
  const atoms=[];
  for(let x=0;x<repeat[0];x++) for(let y=0;y<repeat[1];y++) for(let z=0;z<repeat[2];z++)
    for(const [elem,f] of basis) atoms.push({elem,pos:cart([x+f[0],y+f[1],z+f[2]],cell)});
  return {name,atoms,cell:cell.map((v,k)=>v.map(x=>x*repeat[k])),pbc:[false,false,false],periodicAvailable:true};
}
export function makeSample(id='cu2o',size=3) {
  if(id==='cu2o') return crystal('Cu₂O · 氧化亚铜',[[4.269,0,0],[0,4.269,0],[0,0,4.269]],
    [['O',[0,0,0]],['O',[.5,.5,.5]],['Cu',[.25,.25,.25]],['Cu',[.25,.75,.75]],['Cu',[.75,.25,.75]],['Cu',[.75,.75,.25]]],[size,size,size]);
  if(id==='perovskite') return crystal('SrTiO₃ · 钙钛矿',[[3.905,0,0],[0,3.905,0],[0,0,3.905]],
    [['Sr',[0,0,0]],['Ti',[.5,.5,.5]],['O',[.5,.5,0]],['O',[.5,0,.5]],['O',[0,.5,.5]]],[size,size,size]);
  if(id==='copper') return crystal('Cu · 面心立方',[[3.615,0,0],[0,3.615,0],[0,0,3.615]],
    [['Cu',[0,0,0]],['Cu',[0,.5,.5]],['Cu',[.5,0,.5]],['Cu',[.5,.5,0]]],[size,size,size]);
  if(id==='graphene') {
    const s=crystal('石墨烯 · 六角晶格',[[2.46,0,0],[1.23,2.130422,0],[0,0,15]],
      [['C',[0,0,.5]],['C',[1/3,1/3,.5]]],[size*2,size*2,1]);s.pbc=[false,false,false];return s;
  }
  if(id==='benzene') {
    const atoms=[];
    for(let k=0;k<6;k++){const a=k*Math.PI/3;atoms.push({elem:'C',pos:[1.397*Math.cos(a),1.397*Math.sin(a),0]});atoms.push({elem:'H',pos:[2.48*Math.cos(a),2.48*Math.sin(a),0]});}
    return {name:'苯 · 分子示例（几何连键）',atoms,cell:[[12,0,0],[0,12,0],[0,0,12]],pbc:[false,false,false]};
  }
  throw new Error('未知示例结构');
}
export function parseXYZ(text,name) {
  const lines=text.replace(/\r/g,'').split('\n');const n=Number(lines[0].trim());
  if(!Number.isInteger(n)||n<1||lines.length<n+2)throw new Error('XYZ 首行应为原子数，第二行为注释。');
  return validateStructure({name,atoms:lines.slice(2,n+2).map(l=>{const p=l.trim().split(/\s+/);return {elem:p[0],pos:p.slice(1,4).map(Number)};}),pbc:[false,false,false]});
}
export function parsePOSCAR(text,name) {
  const lines=text.replace(/\r/g,'').trim().split('\n').map(l=>l.trim());
  const scales=lines[1]?.split(/\s+/).map(Number);
  if(scales?.length!==1||!Number.isFinite(scales[0])||scales[0]===0) throw new Error('Demo 支持单一缩放因子的 VASP 5/6 POSCAR。');
  const raw=lines.slice(2,5).map(l=>l.split(/\s+/).slice(0,3).map(Number));let scale=scales[0];
  if(scale<0) scale=Math.cbrt(Math.abs(scale/dot(raw[0],cross(raw[1],raw[2]))));
  const cell=raw.map(v=>v.map(x=>x*scale));const elems=lines[5]?.split(/\s+/);
  if(!elems?.every(e=>/^[A-Z][a-z]?$/.test(e))) throw new Error('需要带元素名称行的 VASP 5/6 POSCAR。');
  const counts=lines[6].split(/\s+/).map(Number);
  if(counts.length!==elems.length||!counts.every(n=>Number.isInteger(n)&&n>=0)) throw new Error('POSCAR 元素数目行无效。');
  let row=7;if(/^s/i.test(lines[row]))row++;
  const direct=/^d/i.test(lines[row]);if(!/^[dck]/i.test(lines[row]))throw new Error('缺少 Direct / Cartesian 坐标类型。');row++;
  const atoms=[];for(let k=0;k<elems.length;k++)for(let j=0;j<counts[k];j++){
    const v=(lines[row++]||'').split(/\s+/).slice(0,3).map(Number);atoms.push({elem:elems[k],pos:direct?cart(v,cell):v.map(x=>x*scale)});
  }
  return validateStructure({name,atoms,cell,pbc:[true,true,true],periodicAvailable:true});
}
export function edgeKey(i,j,s=[0,0,0]) {
  const a=[i,j,...s],b=[j,i,...s.map(x=>-x)];
  for(let k=0;k<5;k++){if(a[k]<b[k])return a.join(',');if(a[k]>b[k])return b.join(',');}
  return a.join(',');
}
export function findBonds(structure,opts,overrides={}) {
  const start=performance.now(),{atoms,cell,pbc}=structure;
  const elems=[...new Set(atoms.map(a=>a.elem))];
  const pairKey=(a,b)=>[a,b].sort().join('-');
  const rules=opts.rules||{};let max=0;
  function cutoff(a,b){const r=rules[pairKey(a,b)];return r?(r.enabled?+r.max:0):opts.mode==='fixed'?+opts.max:opts.factor*(radius(a)+radius(b));}
  for(const a of elems)for(const b of elems)max=Math.max(max,cutoff(a,b));
  max=Math.max(max,.01);if(!Number.isFinite(max)||max>12)throw new Error('最大检测距离需要在 0–12 Å 范围内。');
  const binSize=max,bins=new Map(),key=v=>v.join(',');
  const min=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
  atoms.forEach((a,i)=>{a.pos.forEach((x,k)=>{min[k]=Math.min(min[k],x);hi[k]=Math.max(hi[k],x);});const b=a.pos.map(x=>Math.floor(x/binSize)),k=key(b);if(!bins.has(k))bins.set(k,[]);bins.get(k).push(i);});
  const rec=pbc.some(Boolean)?reciprocal(cell):null;
  const ranges=pbc.map((v,k)=>v?Math.ceil(max*norm(rec[k]))+1:0);
  if(ranges.reduce((n,r)=>n*(2*r+1),1)>20000)throw new Error('晶胞过小或距离过大，周期镜像数量超出 Demo 限制，请减小阈值。');
  const bonds=[],seen=new Set();
  if(opts.show!==false)for(let sx=-ranges[0];sx<=ranges[0];sx++)for(let sy=-ranges[1];sy<=ranges[1];sy++)for(let sz=-ranges[2];sz<=ranges[2];sz++){
    const shift=[sx,sy,sz],translation=cart(shift,cell);
    if(translation.some((v,k)=>hi[k]+v<min[k]-max||min[k]+v>hi[k]+max))continue;
    for(let j=0;j<atoms.length;j++){
      const p=add(atoms[j].pos,translation);if(p.some((v,k)=>v<min[k]-max||v>hi[k]+max))continue;
      const b=p.map(x=>Math.floor(x/binSize));
      for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++){
        const candidates=bins.get(key([b[0]+x,b[1]+y,b[2]+z]));if(!candidates)continue;
        for(const i of candidates){
          if(i===j&&sx===0&&sy===0&&sz===0)continue;
          const canonical=edgeKey(i,j,shift);if(canonical!==[i,j,...shift].join(',')||seen.has(canonical))continue;
          const d=norm(sub(p,atoms[i].pos)),r=rules[pairKey(atoms[i].elem,atoms[j].elem)];
          const lower=r?+r.min:+opts.min,upper=cutoff(atoms[i].elem,atoms[j].elem);
          if(d>1e-6&&d>=lower&&d<=upper+1e-8&&overrides[canonical]!==false){seen.add(canonical);bonds.push({i,j,shift:[...shift],distance:d,source:'distance'});}
        }
      }
      if(bonds.length>400000)throw new Error('连键超过 400,000 条，请减小距离或关闭不需要的元素对。');
    }
  }
  if(opts.show!==false)for(const [k,v] of Object.entries(overrides))if(v===true&&!seen.has(k)){
    const [i,j,...shift]=k.split(',').map(Number);if(!atoms[i]||!atoms[j]||shift.some((x,k)=>x&&!pbc[k]))continue;
    const d=norm(sub(add(atoms[j].pos,cart(shift,cell)),atoms[i].pos));if(d<1e-6)continue;
    bonds.push({i,j,shift,distance:d,source:'manual'});
  }
  return {bonds,searchMs:performance.now()-start};
}
export function buildScene(structure,bonds) {
  const atoms=structure.atoms.map((a,i)=>({...a,id:i,shift:[0,0,0]})),ghosts=new Map(),edges=[];
  for(const b of bonds){let j=b.j;if(b.shift.some(Boolean)){
    const k=[j,...b.shift].join(',');if(!ghosts.has(k)){ghosts.set(k,atoms.length);const a=structure.atoms[j];atoms.push({...a,id:j,shift:b.shift,pos:add(a.pos,cart(b.shift,structure.cell))});}j=ghosts.get(k);
  }edges.push({...b,j});}
  return {atoms,edges,cell:structure.cell,name:structure.name,baseCount:structure.atoms.length};
}
export function molfile(scene) {
  const lines=['Atom Compare','  Local Demo','', '  0  0  0     0  0            999 V3000','M  V30 BEGIN CTAB',`M  V30 COUNTS ${scene.atoms.length} ${scene.edges.length} 0 0 0`,'M  V30 BEGIN ATOM'];
  scene.atoms.forEach((a,i)=>lines.push(`M  V30 ${i+1} ${a.elem} ${a.pos.map(x=>x.toFixed(6)).join(' ')} 0`));
  lines.push('M  V30 END ATOM','M  V30 BEGIN BOND');scene.edges.forEach((b,i)=>lines.push(`M  V30 ${i+1} 1 ${b.i+1} ${b.j+1}`));
  lines.push('M  V30 END BOND','M  V30 END CTAB','M  END','$$$$');return lines.join('\n');
}
