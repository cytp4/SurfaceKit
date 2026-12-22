const periods=[
  'H - - - - - - - - - - - - - - - - He',
  'Li Be - - - - - - - - - - B C N O F Ne',
  'Na Mg - - - - - - - - - - Al Si P S Cl Ar',
  'K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr',
  'Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe',
  'Cs Ba - Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn',
  'Fr Ra - Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og',
  '- - - La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu',
  '- - - Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr',
];

export function showPeriodicTable(onSelect, selected=''){
  if(!document.querySelector('link[data-periodic-table]')){
    const stylesheet=document.createElement('link');
    stylesheet.rel='stylesheet';
    stylesheet.href=new URL('./periodic-table.css',import.meta.url);
    stylesheet.dataset.periodicTable='';
    document.head.append(stylesheet);
  }
  const dialog=document.createElement('dialog');
  dialog.className='sk-periodic-table';
  dialog.setAttribute('aria-label','元素周期表');
  const header=document.createElement('header');
  const title=document.createElement('strong');
  title.textContent='元素周期表';
  const close=document.createElement('button');
  close.type='button';
  close.textContent='关闭';
  close.onclick=()=>dialog.close();
  header.append(title,close);
  const grid=document.createElement('div');
  grid.className='sk-periodic-grid';
  for(const [row,period] of periods.entries()){
    for(const [column,symbol] of period.split(' ').entries()){
      if(symbol==='-')continue;
      const button=document.createElement('button');
      button.type='button';
      button.textContent=symbol;
      button.style.gridColumn=String(column+1);
      button.style.gridRow=String(row+1);
      if(symbol===selected)button.classList.add('selected');
      button.onclick=()=>{onSelect(symbol);dialog.close();};
      grid.append(button);
    }
  }
  dialog.append(header,grid);
  dialog.addEventListener('close',()=>dialog.remove(),{once:true});
  document.body.append(dialog);
  dialog.showModal();
}
