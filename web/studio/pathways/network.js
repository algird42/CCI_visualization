const scenario={summary:null,model:null,edges(){
  const lr=FLI[viewAxis()].lr;
  return this.links.filter(e=>e.lr===lr);
}};
const viewAxis=()=>$('axis').value==='IL-17A'?'IL17':$('axis').value;
const cellNames={KCb:'Basal keratinocytes',KCs:'Suprabasal keratinocytes',DC:'DC / Langerhans',MAC:'Monocytes / macrophages',TH17:'Resident T cells',T:'Other T cells',NK:'ILC / NK',MAST:'Mast cells',NEU:'Neutrophils'};
function setupNetwork(){
  for(const field of FL)$('neighborField').add(new Option(field.lab,field.id));
  for(const field of FL)$('deltaField').add(new Option(field.lab,field.id));
  $('neighborField').value='CCL20';
  $('deltaField').onchange=$('stable').onchange=$('phase').onchange=$('neighborField').onchange=()=>{if(tissue)renderNetwork()};
  function update(patch){
    if(!scenario.summary)return;
    computeScenario({...scenario.summary,...patch});draw();
  }
  $('drug').onchange=()=>update({block:$('drug').value});
  $('radius').onchange=()=>update({R:Math.min(320,Math.max(40,Number($('radius').value)||150))});
  for(const id of ['beforeMap','afterMap','rnaMap'])$(id).onclick=e=>{
    const rect=e.currentTarget.getBoundingClientRect();
    update({cx:Math.round((e.clientX-rect.left)*tissue.width/rect.width),cy:Math.round((e.clientY-rect.top)*tissue.height/rect.height)});
  };
}
function computeScenario(settings){
  const cfg=settings||activeRegion()||{cx:700,cy:252,R:150,lam:50,block:viewAxis()};
  const {cx,cy,R,lam,block}=cfg;
  $('radius').value=R;$('drug').value=block;
  if(scenario.model?.id!==tissue.id){
    scenario.model={id:tissue.id,expr:tissue.expr,receptors:tissue.receptors,width:tissue.width,height:tissue.height,
      cells:tissue.cells.map(([x,y,g])=>({x,y,type:G2T[tissue.groups[g]]||'OTH'}))};
  }
  const model=scenario.model,ref=fieldRef(lam);
  const reception=['hybrid','rna'].includes(cfg.reception)?cfg.reception:'type';
  const availability=receptorWeights(model,reception);
  const simulateWith=p=>simulate(model,p,cx,cy,R,lam,{...ref},availability,responseNetwork(reception));
  const b=simulateWith(PERTS[0]),a=simulateWith(PERTS[regionalBlockers.get(block)]);
  scenario.before=b;scenario.after=a;
  const links=new Map();
  for(const [side,data] of [['before',b],['after',a]])for(const e of data.inter){
    const key=[e.lr,e.source,e.target].join('|');
    const row=links.get(key)||{...e,before:0,after:0};row[side]=e.score;links.set(key,row);
  }
  scenario.links=[...links.values()];
  const grid=[];
  for(let y=0;y<b.ny;y++)for(let x=0;x<b.nx;x++)if(Math.hypot(x*GH-cx,y*GH-cy)<=R)grid.push(y*b.nx+x);
  const mean=v=>grid.reduce((sum,i)=>sum+v[i],0)/grid.length;
  let before=0,after=0,n=0;
  model.cells.forEach((c,i)=>{
    if(Math.hypot(c.x-cx,c.y-cy)<=R && Number.isFinite(b.prog.IL36G[i])){
      before+=b.prog.IL36G[i];after+=a.prog.IL36G[i];n++;
    }
  });
  scenario.summary={reception,section:tissue.id,cx,cy,R,lam,block,
    fields:FL.map(f=>({label:f.lab,b:mean(b.F[f.id]),a:mean(a.F[f.id])})),
    il36g:n?{n,before:before/n,after:after/n,delta:(after-before)/n}:null};
}
function renderNetwork(){
  const svg=$('network'),mode=$('phase').value,edges=scenario.edges(),stages=axis().stages;
  svg.replaceChildren();
  function element(tag,attrs,label){
    const node=document.createElementNS('http://www.w3.org/2000/svg',tag);
    for(const [k,v] of Object.entries(attrs))node.setAttribute(k,v);
    if(label!=null)node.textContent=label;svg.append(node);return node;
  }
  const difference=mode==='delta';
  $('filterLabel').hidden=$('stableLabel').hidden=!difference;
  $('networkLegend').textContent=difference?'Receivers are inside the selected circle. Blue arrows indicate weaker signals and orange arrows indicate stronger signals. Width shows the magnitude of the predicted change.':'Solid lines show the predicted signal strength at receivers inside the circle. Dashed lines link proteins based on published evidence.';
  if(difference)drawDifference(svg,element);
  else {
  svg.setAttribute('viewBox','0 0 1100 300');
  const f=FLI[viewAxis()];
  const columns=[Object.keys(f.src),[f.lab],f.rcv,[stages[1].join(' + ')],
    viewAxis()==='IL13'?stages[2]:[viewAxis()==='TNF'?'TRADD / TRAF2':'ACT1 / TRAF6',viewAxis()==='TNF'?'RIPK1 / IKKβ':'IKKβ'],
    viewAxis()==='IL13'?['STAT6']:['NF-κB (p50/p65)'],stages[4]];
  const cols=['Sources','Cytokine','Receivers','Receptor','Cascade','Transcription factor','Response genes'];
  const x=j=>82+j*155,y=(j,k)=>155+(k-(columns[j].length-1)/2)*62;
  const aggregate=(key,v,side)=>edges.filter(e=>e[key]===v).reduce((sum,e)=>sum+e[side],0);
  const scale=Math.max(.000001,...['before','after'].flatMap(side=>[...columns[0].map(v=>aggregate('source',v,side)),...columns[2].map(v=>aggregate('target',v,side))]));
  for(let j=0;j<columns.length-1;j++)columns[j].forEach((v,i)=>columns[j+1].forEach((w,k)=>{
    const attrs={x1:x(j),y1:y(j,i),x2:x(j+1),y2:y(j+1,k),stroke:'#84958d','stroke-dasharray':'4 4'};
    if(j<2){
      const amount=j===0?aggregate('source',v,mode):aggregate('target',w,mode);
      if(!amount)return;
      Object.assign(attrs,{stroke:'#15726d','stroke-width':.4+10*amount/scale,'stroke-dasharray':'none'});
    }
    element('line',attrs);
  }));
  columns.forEach((col,j)=>{
    element('text',{x:x(j),y:24,'text-anchor':'middle','font-size':15,'font-weight':650},cols[j]);
    col.forEach((v,k)=>{
      const cy=y(j,k);
      element('rect',{x:x(j)-74,y:cy-17,width:148,height:34,rx:9,fill:j<3?'#e4f1ea':'#faf5e8',stroke:'#9baea3'});
      element('text',{x:x(j),y:cy+4,'text-anchor':'middle','font-size':12},cellNames[v]||v);
    });
  });
  }
  const field=$('neighborField').value,b=scenario.before,a=scenario.after,r=scenario.summary;
  const voxel=c=>Math.min(b.ny-1,Math.round(c.y/GH))*b.nx+Math.min(b.nx-1,Math.round(c.x/GH));
  const baseline=b.F[field],treated=a.F[field];
  const max=Math.max(...baseline,...treated,1e-12);
  for(const [id,values] of [['beforeMap',baseline],['afterMap',treated]]){
    const ctx=$(id).getContext('2d');ctx.clearRect(0,0,tissue.width,tissue.height);
    for(const c of scenario.model.cells){
      const t=Math.sqrt(Math.max(0,values[voxel(c)])/max);
      ctx.fillStyle='rgb('+[55+200*t,83+120*t,83-36*t].map(Math.round).join(',')+')';
      ctx.fillRect(c.x-2,c.y-2,4,4);
    }
    ctx.strokeStyle='#fff';ctx.setLineDash([6,5]);ctx.beginPath();ctx.arc(r.cx,r.cy,r.R,0,Math.PI*2);ctx.stroke();
  }
  const adjacent=scenario.model.cells.filter(c=>{const d=Math.hypot(c.x-r.cx,c.y-r.cy)-r.R;return d>0&&d<=50});
  const avg=arr=>adjacent.reduce((sum,c)=>sum+arr[voxel(c)],0)/adjacent.length;
  const fmt=v=>Number(v.toPrecision(3)).toLocaleString('en',{maximumSignificantDigits:3});
  $('neighbors').textContent=adjacent.length?'Neighbours within 50 µm outside the circle: '+adjacent.length+' cells. Mean '+FLI[field].lab+' field at their positions: '+fmt(avg(baseline))+' → '+fmt(avg(treated))+'. Shared brightness scale: 0–'+fmt(max)+' model units.':'No cells in the neighbouring band.';
}

function drawDifference(svg,element){
  const field=$('deltaField').value;
  const labels=new Map(FL.map(f=>[f.lr,f.lab]));
  const rows=scenario.links.filter(e=>field==='all'||e.lr===FLI[field].lr)
    .map(e=>({...e,delta:e.after-e.before}))
    .filter(e=>$('stable').checked||e.delta!==0)
    .sort((a,b)=>Math.abs(b.delta)-Math.abs(a.delta));
  const height=Math.max(100,50+rows.length*36);
  svg.setAttribute('viewBox','0 0 1100 '+height);
  const label=(x,y,text,attrs={})=>element('text',{x,y,fill:'#254039','font-size':15,...attrs},text);
  for(const [x,title] of [[12,'Source'],[287,'Cytokine'],[560,'Receiver'],[788,'Before → after'],[985,'Signal Δ']])label(x,20,title,{'font-weight':650});
  if(!rows.length){
    label(12,65,$('stable').checked?'No modelled connections for this selection.':'The model predicts no changes in connections for this selection.');
    return;
  }
  const maximum=Math.max(...rows.map(e=>Math.abs(e.delta)),1e-12);
  const fmt=n=>n.toLocaleString('en',{maximumSignificantDigits:3});
  rows.forEach((e,i)=>{
    const y=49+i*36,color=e.delta<0?'#266cad':e.delta>0?'#aa4b17':'#87948e';
    const width=1+6*Math.abs(e.delta)/maximum;
    for(const [x1,x2] of [[191,272],[412,545]]){
      element('line',{x1,y1:y-4,x2:x2-5,y2:y-4,stroke:color,'stroke-width':width});
      element('path',{d:'M '+(x2-8)+' '+(y-10)+' L '+x2+' '+(y-4)+' L '+(x2-8)+' '+(y+2)+' Z',fill:color});
    }
    label(12,y,cellNames[e.source]||e.source);label(287,y,labels.get(e.lr));label(560,y,cellNames[e.target]||e.target);
    label(788,y,fmt(e.before)+' → '+fmt(e.after));
    label(985,y,(e.delta>0?'+':'')+fmt(e.delta),{fill:color,'font-weight':650});
  });
}
