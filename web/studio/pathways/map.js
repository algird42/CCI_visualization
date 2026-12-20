const $ = id => document.getElementById(id);
const t = ['T_TRM','T_other','Treg'];
const kc = ['KC_basal','KC_suprabasal'];
const axes = {
  IL13: {send:[...t,'Mast_cell','ILC_NK'],receive:kc,stages:[['IL13','IL4'],['IL4R','IL13RA1'],['JAK1','JAK2','TYK2'],['STAT6'],['SERPINB4','ALOX15','TNC','DPP4','SOCS1']]},
  TNF: {send:[...t,'DC','LC','Mono_Mac'], receive:[...kc,'Fibroblast','Endothelial','Pericyte_SMC'],
    stages:[['TNF'],['TNFRSF1A'],['TRADD','TRAF2','RIPK1','IKBKB'],['NFKB1','RELA'],['ICAM1','CCL20']]},
  'IL-17A': {send:[...t,'ILC_NK'], receive:kc,
    stages:[['IL17A'],['IL17RA','IL17RC'],['TRAF3IP2','TRAF6','IKBKB'],['NFKB1','RELA'],['DEFB4A','IL36G','CCL20']]}
};
const names={IL4R:'IL-4Rα',IL13RA1:'IL-13Rα1',TNFRSF1A:'TNFR1',TRAF3IP2:'ACT1',IKBKB:'IKKβ',NFKB1:'NF-κB p50',RELA:'NF-κB p65'};
const titles=['Ligand','Receptor','Signal transduction','Transcription factor','Response genes'];
let wholeBK22;
let tissue, hits, active, dupilumab, sequence=0;
const json=async path=>{const r=await fetch(path);if(!r.ok)throw Error(path);return r.json()};
const axis=()=>axes[$('axis').value];
function options(field,types){
  const keep=$(field).value;
  $(field).replaceChildren(new Option('All selected types','*'),...types.filter(k=>tissue.groups.includes(k)).map(k=>new Option(k,k)));
  if([...$(field).options].some(o=>o.value===keep))$(field).value=keep;
}
function reset(){
  options('sender',axis().send);options('receiver',axis().receive);
  active=axis().stages[1][0];draw();
}
function draw(){
  const {stages,send,receive}=axis();
  const region=activeRegion();
  const members=(field,types)=>tissue.cells.flatMap((c,i)=>{
    if(region && Math.hypot(c[0]-region.cx,c[1]-region.cy)>region.R)return [];
    const g=tissue.groups[c[2]];return ($(field).value==='*'?types.includes(g):$(field).value===g)?[i]:[];
  });
  const s=members('sender',send),r=members('receiver',receive);
  const ligands=stages[0],source=s.filter(i=>ligands.some(g=>hits[g]?.has(i)));
  const complete=stages[1].every(g=>hits[g] instanceof Set);
  $('from').textContent=ligands.join(' or ')+' RNA+ · '+source.length+' / '+s.length;
  $('to').textContent=complete?'All receptor subunits RNA+ · '+r.filter(i=>stages[1].every(g=>hits[g].has(i))).length+' / '+r.length:'Receptor complex could not be assessed because IL17RC is absent from the panel.';
  $('flow').replaceChildren();
  stages.forEach((genes,j)=>{
    const card=document.createElement('article'),title=document.createElement('b');
    title.textContent=titles[j];card.append(title);
    for(const g of genes){
      const pop=j===0?s:r, count=pop.filter(i=>hits[g]?.has(i)).length;
      const button=document.createElement('button'), sub=document.createElement('small');
      button.textContent=names[g]?names[g]+' · '+g:g;
      sub.textContent=hits[g]?(pop.length?'RNA · '+count+' / '+pop.length:'No cells in this group'):'Literature · outside panel';
      button.append(sub);button.setAttribute('aria-pressed',String(active===g));
      button.onclick=()=>{active=g;draw();document.querySelector('[aria-pressed=true]').focus()};card.append(button);
    }
    $('flow').append(card);
  });
  const cn=$('rnaMap'), ctx=cn.getContext('2d');
  ctx.clearRect(0,0,cn.width,cn.height);
  function points(indices,color,size){
    ctx.fillStyle=color;for(const i of indices){const [x,y]=tissue.cells[i];ctx.beginPath();ctx.arc(x,y,size,0,Math.PI*2);ctx.fill()}
  }
  points(tissue.cells.keys(),'#56716a',2);
  if(!ligands.includes(active))points(r.filter(i=>hits[active]?.has(i)),'#6be1d2',3.4);
  points(ligands.includes(active)?source.filter(i=>hits[active]?.has(i)):source,'#ff9b65',4);
  if(region){ctx.save();ctx.setLineDash([9,5]);ctx.strokeStyle='white';ctx.lineWidth=2;ctx.beginPath();ctx.arc(region.cx,region.cy,region.R,0,Math.PI*2);ctx.stroke();ctx.restore()}
  renderNetwork();displayPrediction();
  $('mark').textContent=ligands.includes(active)?'':'● '+active+' RNA+ in receivers';
  $('detail').textContent=hits[active]?'Selected: '+active+'. The numerator counts cells with at least one RNA count. The denominator includes all selected cells in the corresponding group.':'The panel has no probe for '+active+'. This step is supported by the literature. Its expression here is unknown.';
}
async function load(){
  const seq=++sequence, sid=$('section').value;
  $('view').hidden=true;$('state').textContent='Loading…';
  try{
    const [windowData,rna]=await Promise.all([json('../data/'+sid+'.json?v=hybrid1'),json(sid+'.json?v=stat6')]);
    if(seq!==sequence)return;
    tissue=windowData;hits=Object.fromEntries(Object.entries(rna).map(([g,v])=>[g,v===null?null:new Set(v)]));
    computeScenario();reset();$('state').textContent=sid+' · '+tissue.sample_id+' · '+tissue.cells.length+' cells · 1000 × 560 µm window';
    $('view').hidden=false;
  }catch(e){if(seq===sequence)$('state').textContent='Section data could not be loaded. Refresh the page to retry.'}
}
async function init(){
  wholeBK22=await json('BK22-full.json').catch(()=>null);
  $('scope').onchange=$('layer').onchange=displayPrediction;
  dupilumab=await json('dupilumab.json').catch(()=>null);
  const [sections,weights,hybrid]=await Promise.all([json('../data/sections.json'),json('../data/gnn_model.json'),json('../data/gnn_hybrid.json')]);gnnInit(weights,hybrid);setupNetwork();
  for(const s of sections)$('section').add(new Option(s.id,s.id));
  const id=new URLSearchParams(location.search).get('section');
  if(sections.some(s=>s.id===id))$('section').value=id;
  $('section').onchange=load;$('axis').onchange=()=>{if(tissue)reset()};
  $('sender').onchange=$('receiver').onchange=draw;
  const region=activeRegion();if(region && ['TNF','IL17','IL13'].includes(region.block))$('axis').value=region.block==='IL17'?'IL-17A':region.block;
  await load();
}
init().catch(()=>{$('state').textContent='The section catalogue could not be loaded.'});

function readRegion(){
  try{return JSON.parse(localStorage.getItem('skinsignal.region.v1'))}catch{return null}
}
function validRegion(value){
  return value && [value.cx,value.cy,value.R,value.lam].every(Number.isFinite)
    && value.R>0 && regionalBlockers.has(value.block);
}
function displayPrediction(){
  const section=$('section').value, block=$('axis').value==='TNF'?'TNF':'IL17';
  const saved=scenario.summary, region=activeRegion();
  const params=new URLSearchParams({section,block:saved.block,reception:saved.reception});
  if(region)for(const k of ['cx','cy','R','lam'])params.set(k,region[k]);
  $('studioLink').href=$('blockLink').href='../?'+params;
  const panel=$('prediction');panel.replaceChildren();
  const compare=viewAxis()==='IL13' && saved.block==='IL13' && tissue.disease==='AD';
  $('comparisonControls').hidden=!compare;
  const fullAvailable=compare && saved.reception==='type' && section==='AD-L-BK22' && saved.lam===50 && wholeBK22;
  $('scope').options[1].disabled=!fullAvailable;
  if(!fullAvailable)$('scope').value='circle';
  const whole=fullAvailable && $('scope').value==='full' ? wholeBK22[$('layer').value] : null;
  $('regionText').textContent=region?'Circle centre ('+[region.cx,region.cy].map(Math.round).join(', ')+') µm, radius '+region.R+' µm.':'Select a circle in Studio and click Run prediction. The map will receive the results automatically.';
  if(saved.reception!=='type')$('regionText').textContent+=' Receptor availability: '+saved.reception+'.';
  if(!region || !saved || saved.section!==section ||
     ['cx','cy','R','lam'].some(k=>region[k]!==saved[k])){
    if(region)$('regionText').textContent+=' Run a prediction in Studio for this pathway and region.';
    return;
  }
  const format=n=>n==null?'—':Number(n.toPrecision(3)).toLocaleString('en',{maximumSignificantDigits:3});
  function table(title,rows){
    const heading=document.createElement('h3');heading.textContent=title;
    const table=document.createElement('table');
    const header=table.createTHead().insertRow();
    for(const text of ['Signal','Before','After','Δ, %']){const th=document.createElement('th');th.textContent=text;header.append(th)}
    const body=table.createTBody();
    for(const [label,b,a] of rows){
      const row=body.insertRow();
      for(const value of [label,format(b),format(a),b>0?format(100*(a-b)/b):'—'])row.insertCell().textContent=value;
    }
    panel.append(heading,table);
  }
  if(viewAxis()==='IL13'){
    const selected=compare?({all:'*',KCb:kc[0],KCs:kc[1]})[$('layer').value]:$('receiver').value;
    const indices=tissue.cells.flatMap(([x,y,type],i)=>{
      const group=tissue.groups[type];
      return kc.includes(group)&&(selected==='*'||selected===group)&&Math.hypot(x-region.cx,y-region.cy)<=region.R?[i]:[];
    });
    const h=document.createElement('h3');h.textContent='IL‑13/IL‑4 response genes · selected keratinocytes';panel.append(h);
    const info=document.createElement('p');info.textContent='Cells: '+indices.length+'. RNA+ indicates baseline Xenium detection. Before, after and Δ are mean standardised GNN predictions. STAT6 RNA detection does not measure STAT6 phosphorylation. These genes represent the type 2 response programme. Direct STAT6 binding was not tested.';panel.append(info);
    const grid=document.createElement('table'),head=grid.createTHead().insertRow();
    if(whole){h.textContent='IL‑13/IL‑4 response genes · whole BK22 lesional section';info.textContent='Whole-section blockade · '+whole.cells+' keratinocytes. Δ is the mean change in the GNN prediction for the selected layer. The network above shows the selected circle.'}
    const headers=whole?['Gene','Δ, SD']:['Gene','RNA+','Before','After','Δ, SD'];
    if(compare)headers.push('Biopsies · median Δ','Patients with a decrease','Direction matched');
    for(const text of headers){const th=document.createElement('th');th.textContent=text;head.append(th)}
    const body=grid.createTBody();
    let matches=0, evaluated=0;
    for(const g of GNN.programs.T2){
      const mean=run=>indices.length?indices.reduce((v,i)=>v+run.prog[g][i],0)/indices.length:null;
      const b=mean(scenario.before),a=mean(scenario.after),row=body.insertRow();
      const delta=whole?whole.delta[g]:indices.length?a-b:null;
      for(const value of whole?[g,format(delta)]:[g,hits[g]?indices.filter(i=>hits[g].has(i)).length:'Outside panel',format(b),format(a),format(indices.length?a-b:null)])row.insertCell().textContent=value;
      if(compare){
        const obs=dupilumab?.[g];
        const sign=delta!==null && obs ? Math.sign(delta) : null;
        if(sign!==null){evaluated++;matches+=Number(sign===Math.sign(obs.delta))}
        const verdict=sign===null?'—':sign===0?'No change':sign===Math.sign(obs.delta)?'Yes':'No';
        for(const v of [obs?format(obs.delta):'—',obs?obs.down+' / '+obs.n:'—',verdict])row.insertCell().textContent=v;
      }
    }
    if(compare && evaluated){const summary=document.createElement('p');summary.textContent='Direction matched for '+matches+' of '+evaluated+' genes.';panel.append(summary)}
    panel.append(grid);
    if(compare){
      const note=document.createElement('p'),ref=document.createElement('a');
      note.textContent=dupilumab?'Dupilumab in lesional skin, week 16 versus baseline in the same patients. The table shows the median paired difference in normalised microarray signal. Direction is compared between whole biopsies and the selected keratinocytes. ':'Biopsy comparison data are temporarily unavailable. ';
      ref.href='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130588';ref.textContent='GSE130588';note.append(ref);panel.append(note);
    }
  }
  const gene=saved.il36g;
  const heading=document.createElement('h3'), result=document.createElement('p');
  heading.textContent='IL36G · predicted keratinocyte expression';
  result.textContent=gene?'Mean GNN prediction before → after: '+format(gene.before)+' → '+format(gene.after)+
    ' (Δ '+format(gene.delta)+' SD). Basal and suprabasal keratinocytes inside the circle: '+gene.n+
    '. Units are standardised log1p expression per 100 counts.':
    'Prediction unavailable. Check for keratinocytes inside the circle and run the prediction again in Studio.';
  panel.append(heading,result);
  if(gene && saved.block==='IL17'){
    const check=document.createElement('p'),ref=document.createElement('a');
    check.textContent='Secukinumab in lesional psoriasis skin: IL36G decreased in 14 of 14 patients at day 84. '+
      (gene.delta<0?'The direction in this circle matches the biopsies.':gene.delta>0?'The model predicts the opposite direction in this circle.':'The model predicts no change in this circle.')+
      ' The whole-biopsy comparison assesses direction only. ';
    ref.href='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137218';ref.textContent='GSE137218';check.append(ref);panel.append(check);
  }
  table('Mean field inside the circle · model units',saved.fields.map(f=>[f.label,f.b,f.a]));
  const note=document.createElement('p');note.textContent='The model uses a shared IL‑17A/F field. Secondary CXCL8 and CCL20 fields depend on the predicted keratinocyte response. Zero change on other axes reflects the connections included in the model. The model does not calculate the IL‑36 field or secretion after blockade.';panel.append(note);
  table('Selected pathway connections · total signal at receivers inside the circle',scenario.edges().sort((x,y)=>y.before-x.before).map(e=>[e.source+' → '+e.target,e.before,e.after]));
  if(!scenario.edges().length)panel.append('The model found no connections for this pathway in the selected region.');
}
function activeRegion(){
  if(scenario.summary?.section===$('section').value)return scenario.summary;
  const saved=readRegion();
  if(validRegion(saved)&&saved.section===$('section').value)return saved;
  const q=new URLSearchParams(location.search);
  if(q.get('section')!==$('section').value)return null;
  const r={block:q.get('block'),reception:q.get('reception')};
  for(const k of ['cx','cy','R','lam'])r[k]=q.has(k)?Number(q.get(k)):NaN;
  return validRegion(r)?r:null;
}
window.addEventListener('storage',e=>{
  if(e.key!=='skinsignal.region.v1')return;
  const r=readRegion();
  if(validRegion(r)&&[...$('section').options].some(o=>o.value===r.section)){
    if(['TNF','IL17','IL13'].includes(r.block))$('axis').value=r.block==='IL17'?'IL-17A':r.block;
    scenario.summary=null;if($('section').value!==r.section){$('section').value=r.section;load();return}
    if(tissue){computeScenario(r);reset();}
  }else if(tissue)draw();
});
