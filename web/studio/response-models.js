// The field solver is shared. Only the keratinocyte readout changes.
const RESPONSE_NAMES = {
  gnn:'GraphSAGE', recovery:'GraphSAGE + recovery', partial:'Partial recovery', reference:'Non-lesional reference',
  ridge:'Ridge regression', tree:'Decision tree', diffusion:'Diffusion · activation', zero:'No change'
};
const isEndpoint = mode => ['recovery','partial','reference'].includes(mode);
const isKeratinocyte = c => c.type==='KCb'||c.type==='KCs';
function simplePredict(fit, mode, x){
  if(mode==='ridge')return fit.ridge.weights.map((w,j)=>
    w.reduce((v,b,k)=>v+b*x[k],fit.ridge.bias[j]));
  if(mode!=='tree')throw Error('Unknown simple model');
  const t=fit.tree;
  let i=0;
  while(t.left[i]!==-1)i=Math.fround(x[t.feature[i]])<=t.threshold[i]?t.left[i]:t.right[i];
  return t.value[i];
}

function applyReadout(fit,mode,T,b,a,cx,cy,R){
  if(mode==='gnn'||mode==='diffusion')return;
  const endpoint=isEndpoint(mode);
  const cohort=endpoint?fit.cohorts[T.disease]:null;
  const keys=fit.programs;
  const blank=()=>Object.fromEntries(keys.map(p=>[p,new Float64Array(T.cells.length).fill(NaN)]));
  if(mode!=='recovery'){
    b.prog=blank();a.prog=blank();
  }
  const region=[];
  T.cells.forEach((c,i)=>{
    if(!isKeratinocyte(c))return;
    if(endpoint && Math.hypot(c.x-cx,c.y-cy)<=R)region.push(i);
    if(mode==='recovery')return;
    for(const run of [b,a]){
      if(!run.alive[i])continue;
      if(endpoint||mode==='zero'){
        for(const p of keys)run.prog[p][i]=T.prog[p][i]??NaN;
      }else{
        const x=[Number(c.type==='KCs'),...fit.fields.map((f,k)=>Math.min(fit.caps[k],occ(run.received[f][i])))];
        const scores=simplePredict(fit,mode,x);
        keys.forEach((p,j)=>run.prog[p][i]=scores[j]);
      }
    }
  });
  if(!endpoint)return;
  // Calibrated on section averages. Translate local means without erasing cell differences.
  for(const p of keys){
    const valid=region.filter(i=>Number.isFinite(T.prog[p][i]));
    if(!valid.length)continue;
    const base=valid.reduce((s,i)=>s+T.prog[p][i],0)/valid.length;
    const shift=(cohort.ref[p]-base)*(mode==='reference'?1:mode==='partial'?cohort.partial:cohort.alpha);
    for(const i of valid)a.prog[p][i]+=shift;
  }
}

function responseScores(fit){
  const names={...RESPONSE_NAMES,type:'Original GraphSAGE',hybrid:'Hybrid GraphSAGE',no_change:'No change'};
  const rows=fit.scores.filter(s=>s.disease==='psoriasis').map(s=>{
    const ad=fit.scores.find(r=>r.disease==='AD'&&r.model===s.model);
    return '<tr><td>'+names[s.model]+'</td><td>'+s.mae.toFixed(4)+'</td><td>'+ad.mae.toFixed(4)+'</td></tr>';
  });
  return '<table class="mc"><caption>Mean absolute error · lower is better</caption><tr><th>KC response</th><th>Psoriasis · 4</th><th>AD · 9</th></tr>'+rows.join('')+'</table>';
}
