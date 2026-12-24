// One pair of field solutions per run. Model changes never alter the intervention.
function sharedScenario(T,pi,cx,cy,R,lam,reception,fit){
  const availability=receptorWeights(T,reception);
  const solveFor=p=>simulate(T,p,cx,cy,R,lam,fieldRef(lam),availability,null);
  const before=solveFor(PERTS[0]),after=solveFor(PERTS[pi]);
  const ids=T.cells.flatMap((c,i)=>isKeratinocyte(c)&&after.alive[i]&&Math.hypot(c.x-cx,c.y-cy)<=R?[i]:[]);
  const cache=new Map();
  function pair(mode){
    if(cache.has(mode))return cache.get(mode);
    const b={...before},a={...after};
    if(mode==='gnn'){
      const net=responseNetwork(reception);
      for(const run of [b,a])run.prog=gnnPredict(T,run.received,run.alive,net);
    }else if(mode==='recovery'){
      const raw=pair('gnn');
      b.prog=raw.b.prog;
      // The recovery correction is additive and must never mutate plain GraphSAGE.
      a.prog=Object.fromEntries(fit.programs.map(p=>[p,raw.a.prog[p].slice()]));
    }
    applyReadout(fit,mode,T,b,a,cx,cy,R);
    cache.set(mode,{b,a});
    return cache.get(mode);
  }
  function compatible(mode){
    if(mode==='diffusion')return true;
    if(mode==='gnn')return !!GNN && (reception!=='hybrid'||!!hybridGNN);
    if(!fit)return false;
    if(isEndpoint(mode))return !!(T.lesional && T.prog && fit.cohorts[T.disease] &&
      reception==='type' && pi===regionalBlockers.get(T.disease==='AD'?'IL13':'IL17') &&
      (mode!=='recovery'||GNN));
    return mode==='zero'?!!T.prog:!!fit[mode];
  }
  return {T,pi,cx,cy,R,lam,reception,availability,ids,pair,compatible};
}

function activationPair(c,b,a,i){
  const v=c.m??b.state[i];
  const w=c.m==null||a.state[i]==null||b.state[i]==null?a.state[i]:
    Math.min(1,c.m*(b.state[i]>.01?a.state[i]/b.state[i]:1));
  return [v,w];
}

function compareReadouts(scene,modes,program){
  const {T,ids}=scene;
  return modes.filter(scene.compatible).map(mode=>{
    const {b,a}=scene.pair(mode);
    const activation=mode==='diffusion', keys=activation?['activity']:Object.keys(b.prog).filter(k=>['IL17','TNF','IFN','T2'].includes(k));
    const scores={},map=[];
    for(const p of keys){
      let before=0,after=0;
      for(const i of ids){
        let v,w;
        if(activation)[v,w]=activationPair(T.cells[i],b,a,i);
        else{
          v=T.prog?.[p]?.[i]??b.prog[p][i];
          w=v+(a.prog[p][i]-b.prog[p][i]);
        }
        before+=v;after+=w;
        if(activation||p===program)map.push(w-v);
      }
      if(ids.length)scores[p]={before:before/ids.length,after:after/ids.length,delta:(after-before)/ids.length};
    }
    return {mode,activation,scores,map};
  });
}

function drawComparison(canvas,scene,values,limit){
  const {T,cx,cy,R,ids}=scene, ctx=canvas.getContext('2d');
  const scale=canvas.width/(2.15*R), mid=canvas.width/2;
  const positions=new Map(ids.map((i,k)=>[i,k]));
  ctx.fillStyle='#080912';ctx.fillRect(0,0,canvas.width,canvas.height);
  T.cells.forEach((c,i)=>{
    const x=mid+(c.x-cx)*scale,y=mid+(c.y-cy)*scale;
    if(x<0||y<0||x>2*mid||y>2*mid)return;
    const k=positions.get(i),v=values[k];
    ctx.fillStyle=k==null?'#282836':diverging(v/limit);
    ctx.beginPath();ctx.arc(x,y,Math.min(19,Math.max(2,scale*4.3)),0,2*Math.PI);ctx.fill();
  });
  ctx.strokeStyle='#bdb9d8';ctx.lineWidth=2;ctx.setLineDash([6,6]);
  ctx.beginPath();ctx.arc(mid,mid,R*scale,0,2*Math.PI);ctx.stroke();
  function diverging(v){
    const to=v<0?[57,164,255]:[255,85,110];
    return 'rgb('+[130,126,148].map((x,k)=>Math.round(x+(to[k]-x)*Math.min(1,Math.abs(v))))+')';
  }
}
