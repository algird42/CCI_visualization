const fs=require('node:fs'), vm=require('node:vm'), assert=require('node:assert/strict');
const root=require('node:path').resolve(__dirname,'../../web/studio');
const read=file=>fs.readFileSync(root+'/'+file,'utf8');
const fit=JSON.parse(read('data/response_models.json'));
const code=['signal-model.js','response-models.js','therapy-charts.js'].map(read).join('\n');
const close=(x,y)=>assert.ok(Math.abs(x-y)<1e-6, x+' != '+y);
vm.runInNewContext(code+`
const simple=['ridge','tree','layer','quadratic','forest'];
simple.forEach((mode,m)=>fit.checks.x.forEach((x,i)=>
  simplePredict(fit,mode,x).forEach((v,j)=>close(v,fit.checks.y[m][i][j]))));
for(const s of fit.scores){
  const rows=fit.predictions.filter(r=>r.disease===s.disease);
  assert.equal(rows.length,4*s.n);
  close(s.mae,rows.reduce((v,r)=>v+Math.abs(r.observed-r[s.model]),0)/rows.length);
  if(s.model!=='type')assert.equal(therapyCharts(fit.predictions,s.model).split('<tbody>').length,9);
}
for(const name of ['PSO-L-CE5','AD-L-BK22']){
  const rec=JSON.parse(read('data/'+name+'.json'));
  const T={...rec,cells:rec.cells.map(([x,y,g])=>({x,y,type:G2T[rec.groups[g]]||'OTH'}))};
  const cohort=fit.cohorts[T.disease];
  const run=p=>simulate(T,p,700,252,150,50,fieldRef(50),{},null);
  const before=run(PERTS[0]),after=run(PERTS[T.disease==='AD'?4:2]);
  assert.equal(before.prog,null);
  if(T.disease==='AD'){
    assert.deepEqual(before.state,after.state); // Original activation has zero IL-13 weight.
    assert.notDeepEqual(before.received.IL13,after.received.IL13);
  }else assert.notDeepEqual(before.state,after.state);
  const ids=T.cells.flatMap((c,i)=>isKeratinocyte(c)&&Math.hypot(c.x-700,c.y-252)<=150?[i]:[]);
  assert.ok(ids.length);
  for(const mode of [...simple,'zero','reference','partial','recovery']){
    const b={...before},a={...after};
    if(mode==='recovery'){
      const dummy=v=>Object.fromEntries(fit.programs.map(p=>[p,T.cells.map(()=>v)]));
      b.prog=dummy(0);a.prog=dummy(-.1);
    }
    applyReadout(fit,mode,T,b,a,700,252,150);
    for(const p of fit.programs){
      const avg=values=>ids.reduce((sum,i)=>sum+values[i],0)/ids.length;
      const delta=avg(a.prog[p])-avg(b.prog[p]);
      assert.ok(Number.isFinite(delta));
      const gap=cohort.ref[p]-avg(T.prog[p]);
      if(mode==='recovery')close(delta,cohort.alpha*gap-.1);
      if(mode==='partial')close(delta,cohort.partial*gap);
      if(mode==='reference')close(delta,gap);
      if(mode==='zero')close(delta,0);
    }
    if(simple.includes(mode)){
      const c={...before},d={...before};
      applyReadout(fit,mode,T,c,d,700,252,150);
      assert.deepEqual(c.prog,d.prog);
    }
  }
}
`,{assert,fit,read,close});
console.log('Verified both diseases, model readouts, held-out MAE and donor charts.');
