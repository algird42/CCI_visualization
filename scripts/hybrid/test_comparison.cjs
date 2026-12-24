const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const root=require('node:path').resolve(__dirname,'../../web/studio');
const read=file=>fs.readFileSync(root+'/'+file,'utf8');
const data=name=>JSON.parse(read('data/'+name+'.json'));
const code=['signal-model.js','response-models.js','model-comparison.js'].map(read).join('\n');
vm.runInNewContext(code+`
const fit=data('response_models');
gnnInit(data('gnn_model'),data('gnn_hybrid'));
const modes=Object.keys(RESPONSE_NAMES);
for(const id of ['PSO-L-CE5','AD-L-BK22']){
 const t=data(id);
 const T={...t,lesional:true,cells:t.cells.map(([x,y,g],i)=>({x,y,type:G2T[t.groups[g]]||'OTH',m:t.score[i]}))};
 const pi=regionalBlockers.get(T.disease==='AD'?'IL13':'IL17');
 const scene=sharedScenario(T,pi,700,252,150,50,'type',fit);
 const initial=scene.pair('gnn').a.prog.IL17.slice();
 const all=compareReadouts(scene,modes,'IL17');
 assert.equal(all.length,11);
 assert.deepEqual(initial,scene.pair('gnn').a.prog.IL17);
 assert.deepEqual(all,compareReadouts(scene,modes.slice().reverse(),'IL17').reverse());
 for(const r of all){
  assert.equal(r.map.length,scene.ids.length);
  assert.ok(r.map.every(Number.isFinite));
  const net=['gnn','recovery'].includes(r.mode)?GNN:null;
  const run=p=>simulate(T,p,700,252,150,50,fieldRef(50),{},net);
  const b=run(PERTS[0]),a=run(PERTS[pi]);
  applyReadout(fit,r.mode,T,b,a,700,252,150);
  assert.equal(scene.pair(r.mode).a.received,scene.pair('gnn').a.received);
  for(const [p,val] of Object.entries(r.scores)){
   const delta=scene.ids.reduce((s,i)=>{
    if(r.activation){
      const [v,w]=activationPair(T.cells[i],b,a,i);
      return s+(w-v);
    }
    return s+(a.prog[p][i]-b.prog[p][i]);
   },0)/scene.ids.length;
   assert.ok(Math.abs(val.delta-delta)<1e-7,r.mode+' '+p);
  }
 }
 for(const rec of ['type','hybrid']){
  const none=sharedScenario(T,0,700,252,150,50,rec,fit);
  assert.ok(!none.compatible('reference'));
  assert.ok(compareReadouts(none,modes,'TNF').every(r=>r.map.every(v=>Math.abs(v)<1e-7)));
 }
 const hybrid=sharedScenario(T,pi,700,252,150,50,'hybrid',fit);
 assert.ok(!hybrid.compatible('recovery'));
 assert.ok(compareReadouts(hybrid,modes,'T2').every(r=>r.map.every(Number.isFinite)));
}
`,{data,assert});
console.log('All 11 readouts match independent runs on CE5 and BK22. Order, fields, controls and restrictions verified.');
