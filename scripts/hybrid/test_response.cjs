const assert = require('node:assert/strict');
const fs = require('node:fs'), path = require('node:path'), vm = require('node:vm');
const root = path.resolve(__dirname, '../../web/studio');
const read = name => JSON.parse(fs.readFileSync(path.join(root, 'data', name+'.json')));
const code = fs.readFileSync(path.join(root, 'signal-model.js'), 'utf8');
vm.runInNewContext(code + `
const T = {...rec,cells:rec.cells.map(([x,y,g])=>({x,y,type:G2T[rec.groups[g]]||'OTH'}))};
const run=(mode,net=responseNetwork(mode))=>simulate(T,PERTS[0],700,252,150,50,
  fieldRef(50),receptorWeights(T,mode),net).prog;
gnnInit(orig);
const first=run('type');
assert.throws(()=>run('hybrid'),/unavailable/);
gnnInit(orig,hyb);
assert.deepEqual(first,run('type'));
assert.equal(responseNetwork('rna'),GNN);
const result=run('hybrid'), transfer=run('hybrid',GNN);
for(const p of Object.keys(orig.programs)){
  const values=result[p].filter((v,i)=>['KCb','KCs'].includes(T.cells[i].type));
  assert.ok(values.length>0 && values.every(Number.isFinite));
  assert.notDeepEqual(result[p],transfer[p]);
}
assert.deepEqual(first,run('type'));
`,{rec:read('PSO-L-CE5'),orig:read('gnn_model'),hyb:read('gnn_hybrid'),assert});
console.log('CE5 weights, finite programs and switching between models verified.');
