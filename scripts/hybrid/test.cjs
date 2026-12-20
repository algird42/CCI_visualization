const assert = require('node:assert/strict');
const fs = require('node:fs'), path = require('node:path'), vm = require('node:vm');
const root = path.resolve(__dirname, '../../web/studio');
const code = fs.readFileSync(path.join(root, 'signal-model.js'), 'utf8');
const rec = JSON.parse(fs.readFileSync(path.join(root, 'data/PSO-L-CE5.json')));
vm.runInNewContext(code + `
const cells = [[0,'KCb'],[5,'KCb'],[10,'KCs'],[70,'KCb']].map(([x,type])=>({x,y:0,type}));
const tissue = {cells,receptors:{IL17RA:[0,2],TNFRSF1A:[]}};
const hybrid = receptorWeights(tissue,'hybrid');
assert.equal(hybrid.IL17[0],1);
assert.equal(hybrid.IL17[2],1);
assert.equal(hybrid.IL17[3], 1.5/4);
assert.ok(Math.abs(hybrid.IL17[1] - (1+8*1.5/4)/9) < 1e-6);
assert.ok(hybrid.TNF[1]>0 && hybrid.TNF[1]<1);
assert.equal(hybrid.IL22,undefined);
assert.equal(receptorWeights({cells},'hybrid').IL17, undefined);
assert.equal(receptorWeights(tissue,'rna').IL17[1],0);
const T = {...rec,cells:rec.cells.map(([x,y,g])=>({x,y,type:G2T[rec.groups[g]]||'OTH'}))};
const run=(m,p=PERTS[0])=>simulate(T,p,700,252,150,50,fieldRef(50),m);
const original=run(), w=receptorWeights(T,'hybrid'), h=run(w);
assert.deepEqual(original,run(receptorWeights(T,'type')));
assert.deepEqual(original.F.IL23,h.F.IL23);
assert.notDeepEqual(original.F.IL17,h.F.IL17);
const blocked=run(w,{k:'rcpt',t:'IL17'});
for(const [i,c] of T.cells.entries()){
  const idx=Math.round(c.y/GH)*h.nx+Math.round(c.x/GH);
  assert.equal(h.received.IL17[i],Math.fround(h.F.IL17[idx]*w.IL17[i]));
  if(Math.hypot(c.x-700,c.y-252)<=150)assert.equal(Math.abs(blocked.received.IL17[i]),0);
}
assert.deepEqual(original,run());
`,{rec,assert});
console.log('Receptor availability, uptake, blockade and baseline checks passed.');
