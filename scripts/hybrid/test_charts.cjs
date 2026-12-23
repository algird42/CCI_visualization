const fs = require('node:fs'), vm = require('node:vm'), assert = require('node:assert/strict');
const changes = require('../../web/studio/data/therapy_changes.json');
const read = file=>fs.readFileSync(require('node:path').resolve(__dirname,'../..',file),'utf8');
const [header,...rows] = read('reports/therapy_cv/predictions.tsv').trim().split(/\r?\n/);
const keys = header.split('\t');
const primary = rows.map(line=>Object.fromEntries(line.split('\t').map((v,i)=>[keys[i],v])))
  .filter(row=>row.primary==='True');
assert.equal(primary.length,52);
assert.equal(changes.length,52);
for (const row of primary) {
  const pair = changes.filter(r=>['disease','donor','program'].every(k=>row[k]===r[k]));
  assert.equal(pair.length,1);
  for (const k of ['observed','type','hybrid']) {
    assert.ok(Math.abs(pair[0][k]-Number(row[k])) < 1e-8);
  }
}
const render = vm.runInNewContext(read('web/studio/therapy-charts.js')+'\ntherapyCharts');
const html = render(changes);
assert.equal(html.match(/<caption>/g).length,8);
assert.equal(html.match(/<i style=/g).length,156);
assert.doesNotMatch(html,/NaN|Infinity|undefined/);
for(const id of new Set(changes.map(r=>r.donor)))assert.equal(html.split('>'+id+'</th>').length,5);
assert.throws(()=>render(changes.slice(1)),/Incomplete/);
console.log('Verified 52 donor-program pairs and 156 bars against held-out predictions.');
