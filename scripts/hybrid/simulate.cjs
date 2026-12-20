// Run the same engine as the browser. Work in a local directory with prepared inputs.
const fs = require('node:fs'), path = require('node:path'), vm = require('node:vm');
const root = path.resolve(__dirname, '../../web/studio');
const read = f => JSON.parse(fs.readFileSync(f, 'utf8'));
const model = fs.readFileSync(path.join(root, 'signal-model.js'), 'utf8');
const weights = read(path.join(root, 'data/gnn_model.json'));
const context = vm.createContext({weights});
vm.runInContext(model + `
gnnInit(weights);
function compare(r) {
  const cells = r.cells.map(([x,y,g])=>({x,y,type:G2T[r.groups[g]]||'OTH'}));
  const T = {...r, cells}, output = {};
  const muted = {...T, expr:{...T.expr}};
  for (const id of Object.keys(receptorGenes)) {
    for (const g of FLI[id].genes)
      muted.expr[g] = T.expr[g].filter(([i])=>cells[i].type!=='TH17');
  }
  for (const mode of ['type','rna','prior','hybrid']) {
    const availability = receptorWeights(T, mode);
    const run = (t,p)=>simulate(t,p,700,252,150,50,fieldRef(50),availability);
    const base = run(T, PERTS[0]);
    const full = mode === 'type' || mode === 'hybrid';
    // Parallel silencing is valid here: IL17, IL22 and TNF feed no other evaluated axis.
    const silent = full && run(muted, PERTS[0]);
    output[mode] = {};
    for (const id of Object.keys(receptorGenes)) {
      const row = {signal:Array.from(base.received[id])};
      if (full) {
        row.muted = Array.from(silent.received[id]);
        if (regionalBlockers.has(id)) {
          const after = run(T, PERTS[regionalBlockers.get(id)]);
          row.delta = cells.map((_,i)=>after.prog[id][i]-base.prog[id][i]);
        }
      }
      output[mode][id] = row;
    }
  }
  return output;
}
`, context);
for (const sid of fs.readFileSync('manifest.tsv','utf8').trim().split('\n').slice(1).map(l=>l.split('\t')[1])) {
  if (!/^s\d+$/.test(sid)) throw Error('Invalid window ID');
  const results = context.compare(read(sid+'/input.json'));
  fs.writeFileSync(sid+'/models.json',JSON.stringify(results));
  console.log(sid);
}
