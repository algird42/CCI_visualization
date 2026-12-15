const fs=require('node:fs'),vm=require('node:vm');
const root=__dirname+'/../web/studio/';
const read=p=>JSON.parse(fs.readFileSync(p,'utf8'));
const context={full:read(process.argv[2]),win:read(root+'data/AD-L-BK22.json'),weights:read(root+'data/gnn_model.json'),geo:read(root+'pathways/dupilumab.json'),console};
vm.runInNewContext(fs.readFileSync(root+'signal-model.js','utf8')+`
gnnInit(weights);
const genes=weights.programs.T2, allROI=new Set(full.roi);
console.log(['exposure','population','layer','cells',...genes,'matches'].join('\\t'));
function analyze(rec,isFull){
  const cells=rec.cells.map(([x,y,g])=>({x,y,type:G2T[isFull?g:rec.groups[g]]||'OTH'}));
  const T={cells,width:rec.width,height:rec.height,expr:rec.expr};
  const R=isFull?Math.hypot(rec.width,rec.height)+1:150,cx=isFull?0:239,cy=isFull?0:268;
  const run=p=>simulate(T,p,cx,cy,R,50,fieldRef(50)).prog;
  const before=run(PERTS[0]),after=run(PERTS[regionalBlockers.get('IL13')]);
  for(const pop of isFull?['circle','full']:['circle']){
    for(const layer of ['all','KCb','KCs']){
      const indices=cells.flatMap((c,i)=>{
        const roi=isFull?allROI.has(i):Math.hypot(c.x-cx,c.y-cy)<=150;
        return (pop==='full'||roi)&&['KCb','KCs'].includes(c.type)&&(layer==='all'||layer===c.type)?[i]:[];
      });
      const ds=genes.map(g=>indices.reduce((s,i)=>s+after[g][i]-before[g][i],0)/indices.length);
      const matches=ds.filter((d,j)=>Math.sign(d)===Math.sign(geo[genes[j]].delta)).length;
      console.log([isFull?'full':'Studio circle',pop,layer,indices.length,...ds.map(d=>d.toFixed(7)),matches].join('\\t'));
    }
  }
}
analyze(win,false);analyze(full,true);
`,context);
