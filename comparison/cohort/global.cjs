const fs=require('fs'),vm=require('vm'),root='../../web/studio/',read=p=>JSON.parse(fs.readFileSync(root+'data/'+p+'.json'));
vm.runInNewContext(fs.readFileSync(root+'signal-model.js','utf8')+`
gnnInit(weights);
const cells=r.cells.map(([x,y,g])=>({x,y,type:G2T[r.groups[g]]||'OTH'})),T={cells,expr:r.expr,width:r.width,height:r.height};
const run=i=>simulate(T,PERTS[i],700,252,1500,50,fieldRef(50)),base=run(0),out={};
for(const [id,p] of [['IL17',2],['TNF',3],['IL22',0]]){
const silenced=simulate({...T,expr:Object.fromEntries(Object.entries(T.expr).map(([g,v])=>[g,FLI[id].genes.includes(g)?v.filter(([j])=>cells[j].type!=='TH17'):v]))},PERTS[0],700,252,1500,50,fieldRef(50));
const a=run(p),get=(b,c)=>b.F[id][Math.round(c.y/GH)*b.nx+Math.round(c.x/GH)];
out[id]=cells.map((c,i)=>[get(base,c),get(a,c),p?a.prog[id][i]-base.prog[id][i]:null,p?r.prog[id][i]:null,get(silenced,c)]);
}
write(JSON.stringify({out,nl:weights.ref_nl.psoriasis}));
`,{r:JSON.parse(fs.readFileSync(process.argv[2]+'/window.json')),weights:read('gnn_model'),write:s=>fs.writeFileSync(process.argv[2]+'/global.json',s)});
