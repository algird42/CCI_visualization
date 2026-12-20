const G2T={KC_basal:'KCb',KC_suprabasal:'KCs',KC_appendage:'APP',Melanocyte:'MEL',Fibroblast:'FIB',Endothelial:'END',Pericyte_SMC:'PER',Schwann_neural:'SCH',T_TRM:'TH17',Treg:'T',T_other:'T',ILC_NK:'NK',B_plasma:'B',DC:'DC',LC:'DC',Mono_Mac:'MAC',Mast_cell:'MAST',Neutrophil:'NEU'};
const sig=z=>1/(1+Math.exp(-z));
// ---- Layer 1: ligand field model ----
// keratinocyte response weights fitted on 383k KC from 109 Haniffa Xenium sections (scripts/train_response.py)
const KW={b:-3.5726,s:1.1338,IL17:7.8821,IL22:1.2021,TNF:0.2353,IL13:0}; // fitted IL-13 weight was -0.29 (AD sections have IL-13 but a low score built from IL-17 target genes); set to 0, a cytokine is not made protective by confounding
// For each cytokine, the steady state of  D∇²c − k·c − u(x)·c + s(x) = 0  on an 8 µm grid (red-black SOR, no-flux edges).
// s: secretion of source cells = type weight × (baseline + measured transcripts of that cytokine), × T-cell activation for T-cell cytokines;
// k = D/λ² (λ = signal range slider); u: uptake by receptor-bearing cells; an antibody adds a sink inside the circle;
// a receptor blocker removes uptake and signalling there. Field units: see fieldRef.
const FL=[
 {id:'IL23',lab:'IL-23',lr:'IL23A-IL23R',genes:['IL23A'],src:{DC:1,MAC:.3},rcv:['TH17','T']},
 {id:'IL17',base:0,lab:'IL-17A/F',lr:'IL17A-IL17RA',genes:['IL17A','IL17F'],src:{TH17:1,T:.3,NK:.3},gate:1,rcv:['KCb','KCs']},
 {id:'IL22',base:0,lab:'IL-22',lr:'IL22-IL22RA1',genes:['IL22'],src:{TH17:.6,T:.3,NK:.4},gate:1,rcv:['KCb','KCs']},
 {id:'TNF',base:.1,lab:'TNF',lr:'TNF-TNFRSF1A',genes:['TNF'],src:{DC:.6,MAC:.6,TH17:.3,T:.2},gate:1,rcv:['KCb','KCs']},
 {id:'IL13',base:0,lab:'IL-13 / IL-4',lr:'IL13-IL4R',genes:['IL13','IL4'],src:{TH17:.6,T:.4,MAST:.5,NK:.3},gate:1,rcv:['KCb','KCs']},
 {id:'IFNG',base:0,lab:'IFN-γ',lr:'IFNG-IFNGR1',genes:['IFNG'],src:{TH17:.5,T:.5,NK:.6},gate:1,rcv:['KCb','KCs']},
 {id:'CXCL8',kh:20,lab:'CXCL8',lr:'CXCL8-CXCR2',genes:[],src:{KCb:1,KCs:1},kc:1,rcv:['NEU']},
 {id:'CCL20',kh:20,lab:'CCL20',lr:'CCL20-CCR6',genes:['CCL20'],src:{KCb:1,KCs:1},kc:1,rcv:['TH17','DC']}];
const FLI=Object.fromEntries(FL.map(f=>[f.id,f]));
const PERTS=[
 {k:'none',label:'No intervention'},
 {k:'ab',t:'IL23',label:'Anti-IL-23 antibody (neutralises IL-23)'},
 {k:'ab',t:'IL17',label:'Anti-IL-17A antibody (neutralises IL-17)'},
 {k:'ab',t:'TNF',label:'Anti-TNF antibody (neutralises TNF)'},
 {k:'rcpt',t:'IL13',label:'Anti-IL-4Rα (blocks the IL-4 / IL-13 receptor)'},
 {k:'inj',t:'IL17',label:'IL-17A injected at the circle centre'},
 {k:'inj',t:'IL23',label:'IL-23 injected at the circle centre'},
 {k:'inj',t:'IL13',label:'IL-13 injected at the circle centre'},
 {k:'remove',t:'TH17',label:'Remove TRM cells'},
 {k:'remove',t:'DC',label:'Remove dendritic cells'},
 {k:'remove',t:'NEU',label:'Remove neutrophils'}];
// Regional blockers shared by Studio and the pathway map.
const regionalBlockers = new Map(PERTS.flatMap((p,index)=>
  ['ab','rcpt'].includes(p.k) ? [[p.t,index]] : []));
// receptor occupancy x/(1+x): half-occupied at x = 1
const occ=x=>x/(1+x);
const GH=8,BASE=.3,UPT=.08,KAB=.6,INJ=40,TGATE=['TH17','T','NK'];
function solve(nx,ny,src,upt,lam){
 const c=new Float32Array(nx*ny),k=(GH/lam)**2,om=1.9;
 for(let it=0;it<500;it++){let dm=0,mx=1e-12;
  for(let col=0;col<2;col++)for(let y=0;y<ny;y++){const r=y*nx;for(let x=(y+col)&1;x<nx;x+=2){const i=r+x;
   let nb=0,q=0;if(x>0){nb+=c[i-1];q++}if(x<nx-1){nb+=c[i+1];q++}if(y>0){nb+=c[i-nx];q++}if(y<ny-1){nb+=c[i+nx];q++}
   const d=om*((nb+src[i])/(q+k+upt[i])-c[i]);c[i]+=d;const ad=d<0?-d:d;if(ad>dm)dm=ad;if(c[i]>mx)mx=c[i]}}
  if(it>20&&dm<2e-4*mx)break}
 return c}
// One scenario. ref: {IL17:level,...} or null to measure this section's own levels (used for the reference section).
// Sparse arrays contain indices in the same order as T.cells. An absent key
// means unmeasured, while [] means measured with no positive cells.
const receptorGenes = {IL17:'IL17RA', IL22:'IL22RA1', TNF:'TNFRSF1A'};
function receptorWeights(T, mode) {
  if (!T.receptors || mode === 'type') return {};
  const weights = {};
  const neighbours = mode === 'hybrid' ? spatialNeighbours(T.cells, 30) : null;
  for (const [axis, gene] of Object.entries(receptorGenes)) {
    const indices = T.receptors[gene];
    if (!Array.isArray(indices)) continue;
    const hit = new Uint8Array(T.cells.length);
    for (const i of indices) hit[i] = 1;
    const values = new Float32Array(hit.length).fill(1);
    for (const layer of FLI[axis].rcv) {
      const members = [];
      let positive = 0;
      T.cells.forEach((c,i) => {
        if (c.type === layer) { members.push(i); positive += hit[i]; }
      });
      // Jeffreys smoothing within each layer. Eight prior observations
      // keep isolated cells and tiny neighbourhoods from dominating.
      const prior = (positive + 0.5) / (members.length + 1);
      for (const i of members) {
        if (hit[i]) continue;
        if (mode === 'rna') { values[i] = 0; continue; }
        if (!neighbours) { values[i] = prior; continue; }
        let count = 0, detected = 0;
        for (const j of neighbours[i]) {
          if (T.cells[j].type !== layer) continue;
          count++;
          detected += hit[j];
        }
        values[i] = (detected + 8 * prior) / (count + 8);
      }
    }
    weights[axis] = values;
  }
  return weights;
}

function simulate(T,pert,cx,cy,R,lam,ref,availability={},responseNet=GNN){

 const C=T.cells,n=C.length,nx=Math.floor((T.width||1000)/GH)+1,ny=Math.floor((T.height||560)/GH)+1,N=nx*ny,ty=C.map(c=>c.type);
 const vox=C.map(c=>Math.min(ny-1,Math.max(0,Math.round(c.y/GH)))*nx+Math.min(nx-1,Math.max(0,Math.round(c.x/GH))));
 const alive=new Uint8Array(n).fill(1),w=new Float32Array(n),inR=new Uint8Array(n);
 for(let i=0;i<n;i++){const d=Math.hypot(C[i].x-cx,C[i].y-cy);inR[i]=d<=R;w[i]=d<=R?1:Math.exp(-(d-R)/15);
  if(pert.k==='remove'&&ty[i]===pert.t&&inR[i])alive[i]=0}
 const wv=new Float32Array(N);for(let y=0;y<ny;y++)for(let x=0;x<nx;x++){const d=Math.hypot(x*GH-cx,y*GH-cy);wv[y*nx+x]=d<=R?1:Math.exp(-(d-R)/15)}
 const cnt={};for(const f of FL){const m=new Float32Array(n);for(const g of f.genes)for(const [i,v] of (T.expr&&T.expr[g]||[]))if(i<n)m[i]+=v;cnt[f.id]=m}
 const X={},F={},SRC={},R0=ref||{},aT=new Float32Array(n),sK=new Float32Array(n),aN=new Float32Array(n);
 const field=f=>{const sensitivity=availability[f.id];const src=new Float32Array(N),upt=new Float32Array(N),s=new Float32Array(n),rb=pert.k==='rcpt'&&pert.t===f.id;
  for(let i=0;i<n;i++){if(!alive[i])continue;const wt=f.src[ty[i]];
   if(wt){let v=wt*((f.base??BASE)+cnt[f.id][i]);if(f.gate&&TGATE.includes(ty[i]))v*=.2+.8*aT[i];if(f.kc)v*=sK[i];s[i]=v;src[vox[i]]+=v}
   if(f.rcv.includes(ty[i]))upt[vox[i]]+=UPT*(sensitivity?.[i]??1)*(rb?1-w[i]:1)}
  if(pert.k==='ab'&&pert.t===f.id)for(let v=0;v<N;v++)upt[v]+=KAB*wv[v];
  let inj=null;if(pert.k==='inj'&&pert.t===f.id){inj=[];for(let y=0;y<ny;y++)for(let x=0;x<nx;x++)if(Math.hypot(x*GH-cx,y*GH-cy)<=12)inj.push(y*nx+x);inj.forEach(v=>src[v]+=INJ/inj.length)}
  const c=solve(nx,ny,src,upt,lam);let lv=R0[f.id];
  if(lv==null){const v=[];for(let i=0;i<n;i++)if(f.rcv.includes(ty[i]))v.push(c[vox[i]]);v.sort((a,b)=>a-b);lv=R0[f.id]=Math.max(1e-6,v.length?v[Math.floor(v.length*.9)]:1)}
  for(let v=0;v<N;v++)c[v]/=lv;
  const x=new Float32Array(n);for(let i=0;i<n;i++)x[i]=c[vox[i]]*(sensitivity?.[i]??1)*(rb?1-w[i]:1);
  F[f.id]=c;X[f.id]=x;SRC[f.id]={s,inj:inj&&inj.length?1:0}};
 field(FLI.IL23);for(let i=0;i<n;i++)if(TGATE.includes(ty[i])&&alive[i])aT[i]=sig(4*(occ(X.IL23[i])-.4));
 for(const id of ['IL17','IL22','TNF','IL13','IFNG'])field(FLI[id]);
 for(let i=0;i<n;i++)if((ty[i]==='KCb'||ty[i]==='KCs')&&alive[i])sK[i]=sig(KW.b+KW.s*(ty[i]==='KCs')+KW.IL17*occ(X.IL17[i])+KW.IL22*occ(X.IL22[i])+KW.TNF*occ(X.TNF[i])+KW.IL13*occ(X.IL13[i]));
 field(FLI.CXCL8);field(FLI.CCL20);
 for(let i=0;i<n;i++)if(ty[i]==='NEU'&&alive[i])aN[i]=sig(-2+3*occ(X.CXCL8[i]));
 const state=C.map((c,i)=>!alive[i]?null:TGATE.includes(c.type)?aT[i]:c.type==='NEU'?aN[i]:(c.type==='KCb'||c.type==='KCs')?sK[i]:null);
 // who sends what: share each receiver's signal among source cells by a distance kernel (the field is linear in its sources)
 const inter=[],cut=4*lam;
 for(const f of FL){const S0=SRC[f.id],src=[];for(let j=0;j<n;j++)if(S0.s[j]>0)src.push(j);const acc={};
  for(let i=0;i<n;i++){if(!inR[i]||!alive[i]||!f.rcv.includes(ty[i]))continue;const sigv=X[f.id][i];if(!(sigv>0))continue;
   const sh={};let tot=0;
   for(const j of src){const d=Math.hypot(C[j].x-C[i].x,C[j].y-C[i].y);if(d>cut)continue;const v=S0.s[j]*Math.exp(-d/lam)/Math.sqrt(d+4);sh[ty[j]]=(sh[ty[j]]||0)+v;tot+=v}
   if(S0.inj){const d=Math.hypot(cx-C[i].x,cy-C[i].y);if(d<=cut){const v=INJ*Math.exp(-d/lam)/Math.sqrt(d+4);sh.INJ=(sh.INJ||0)+v;tot+=v}}
   if(!tot)continue;for(const t in sh){const k=t+'>'+ty[i];acc[k]=(acc[k]||0)+sigv*sh[t]/tot}}
  for(const k in acc){const [s,t]=k.split('>');inter.push({lr:f.lr,source:s,target:t,score:acc[k]})}}
 return {state,alive,inter,F,received:X,nx,ny,ref:R0,prog:responseNet?gnnPredict(T,X,alive,responseNet):null};
}

let GNN=null, hybridGNN=null;
function gnnInit(original, hybrid=null){
 GNN=prepareNetwork(original);
 hybridGNN=null;
 if(!hybrid)return;
 for(const key of ['types','fields','genes','programs','radius_um']){
  if(JSON.stringify(original[key])!==JSON.stringify(hybrid[key]))throw Error('Hybrid network mismatch: '+key);
 }
 if(GNN.W.h!==(hybrid.hidden||64))throw Error('Hybrid network width mismatch');
 hybridGNN=prepareNetwork(hybrid);
}
function responseNetwork(mode){
 if(mode==='hybrid' && !hybridGNN)throw Error('Hybrid GraphSAGE is unavailable');
 return mode==='hybrid'?hybridGNN:GNN;
}
function prepareNetwork(M){const f=(k,r,c)=>Float32Array.from(M.weights[k].flat());
 const d=M.types.length+M.fields.length,h=M.hidden||64,g=M.genes.length;
 M.W={s1:f('s1.weight'),b1:f('s1.bias'),n1:f('n1.weight'),s2:f('s2.weight'),b2:f('s2.bias'),n2:f('n2.weight'),o:f('out.weight'),bo:f('out.bias'),d,h,g};
 M.pidx=Object.fromEntries(Object.entries(M.programs).map(([p,gs])=>[p,gs.map(x=>M.genes.indexOf(x))]));return M}
function gnnAdj(T,radius){return T._adj ||= spatialNeighbours(T.cells,radius)}
function spatialNeighbours(C,r){const n=C.length,cs=r,grid=new Map();
 C.forEach((c,i)=>{const k=Math.floor(c.x/cs)+','+Math.floor(c.y/cs);(grid.get(k)||grid.set(k,[]).get(k)).push(i)});
 const nb=[];for(let i=0;i<n;i++){const gx=Math.floor(C[i].x/cs),gy=Math.floor(C[i].y/cs),l=[];
  for(let dx=-1;dx<=1;dx++)for(let dy=-1;dy<=1;dy++)for(const j of grid.get((gx+dx)+','+(gy+dy))||[])if(j!==i&&Math.hypot(C[j].x-C[i].x,C[j].y-C[i].y)<r)l.push(j);nb.push(l)}
 return nb}
function gnnPredict(T,X,alive,net=GNN){const W=net.W,{d,h,g}=W,C=T.cells,n=C.length,nb=gnnAdj(T,net.radius_um),ti=Object.fromEntries(net.types.map((t,i)=>[t,i])),nt=net.types.length;
 const x=new Float32Array(n*d);for(let i=0;i<n;i++){x[i*d+(ti[C[i].type]??ti.OTH)]=1;net.fields.forEach((f,k)=>{x[i*d+nt+k]=Math.min(occ(X[f][i]),net.occ_max?net.occ_max[f]:1)})}
 const layer=(inp,din,Ws,b,Wn)=>{const out=new Float32Array(n*h),agg=new Float32Array(din);
  for(let i=0;i<n;i++){if(!alive[i])continue;agg.fill(0);let q=0;for(const j of nb[i])if(alive[j]){q++;for(let k=0;k<din;k++)agg[k]+=inp[j*din+k]}
   if(q)for(let k=0;k<din;k++)agg[k]/=q;
   for(let o=0;o<h;o++){let v=b[o];const r=o*din;for(let k=0;k<din;k++)v+=Ws[r+k]*inp[i*din+k]+Wn[r+k]*agg[k];out[i*h+o]=v>0?v:0}}
  return out};
 const h1=layer(x,d,W.s1,W.b1,W.n1),h2=layer(h1,h,W.s2,W.b2,W.n2);
 const P=Object.fromEntries(Object.keys(net.programs).map(p=>[p,new Float32Array(n).fill(NaN)])),z=new Float32Array(g);
 const targets=['IL36G',...net.programs.T2].map(name=>({name,index:net.genes.indexOf(name),values:new Float32Array(n).fill(NaN)}));
 for(let i=0;i<n;i++){if(!alive[i]||(C[i].type!=='KCb'&&C[i].type!=='KCs'))continue;
  for(let o=0;o<g;o++){let v=W.bo[o];for(let k=0;k<h;k++)v+=W.o[o*h+k]*h2[i*h+k];z[o]=v}
  for(const target of targets)target.values[i]=z[target.index];
  for(const p in P){const ix=net.pidx[p];let v=0;for(const j of ix)v+=z[j];P[p][i]=v/ix.length}}
 for(const target of targets)P[target.name]=target.values;return P}

const FREF={};
function fieldRef(lam){if(FREF[lam])return FREF[lam];
 const nx=61,ny=61,src=new Float32Array(nx*ny),upt=new Float32Array(nx*ny);src[30*nx+30]=1;
 const c=solve(nx,ny,src,upt,lam),d=30/GH,i0=Math.floor(d),t=d-i0,U=c[30*nx+30+i0]*(1-t)+c[30*nx+30+i0+1]*t;
 return FREF[lam]=Object.fromEntries(FL.map(f=>[f.id,U*(f.kh||3)]))}
