import sys,json,numpy as np,pandas as pd,scipy.sparse as sp
from pathlib import Path
p=Path.home()/'Portfolio/CCI_visualization'
sys.path[:0]=[str(p/'src'),str(p/'scripts')]
import export_studio_tissue as est
web=Path('../../web/studio/data')
M=json.load(open(web/'gnn_model.json')); genes=M['genes']
ref={json.load(open(f))['sample_id']:f for f in web.glob('PSO-*.json')}
df=pd.read_table('../../audit/sections.tsv').query("disease=='psoriasis'").copy()
df['primary']=df.reason.eq('included')
df['studio']=df.sample_id.map(lambda k:ref[k].stem if k in ref else '')
df=df.sort_values(['state','primary','donor'],ascending=[True,False,True])
def relaxed(xy,g):
 kc=np.isin(g,list(est.KC));imm=np.isin(g,list(est.IMM));lo=xy.min(0);hi=xy.max(0)
 valid=[]
 for w,h in [(1000,560),(560,1000)]:
  for x0 in np.arange(lo[0],max(lo[0]+1,hi[0]-w),100):
   mx=(xy[:,0]>=x0)&(xy[:,0]<x0+w)
   for y0 in np.arange(lo[1],max(lo[1]+1,hi[1]-h),100):
    mask=mx&(xy[:,1]>=y0)&(xy[:,1]<y0+h)
    if mask.sum()==0:continue
    f=kc[mask].mean()
    if .2<=f<=.6:valid.append((mask.sum(),imm[mask].sum()*(1-abs(f-.4)),x0,y0,w,h))
 for cutoff in [1000,500,1]:
  sub=[v[1:] for v in valid if v[0]>=cutoff]
  if sub:return max(sub,key=lambda v:v[0]),cutoff
 raise ValueError('no eligible composition')
rows=[]
for i,row in df.iterrows():
 sid='s%03d'%i;d=Path(sid);d.mkdir(exist_ok=True)
 a=est.load_haniffa_xenium(row.sample_id);xy=np.asarray(a.obsm['spatial'],float)
 g=np.where(a.obs.celltype_fine=='Neutrophil','Neutrophil',est.cci_group(a.obs.celltype,a.obs.celltype_fine).astype(str))
 best=est.best_window(xy,g)
 cutoff=1500
 if best is None:best,cutoff=relaxed(xy,g)
 _,x0,y0,w,h=best
 m=((xy>=[x0,y0])&(xy<[x0+w,y0+h])).all(1)
 coords,gg=est.orient(xy[m]-[x0,y0],g[m]);groups=sorted(set(gg))
 cells=[[round(float(x),1),round(float(y),1),groups.index(t)] for (x,y),t in zip(coords,gg)]
 X=sp.csr_matrix(a.X[m]).astype(np.float32);vi={k:j for j,k in enumerate(a.var_names)}
 expr={k:[[int(j),int(v)] for j,v in enumerate(X[:,vi[k]].toarray().ravel()) if v] for k in est.LIGANDS}
 lib=np.maximum(X.sum(1).A1,1)
 Z=(np.log1p((sp.diags(100/lib)@X[:,[vi[k] for k in genes]]).toarray())-M['mu'])/M['sd']
 kc=np.isin(gg,list(est.KC))
 prog={k:[round(float(v),2) if c else None for v,c in zip(Z[:,[genes.index(u) for u in vals]].mean(1),kc)] for k,vals in M['programs'].items()}
 rec=dict(cells=cells,groups=groups,expr=expr,prog=prog,width=1000,height=560)
 if row.studio:
  orig=json.load(open(ref[row.sample_id]))
  for k in rec:assert rec[k]==orig[k],(sid,k)
 json.dump(rec,open(d/'window.json','w'));sp.save_npz(d/'X.npz',X)
 json.dump([a.obs_names[m].tolist(),a.var_names.tolist()],open(d/'ids.json','w'))
 rows.append(dict(min_cells=cutoff,sid=sid,sample=row.sample_id,donor=row.donor,state=row.state,primary=row.primary,studio=row.studio,replicate='replicate' in row.sample_id,n=len(gg),kc=kc.sum(),x0=x0,y0=y0,w=w,h=h))
 print(sid,row.donor,row.state,len(gg),kc.sum(),row.studio)
pd.DataFrame(rows).to_csv('manifest.tsv',sep='\t',index=False)
