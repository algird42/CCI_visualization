import json,sys,numpy as np
from pathlib import Path
p=Path.home()/'Portfolio/CCI_visualization'
sys.path[:0]=[str(p/'src'),str(p/'scripts')]
from export_studio_tissue import orient,cci_group,load_haniffa_xenium
r=json.load(open('../web/studio/data/PSO-L-CE5.json'))
a=load_haniffa_xenium(r['sample_id'])
xy=a.obsm['spatial']-np.array(r['window_origin_um'])
f=a.obs.celltype_fine
g=np.where(f=='Neutrophil','Neutrophil',cci_group(a.obs.celltype,f))
for size in ([1000,560],[560,1000]):
 m=((xy>=0)&(xy<size)).all(1)
 if m.sum()!=len(r['cells']):continue
 c,l=orient(xy[m],g[m])
 if [[round(float(x),1),round(float(y),1),r['groups'].index(t)] for (x,y),t in zip(c,l)]==r['cells']:break
else:raise ValueError()
import scipy.sparse as sp
b=a[m].copy()
for gene,v in r['expr'].items():
 if gene in b.var_names:assert [[i,int(n)] for i,n in enumerate(b[:,gene].X.toarray().ravel()) if n]==v
sp.save_npz('X.npz',b.X)
json.dump([b.obs_names.tolist(),b.var_names.tolist()],open('ids.json','w'))
print(b.shape)
for k in 'IL17A IL17F IL17RA IL17RC IL22 IL22RA1 IL10RB TNF TNFRSF1A IFNG IFNGR1'.split():
 if k in b.var_names:print(k,b[:,k].X.nnz)
