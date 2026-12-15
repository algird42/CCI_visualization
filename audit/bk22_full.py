"""Export the entire BK22 section and identify original cells in the Studio circle."""
import json, sys
from pathlib import Path
import numpy as np
root=Path('/home/admin1/Portfolio/CCI_visualization')
sys.path[:0]=[str(root/'scripts'),str(root/'src')]
from export_studio_tissue import orient, cci_group, load_haniffa_xenium
d=json.loads((root/'web/studio/data/AD-L-BK22.json').read_text())
a=load_haniffa_xenium(d['sample_id'])
xy=np.asarray(a.obsm['spatial'],float)
fine=a.obs.celltype_fine
groups=np.where(fine=='Neutrophil','Neutrophil',cci_group(a.obs.celltype,fine))
origin=np.array(d['window_origin_um'])
for size in ([1000,560],[560,1000]):
    mask=((xy>=origin)&(xy<origin+size)).all(axis=1)
    if mask.sum()!=len(d['cells']): continue
    pts,labels=orient(xy[mask]-origin,groups[mask])
    cells=[[round(float(x),1),round(float(y),1),d['groups'].index(g)] for (x,y),g in zip(pts,labels)]
    if cells==d['cells']:break
else: raise ValueError('window mismatch')
local=np.hypot(np.array(cells)[:,0]-239,np.array(cells)[:,1]-268)<=150
expr={}
for g in set(d['expr'])|{'IFNG'}:
    v=a[:,g].X.toarray().ravel()
    expr[g]=[[int(i),int(v[i])] for i in np.flatnonzero(v)]
coords=xy-xy.min(axis=0)
out=dict(cells=[[x,y,str(g)] for (x,y),g in zip(coords,groups)],expr=expr,width=int(np.ceil(coords[:,0].max()))+1,height=int(np.ceil(coords[:,1].max()))+1,roi=np.flatnonzero(mask)[local].tolist())
Path(sys.argv[1]).write_text(json.dumps(out))
print(len(xy),out['width'],out['height'])
