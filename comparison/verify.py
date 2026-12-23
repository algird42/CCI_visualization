import numpy as np,json,scipy.sparse as sp
from scipy.spatial.distance import cdist
r=json.load(open('../web/studio/data/PSO-L-CE5.json'))
xy=np.array(r['cells'])[:,:2]
t=np.array([r['groups'][i] for x,y,i in r['cells']])
rates=json.load(open('rates.json'));G=json.load(open('ids.json'))[1]
x=sp.load_npz('X.npz').astype(float);x=x.multiply(1e4/np.maximum(1,x.sum(1))).tocsr();x.data=np.log1p(x.data)
rec=x[:,[G.index(k) for k in rates]].toarray()
v=rec.max(1);v[v==0]=1;rec/=v[:,None]
small=np.where(rec>0,rec,1).min(1)<.3
rec[small]=np.where(rec[small]>0,.7*rec[small]+.3,0)
b=np.load('cac.npz')
for k,g,lig in [('IL17','IL17RA',['IL17A','IL17F']),('TNF','TNFRSF1A',['TNF']),('IL22','IL22RA1',['IL22'])]:
 w=rec[:,list(rates).index(g)]*rates[g]
 z=x[:,[G.index(j) for j in lig]].toarray().sum(1)
 d=cdist(xy[w>0],xy[z>0]);d[d==0]=1
 c=np.array([(t==i).sum() for i in t[z>0]])-(t[w>0,None]==t[z>0])
 h=np.where(d>1,1/np.maximum(d-1,1e-10)**2,0)
 y=(h/np.maximum(c,1)@z[z>0])*w[w>0]
 v=b[k+'_base'][w>0]; print(k,'relative shape error',np.max(abs(v/v.max()-y/y.max())))
