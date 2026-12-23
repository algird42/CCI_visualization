import numpy as np,pandas as pd,scipy.sparse as sp,anndata as ad,torch,json,random
from model_setup import load_db,load_tf_db,train,load_model,feature_selection,add_rates
from preprocessor import setup_adata
from abm import CellModel
from pathlib import Path
random.seed(42); np.random.seed(42); torch.manual_seed(42)
r=json.load(open('../web/studio/data/PSO-L-CE5.json'))
ids,genes=json.load(open('ids.json'))
x=sp.load_npz('X.npz').astype('float32')
x=x.multiply(1e4/np.maximum(1,x.sum(1))).tocsr();x.data=np.log1p(x.data)
a=ad.AnnData(x,obs=pd.DataFrame({'ct':[r['groups'][i].replace('_','-') for _,_,i in r['cells']]},index=ids),var=pd.DataFrame(index=genes))
a.obsm['spatial']=np.array(r['cells'])[:,:2]
a=setup_adata(a,coordinates_key='spatial',batch_label=None,cell_type_label='ct',scale_for_mesa=True)
l,b,p=load_db(a); t,u=load_tf_db('human',a,b)
print(a.shape,len(l),len(b),len(t))
path=str(Path('fit.pt').resolve())
if not Path('rates.json').exists():
 mat,C=train(a,l,b,t,u,p,path=path,epochs=10,batch=128,lr=.05,device='cpu')
 rates=add_rates(feature_selection(load_model(path),mat,C,b,perc=100,n_shuffles=1,batch=128,seed=42,device='cpu'),b)
 json.dump(rates,open('rates.json','w'))
rates=json.load(open('rates.json'))
axes={'IL17':('IL17RA',['IL17A','IL17F']),'IL22':('IL22RA1',['IL22']),'TNF':('TNFRSF1A',['TNF'])}
used={k:v for k,v in l.items() if any(k in z for _,z in axes.values())}
m=CellModel(len(ids),a,used,{g:[] for g in b},rates,max_steps=1,delta=1,tau=2,dist=True)
agents=list(m.schedule.agents)
assert [c.id for c in agents]==list(range(len(ids)))
out={}
for name,(rec,lig) in axes.items():
 assert all(k in b[rec] for k in lig)
 print(name,rec,rates[rec])
 m.rec_uni={g:lig if g==rec else [] for g in b}
 saved=[(c,k,c.expression[k]) for c in agents for k in lig]
 for mode in ['base','noTRM','matched','block']:
  # Only the first step is evaluated. Reuse fixed geometry and clear all score accumulators.
  m.rates=rates.copy();m.rec_block=rec if mode=='block' else False;m._rate_override_applied=False
  m.output3={};m.output4={};m.results={};m.results2={}
  for c in agents:
   c.num_r=0
   allowed=['T-TRM','T-other','Treg']+(['DC','LC','Mono-Mac'] if name=='TNF' else ['ILC-NK'])
   if mode=='matched' and c.cluster not in allowed:
    for k in lig:c.expression[k]=0
   if mode=='noTRM' and c.cluster=='T-TRM':
    for k in lig:c.expression[k]=0
  m.step()
  for c,k,v in saved:c.expression[k]=v
  y=np.array([c.num_r for c in agents])
  assert np.isfinite(y).all()
  if mode=='block':assert not y.any()
  out[name+'_'+mode]=y
  print(mode,np.count_nonzero(y),y.sum())
np.savez('cac.npz',**out)
