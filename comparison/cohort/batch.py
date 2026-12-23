import numpy as np,pandas as pd,scipy.sparse as sp,anndata as ad,torch,json,random
from model_setup import load_db,load_tf_db,train,load_model,feature_selection,add_rates
from preprocessor import setup_adata
from abm import CellModel
from pathlib import Path
random.seed(42); np.random.seed(42); torch.manual_seed(42)
import os,gc
def run():
 r=json.load(open('window.json'))
 ids,genes=json.load(open('ids.json'))
 x=sp.load_npz('X.npz').astype('float32')
 x=x.multiply(1e4/np.maximum(1,x.sum(1))).tocsr();x.data=np.log1p(x.data)
 a=ad.AnnData(x,obs=pd.DataFrame({'ct':[r['groups'][i].replace('_','-') for _,_,i in r['cells']]},index=ids),var=pd.DataFrame(index=genes))
 a.obsm['spatial']=np.array(r['cells'])[:,:2]
 a=setup_adata(a,coordinates_key='spatial',batch_label=None,cell_type_label='ct',scale_for_mesa=True)
 l,b,p=load_db(a)
 rates=json.load(open('../../rates.json'))
 assert set(rates)==set(b)
 axes={'IL17':('IL17RA',['IL17A','IL17F']),'IL22':('IL22RA1',['IL22']),'TNF':('TNFRSF1A',['TNF'])}
 used={k:v for k,v in l.items() if any(k in z for _,z in axes.values())}
 m=CellModel(len(ids),a,used,{g:[] for g in b},rates,max_steps=1,delta=1,tau=2,dist=True)
 agents=list(m.schedule.agents)
 assert [c.id for c in agents]==list(range(len(ids)))
 # Cache normalized distances only for cells with a relevant receptor.
 from abm import _torch_pairwise_distances
 D=_torch_pairwise_distances(m._distance_coords,device='cpu')
 D.fill_diagonal_(1)
 lo=D[D>0].min()
 D=((D-lo)/(D.max()-lo)*100).numpy()
 clusters={k:np.array([c.id for c in v]) for k,v in m.clusters.items()}
 out={}
 for name,(rec,lig) in axes.items():
  assert all(k in b[rec] for k in lig)
  print(name,rec,rates[rec])
  m.rec_uni={g:lig if g==rec else [] for g in b}
  active=[c for c in agents if c.expression[rec]>0]
  m.distances={c:{cl:D[c.id,idx].tolist() for cl,idx in clusters.items()} for c in active}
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
   m.ligs=m.calc_ligands()
   m.modify_db()
   m.output={};m.output2={};m.rec_score=[]
   for c in active:c.step()
   for c,k,v in saved:c.expression[k]=v
   y=np.array([c.num_r for c in agents])
   assert np.isfinite(y).all()
   if mode=='block':assert not y.any()
   out[name+'_'+mode]=y
   print(mode,np.count_nonzero(y),y.sum())
 np.savez('cac.npz',**out)

for d in sorted(Path('.').glob('s[0-9]*'),key=lambda p:(p.name!='s083',p.name)):
 if not (d/'window.json').exists() or ((d/'cac.npz').exists() and not os.getenv('FORCE_COHORT')):continue
 print(d)
 os.chdir(d);run();os.chdir('..');gc.collect()
