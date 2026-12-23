import numpy as np,pandas as pd,scipy.sparse as sp,json
from scipy.stats import spearmanr
from pathlib import Path
df=pd.read_table('manifest.tsv');rows=[];cells=[]
def rho(x,y):
 if len(x)<3 or not np.ptp(x) or not np.ptp(y):return np.nan
 return spearmanr(x,y).statistic
def drop(x,y):
 return (1-y.sum()/x.sum())*100 if x.sum()>0 else np.nan
for h in df.itertuples():
 d=Path(h.sid)
 if not (d/'cac.npz').exists() or not (d/'skin.json').exists():continue
 a=json.load(open(d/'skin.json'));b=np.load(d/'cac.npz');r=json.load(open(d/'window.json'))
 ids,G=json.load(open(d/'ids.json'));X=sp.load_npz(d/'X.npz')
 x,y,t=np.array(r['cells']).T;g=np.array(r['groups'])[t.astype(int)]
 kc=np.isin(g,['KC_basal','KC_suprabasal']);circle=np.hypot(x-700,y-252)<=150
 assert kc.sum()==h.kc
 if h.studio=='PSO-L-CE5':
  assert a==json.load(open('../skin.json'))
  old=np.load('../cac.npz')
  for key in old.files:np.testing.assert_array_equal(b[key],old[key])
 c=pd.DataFrame(dict(sid=h.sid,cell=ids,group=g,x=x,y=y,circle=circle))
 for k,rec,lig in [('IL17','IL17RA',['IL17A','IL17F']),('IL22','IL22RA1',['IL22']),('TNF','TNFRSF1A',['TNF'])]:
  z=np.array(a['out'][k],float);s=z[:,0];v=b[k+'_base'];w=b[k+'_matched']
  pos=X[:,G.index(rec)].toarray().ravel()>0
  lpos=X[:,[G.index(u) for u in lig]].sum(1).A1>0
  allowed=np.isin(g,['T_TRM','T_other','Treg']+(['DC','LC','Mono_Mac'] if k=='TNF' else ['ILC_NK']))
  assert not v[~pos].any() and not b[k+'_block'].any()
  c[rec]=pos;c[k+'_Skin']=s;c[k+'_Skin_noTRM']=z[:,4]
  for mode in ['base','matched','noTRM','block']:c[k+'_CAC_'+mode]=b[k+'_'+mode]
  if k!='IL22':c[k+'_Skin_ab']=z[:,1];c[k+'_prog_delta']=z[:,2]
  for reg,m in [('window',kc),('circle',kc&circle),('basal',g=='KC_basal'),('suprabasal',g=='KC_suprabasal')]:
   q=m&pos
   row=dict(sid=h.sid,donor=h.donor,state=h.state,primary=h.primary,replicate=h.replicate,axis=k,region=reg,n=m.sum(),rec_pos=q.sum(),cac_positive=sum(v[m]>0),skin_positive=sum(s[m]>0),ligand_cells=lpos.sum(),allowed_sources=(allowed&lpos).sum(),trm_sources=((g=='T_TRM')&lpos).sum(),rho_all=rho(s[m],v[m]),rho_pos=rho(s[q],v[q]),rho_matched_pos=rho(s[q],w[q]),CAC_TRM_drop_pct=drop(v[m],b[k+'_noTRM'][m]),Skin_TRM_drop_pct=drop(s[m],z[m,4]),Skin_TRM_drop_pos_pct=drop(s[q],z[q,4]),CAC_matched_pct=100*w[m].sum()/v[m].sum() if v[m].sum() else np.nan)
   if k!='IL22' and m.any():
    ex=z[m,3].mean()-a['nl'][k]
    row.update(field_drop_pct=drop(s[m],z[m,1]),prog_delta=z[m,2].mean(),excess=ex,prog_excess_drop_pct=-100*z[m,2].mean()/ex if ex>.15 else np.nan)
   rows.append(row)
 cells.append(c[kc])
R=pd.DataFrame(rows);R.to_csv('results.tsv',sep='\t',index=False,float_format='%.9g')
pd.concat(cells).to_csv('cells.tsv.gz',sep='\t',index=False,float_format='%.9g')
L=R.query("state=='lesional' and region=='window'")
print(len(R),len(cells))
print(L[['sid','axis','rec_pos','allowed_sources','trm_sources','rho_all','rho_pos','rho_matched_pos','CAC_TRM_drop_pct','Skin_TRM_drop_pct']].round(3).to_string(index=False))
