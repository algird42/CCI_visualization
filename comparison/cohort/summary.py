import pandas as pd,numpy as np,json
from pathlib import Path
df=pd.read_table('results.tsv');M=pd.read_table('manifest.tsv')
assert len(df)==34*12 and len(M)==34 and df.sid.nunique()==34
A=df.query('region=="window"').copy()
L=A.query('state=="lesional" and primary')
B=A.query('state=="lesional" and replicate')
summary=[]
for k in ['IL17','IL22','TNF']:
 l=L[L.axis==k].set_index('donor');b=B[B.axis==k].set_index('donor')
 for metric in ['rho_pos','rho_matched_pos','rho_all','CAC_TRM_drop_pct','Skin_TRM_drop_pct']:
  v=l[metric];w=b[metric];loo=[v.drop(d).median() for d in v.index]
  summary.append(dict(axis=k,metric=metric,estimable=v.count(),median=v.median(),low=v.min(),high=v.max(),loo_min=min(loo),loo_max=max(loo),replicate_pairs=(v-w).count(),replicate_median_abs_diff=(v-w).abs().median(),replicate_max_abs_diff=(v-w).abs().max()))
S=pd.DataFrame(summary)
print(S.round(3).to_string(index=False));S.to_csv('robustness.tsv',sep='\t',index=False,float_format='%.7g')
print(A.query('primary').pivot(index=['state','donor'],columns='axis',values='rho_pos').round(3))
print(A.query('state=="lesional"')[['donor','primary','axis','rho_pos','rho_matched_pos','CAC_TRM_drop_pct','Skin_TRM_drop_pct','ligand_cells','allowed_sources']].round(3).to_string(index=False))
out=[]
for h in M.itertuples():
 d=Path(h.sid);r=json.load(open(d/'window.json'));a=json.load(open(d/'global.json'));local=json.load(open(d/'skin.json'))
 x,y,t=np.array(r['cells']).T;kc=np.isin(np.array(r['groups'])[t.astype(int)],['KC_basal','KC_suprabasal'])
 for k in ['IL17','TNF']:
  z=np.array(a['out'][k],float);u=np.array(local['out'][k],float);assert np.array_equal(z[:,0],u[:,0])
  circle=kc&(np.hypot(x-700,y-252)<=150)
  for region,m,v in [('window',kc,z),('circle',circle,u)]:
   if not m.any():continue
   ex=v[m,3].mean()-a['nl'][k]
   out.append(dict(sid=h.sid,donor=h.donor,state=h.state,primary=h.primary,region=region,axis=k,n=m.sum(),mean_field=v[m,0].mean(),field_drop_pct=100*(1-v[m,1].sum()/v[m,0].sum()) if v[m,0].sum()>0 else np.nan,program_delta=v[m,2].mean(),excess=ex,excess_drop_pct=-100*v[m,2].mean()/ex if ex>.15 else np.nan))
P=pd.DataFrame(out);P.to_csv('antibodies.tsv',sep='\t',index=False,float_format='%.8g')
print(P.query('primary and state=="lesional"').round(4).to_string(index=False))
print(M[['n','kc']].sum())
print(df.query('state=="lesional" and primary and region in ["basal","suprabasal"]').pivot(index=['donor','region'],columns='axis',values='rho_pos').round(3))
