import json,numpy as np,pandas as pd,scipy.sparse as sp
from scipy.stats import spearmanr,rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
r=json.load(open('../web/studio/data/PSO-L-CE5.json'))
x,y,t=np.array(r['cells']).T
kc=(t==6)|(t==7);roi=np.hypot(x-700,y-252)<=150
ids,genes=json.load(open('ids.json'));X=sp.load_npz('X.npz')
a=json.load(open('skin.json'));b=np.load('cac.npz')
df=pd.DataFrame(dict(index_studio=np.arange(len(t)),cell=ids,x_um=x,y_um=y,group=[r['groups'][int(i)] for i in t],circle=roi))
rows=[]
def drop(v,w):return 100*(1-w.sum()/v.sum()) if v.sum() else np.nan
def rho(v,w):return spearmanr(v,w).statistic if min(np.ptp(v),np.ptp(w)) else np.nan
fig,axes=plt.subplots(3,2,figsize=(12,11.8))
fig.subplots_adjust(left=.055,right=.945,bottom=.092,top=.878,hspace=.22,wspace=.065)
fig.text(.055,.957,'Псориаз   /   Xenium CE5',weight='bold',size=21,color='#162f47')
fig.text(.055,.924,'1 559 кератиноцитов   ·   окно 1 000 × 560 мкм   ·   окружность — область SkinSignal радиусом 150 мкм',size=11,color='#425871')
for j,(k,rec,title) in enumerate([('IL17','IL17RA','IL-17A/F'),('IL22','IL22RA1','IL-22'),('TNF','TNFRSF1A','TNF')]):
 z=np.array(a['out'][k],float);s=z[:,0];v=b[k+'_base'];w=b[k+'_matched']
 pos=X[:,genes.index(rec)].toarray().ravel()>0
 print(k,'nonzero',sum((v>0)&kc),'pos',sum(kc&pos))
 df[rec]=pos
 for mode in ['base','matched','noTRM','block']:df[k+'_CAC_'+mode]=b[k+'_'+mode]
 df[k+'_Skin']=s;df[k+'_Skin_noTRM']=z[:,4]
 if k!='IL22':
  df[k+'_Skin_antibody']=z[:,1];df[k+'_prog_delta']=z[:,2]
 for region,mask in [('window',kc),('circle',kc&roi),('basal',t==6),('suprabasal',t==7)]:
  q=mask&pos
  row=dict(axis=k,region=region,n=mask.sum(),rec_pos=q.sum(),cac_positive=sum(v[mask]>0),rho_all=rho(s[mask],v[mask]),rho_pos=rho(s[q],v[q]),rho_matched_pos=rho(s[q],w[q]),CAC_TRM_drop_pct=drop(v[mask],b[k+'_noTRM'][mask]),Skin_TRM_drop_pct=drop(s[mask],z[mask,4]),CAC_matched_pct=100*w[mask].sum()/v[mask].sum() if v[mask].sum() else np.nan)
  if k!='IL22':
   row.update(field_drop_pct=drop(s[mask],z[mask,1]),prog_delta=z[mask,2].mean(),prog_excess_drop_pct=-100*z[mask,2].mean()/(z[mask,3].mean()-a['nl'][k]))
  row['Skin_TRM_drop_pos_pct']=drop(s[q],z[q,4])
  rows.append(row)
 for h,score in enumerate([s,v]):
  ax=axes[j,h];ax.set(xlim=(0,1000),ylim=(560,0),aspect='equal');ax.axis('off')
  ax.scatter(x[kc],y[kc],s=5,color='#d9dfe5',lw=0)
  m=kc&(score>0);rank=rankdata(score[m])/m.sum()
  ax.scatter(x[m],y[m],s=9 if h==0 else 24,c=rank,cmap='viridis',vmin=0,vmax=1,lw=0)
  ax.add_patch(Circle((700,252),150,fill=False,color='#cc4e31',lw=1.6))
  ax.set_title((('SkinSignal   ·   поле' if h==0 else 'CellAgentChat   ·   входящий сигнал')+'\n' if not j else '')+title+'    /    '+str(m.sum())+' из 1 559',loc='left',size=12,color='#162f47',weight='bold')
d=pd.DataFrame(rows);d.to_csv('results.tsv',sep='\t',index=False,float_format='%.8g')
df[kc].to_csv('cells.tsv',sep='\t',index=False,float_format='%.9g')
print(d[d.region.isin(['window','circle'])].round(4).to_string(index=False))
cb=fig.colorbar(plt.cm.ScalarMappable(cmap='viridis'),cax=fig.add_axes([.055,.058,.23,.012]),orientation='horizontal',ticks=[0,.5,1])
cb.ax.set_xticklabels(['ниже','медиана','выше'])
fig.text(.33,.053,'Ранг среди положительных значений отдельно на каждой карте.\nСерый — ноль. Справа точки увеличены для читаемости.',fontsize=10,color='#425871')
fig.savefig('CE5.png',dpi=165)
