import pandas as pd,numpy as np,matplotlib.pyplot as plt
from scipy.stats import rankdata
from matplotlib.patches import Circle
D=pd.read_table('cells.tsv.gz');M=pd.read_table('manifest.tsv').query('primary and state=="lesional"')
fig,axes=plt.subplots(4,6,figsize=(17,8.5))
fig.subplots_adjust(left=.078,right=.98,top=.81,bottom=.12,wspace=.065,hspace=.22)
fig.text(.032,.93,'Карты сигналов в бляшках четырёх доноров',fontsize=21,weight='bold',color='#17354b')
for i,r in enumerate(M.itertuples()):
 d=D[D.sid==r.sid]
 for j,k in enumerate(['IL17','IL22','TNF']):
  for h,method in enumerate(['Skin','CAC_base']):
   ax=axes[i,j*2+h];ax.set(xlim=(0,1000),ylim=(560,0),aspect='equal');ax.axis('off')
   v=d[k+'_'+method];pos=v>0
   ax.scatter(d.x,d.y,c='#dde3e9',s=3,lw=0)
   if pos.any():ax.scatter(d.x[pos],d.y[pos],c=rankdata(v[pos])/pos.sum(),s=4 if h==0 else 8,lw=0,vmin=0,vmax=1,cmap='viridis')
   ax.add_patch(Circle((700,252),150,fill=False,color='#c55437',lw=1))
   if i==0:ax.set_title(['SkinSignal','CellAgentChat'][h],fontsize=11,color='#395a70')
   if h==0 and j==0:ax.text(-.06,.5,r.donor,ha='right',va='center',transform=ax.transAxes,weight='bold',fontsize=14,color='#17354b')
   if i==0 and h==0:ax.text(1.03,1.39,['IL-17A/F','IL-22','TNF'][j],transform=ax.transAxes,ha='center',fontsize=15,weight='bold',color='#17354b')
cb=fig.colorbar(plt.cm.ScalarMappable(cmap='viridis'),cax=fig.add_axes([.08,.068,.18,.012]),orientation='horizontal',ticks=[0,.5,1])
cb.ax.set_xticklabels(['ниже','медиана','выше'])
fig.text(.3,.052,'Цвет — ранг положительного сигнала внутри карты. Серый — ноль. Круг — зона локальной блокады.\nКаждая пара показывает те же кератиноциты. В CellAgentChat точки увеличены для читаемости.',fontsize=11,color='#25465b')
fig.savefig('maps.png',dpi=180)
