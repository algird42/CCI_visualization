import pandas as pd,numpy as np, matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.patches import FancyBboxPatch
R=pd.read_table('results.tsv').query('region=="window" and state=="lesional"')
fig=plt.figure(figsize=(11,6.6),facecolor='white');a=fig.add_axes([0,0,1,1]);a.set(xlim=(0,11),ylim=(0,6.6));a.axis('off')
def txt(x,y,s,size=12,color='#193247',bold=False,ha='left'):
 a.text(x,y,s,ha=ha,va='center',color=color,fontsize=size,weight='bold' if bold else 'normal')
txt(.48,6.06,'Сходство карт сигнала в псориатических бляшках',20,bold=True)
txt(.48,5.62,'CellAgentChat и SkinSignal   /   корреляция Спирмена среди кератиноцитов с РНК рецептора',11)
cm=LinearSegmentedColormap.from_list('corr',['#b95034','#f3d9cd','#f5f6f5','#8ed3c7','#06615d']);norm=TwoSlopeNorm(0,-1,1)
for j,(k,title) in enumerate(zip(['IL17','IL22','TNF'],['IL-17A/F','IL-22','TNF'])):
 x=1.56+j*3.06
 txt(x+1.4,4.97,title,15,bold=True,ha='center')
 for h,lab in enumerate(['Основной','Повтор']):
  xc=x+.69+h*1.43;txt(xc,4.57,lab,10,ha='center')
  for i,donor in enumerate(['CE3','CE4','CE5','CE6']):
   y=4.03-i*.74
   if not j and not h:txt(.48,y,donor,14,bold=True)
   r=R[(R.axis==k)&(R.donor==donor)&(R.primary==(h==0))].iloc[0]
   v=r.rho_pos;col='#e6e9ed' if pd.isna(v) else cm(norm(v))
   a.add_patch(FancyBboxPatch((xc-.68,y-.335),1.36,.67,boxstyle='round,pad=0.005,rounding_size=0.055',fc=col,ec='none'))
   ink='white' if v>.70 else '#163044'
   txt(xc,y+.09,'—' if pd.isna(v) else f'{v:.2f}'.replace('.',','),14,ink,True,'center')
   txt(xc,y-.16,f'n = {r.rec_pos}',9,ink,False,'center')
txt(.48,.98,'Чем ближе к 1, тем лучше совпадает порядок клеток по силе сигнала.  n — число клеток с РНК рецептора.',10)
txt(.48,.64,'Прочерк означает, что корреляцию нельзя вычислить. Повторные срезы относятся к тем же донорам.',10)
fig.savefig('donors.png',dpi=180)
