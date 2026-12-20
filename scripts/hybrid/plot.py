"""Show changes in paired correlations, one dot per primary plaque."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

out = Path(__file__).resolve().parents[2] / 'reports/hybrid'
data = pd.read_table(out/'paired.tsv').query('primary and state=="lesional" and region=="window"')
fig, axes = plt.subplots(1, 2, figsize=(11, 6), sharey=True)
fig.subplots_adjust(left=.16, right=.97, top=.76, bottom=.16, wspace=.12)
fig.text(.04,.925,'SkinSignal and CellAgentChat  /  Psoriasis plaques',fontsize=18,weight='bold',color='#17354b')
colors = ['#77859b','#00796d']
fig.legend([Line2D([],[],color=c,marker='o',ls='') for c in colors],['Original','Hybrid'],
           loc='upper left',bbox_to_anchor=(.03,.90),ncol=2,frameon=False)
for ax,metric,title in zip(axes,['all','pos'],['All keratinocytes','Receptor RNA detected']):
    ax.set_title(title,fontsize=13,color='#17354b',loc='left',pad=10)
    ax.set_xlim(-.24,1.04)
    ax.set_xticks([-.2,0,.2,.4,.6,.8,1])
    ax.axvline(0,color='#c5d0d5',lw=1)
    ax.set_ylim(-.6,13.6)
    ax.set_yticks([])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,colors='#546977')
    for j,key in enumerate(['IL17','IL22','TNF']):
        for i,r in enumerate(data[data.axis==key].sort_values('donor').itertuples()):
            y = 13 - j*5 - i
            if ax==axes[0]:
                ax.text(-.28,y,r.donor,ha='right',va='center',color='#476175')
                if i==0:
                    ax.text(-.65,y,['IL-17A/F','IL-22','TNF'][j],weight='bold',va='center',color='#17354b')
            a,b = getattr(r,'type_'+metric), getattr(r,'hybrid_'+metric)
            if pd.isna(a) or pd.isna(b):
                ax.text(.04,y,'No IL-22 field',va='center',color='#69788c',fontsize=9)
                continue
            ax.plot([a,b],[y+.1,y-.1],lw=1.6,color='#c4ced7',zorder=2)
            ax.scatter([a,b],[y+.1,y-.1],c=colors,s=37,zorder=3,edgecolors='white',linewidths=.55)
    ax.set_xlabel('Spearman ρ',color='#476175')
fig.text(.04,.03,'One window per donor. Both methods use the same receptor RNA observations. Dots are offset vertically for readability.',fontsize=10,color='#476175')
fig.savefig(out/'agreement.png',dpi=180)
