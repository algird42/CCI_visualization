"""Summarise held-out post-treatment biopsies and plot paired forecasts."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[2]/'reports/therapy_cv'
s = pd.read_table(OUT/'sections.tsv')
folds = pd.read_table(OUT/'folds.tsv')
# Include the unpaired week-12 biopsy for this cross-sectional diagnostic only.
post = s[s.section.isin(folds.loc[folds.condition=='treated','section'])]
print(post.groupby('disease').agg({'donor':'nunique','section':'nunique'}))
means = post.groupby(['disease','mode','donor','program'])[['observed','predicted','mse']].mean()
means['mae'] = abs(means.predicted - means.observed)
diagnostic = means.groupby(['disease','mode'])[['mae','mse']].mean()
diagnostic['cell_rmse'] = np.sqrt(diagnostic.pop('mse'))
diagnostic.to_csv(OUT/'treated.tsv',sep='\t',float_format='%.9g')
print(diagnostic)

paired = pd.read_table(OUT/'predictions.tsv')
primary = paired.loc[paired.primary].copy()
for mode in ('type','hybrid','transfer'):
    primary[mode+'_mae'] = abs(primary[mode]-primary.observed)
cols = ['observed','type','transfer','hybrid','type_mae','transfer_mae','hybrid_mae']
programs = primary.groupby(['disease','program'])[cols].mean()
programs.to_csv(OUT/'programs.tsv',sep='\t',float_format='%.9g')
print(programs.round(5).to_string())

d = pd.read_table(OUT/'donors.tsv')
fig, axes = plt.subplots(1,2,figsize=(10,5.6),layout='constrained',width_ratios=[1,1.14])
fig.suptitle('Error in predicted change after therapy',fontsize=17,weight='bold')
for ax, disease, title in zip(axes,['psoriasis','AD'],['Psoriasis · week 8','Atopic dermatitis · week 12']):
    x = d[d.disease==disease].sort_values('donor')
    y = np.arange(len(x))
    ax.hlines(y,x.type_mae,x.hybrid_mae,color='#96a4b7',lw=2)
    for col,name,color,marker,offset in [
            ('no_change','No change','#727782','|',0),
            ('type','Original','#315eb0','o',-.08),
            ('hybrid','Retrained hybrid','#ce521d','D',.08)]:
        ax.scatter(x[col+'_mae'],y+offset,label=name,c=color,s=65 if marker=='|' else 40,
                   marker=marker,zorder=3)
    ax.set_yticks(y,x.donor)
    ax.set_ylim(len(x)-.5,-.5)
    ax.set_xlim(left=0)
    ax.set_title(title,pad=14)
    ax.set_xlabel('Mean absolute error · lower is better',labelpad=9)
    ax.grid(axis='x',alpha=.25)
    ax.spines[['left','top','right']].set_visible(False)
    ax.tick_params(length=0,pad=7)
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.16),ncol=3,fontsize=9,
              frameon=False,handletextpad=.2,columnspacing=.8)
fig.savefig(OUT/'paired.png',dpi=165)
