import sys; sys.path.insert(0,'scripts')
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize
import thermo_fields as tf
OUT='reports/thermo/simple'; import os; os.makedirs(OUT,exist_ok=True)
BLUE=LinearSegmentedColormap.from_list("b",["#f4f8fe","#cce3fd","#84b9f3","#338ced","#1b64be","#0e3d7e"])
plt.rcParams.update({"font.size":10,"font.family":"DejaVu Sans","mathtext.fontset":"dejavusans"})
df=pd.read_csv('reports/thermo/cells_PSO-L-CE5.tsv',sep='\t')
G=np.load('reports/thermo/grids.npz')
kc=df[df.kc]; ot=df[~df.kc]; ex=df.iloc[736]; src=df.iloc[1535]
df['theta_IL17']=df.x_IL17/(1+df.x_IL17); df['chi']=df.theta_IL17*(1-df.theta_IL17)
kc=df[df.kc]
def fig(name,title,mapfn,lines,cb):
    f=plt.figure(figsize=(13,5.0)); a=f.add_axes([0.01,0.24,0.55,0.68]); t=f.add_axes([0.6,0.04,0.39,0.9]); t.axis('off')
    im=mapfn(a)
    a.scatter([ex.x],[ex.y],s=160,facecolors='none',edgecolors='#d62728',lw=1.8,zorder=5)
    a.scatter([src.x],[src.y],s=160,marker='s',facecolors='none',edgecolors='#ff7f0e',lw=1.8,zorder=5)
    a.set_xlim(0,1000);a.set_ylim(560,0);a.set_aspect('equal');a.set_xticks([]);a.set_yticks([])
    for s in a.spines.values(): s.set_visible(False)
    a.set_title(title,loc='left',fontsize=12)
    c=f.colorbar(im,cax=f.add_axes([0.12,0.15,0.33,0.03]),orientation='horizontal'); c.outline.set_visible(False); c.set_label(cb,fontsize=9)
    y=0.97
    for kind,txt in lines:
        if kind=='f': t.text(0,y,txt,fontsize=15,va='top'); y-=0.17
        elif kind=='h': t.text(0,y,txt,fontsize=10.5,va='top',weight='bold'); y-=0.08
        else: t.text(0,y,txt,fontsize=9.6,va='top',color='#333',wrap=True); y-=0.075*(txt.count('\n')+1)
    f.text(0.01,0.02,'○ red = the worked-example keratinocyte (701, 376)    □ orange = TRM source (698, 359)    grey dots = non-keratinocytes',fontsize=8.5,color='#555')
    f.savefig(f'{OUT}/{name}.png',dpi=120,facecolor='white'); plt.close(f)
def cells(col,norm,kcs=kc,cmap=BLUE):
    def m(a):
        a.scatter(ot.x,ot.y,s=3,c='#dcdcdc',lw=0)
        return a.scatter(kcs.x,kcs.y,s=6,c=kcs[col].clip(lower=norm.vmin),cmap=cmap,norm=norm,lw=0)
    return m
def grid(arr,norm):
    def m(a):
        im=a.imshow(arr,cmap=BLUE,norm=norm,extent=(0,arr.shape[1]*8,arr.shape[0]*8,0))
        a.scatter(df.x,df.y,s=1.2,c='#999',lw=0,alpha=.5); return im
    return m
x17=G['PSO-L-CE5__IL17__c']
fig('01_field','IL-17 field: x',grid(np.maximum(x17,1e-4),LogNorm(1e-3,3)),[
 ('h','What it is'),('t','IL-17 concentration at each point, in units of Kd:\nx = 1 means the receptor is half occupied.'),
 ('f',r'$x=\dfrac{c}{0.378}$'),('h','Where it comes from'),('t','c is the solution of the field equation (step 4).\nInput: raw IL17A + IL17F counts in TRM, T and NK cells,\ntheir coordinates and cell types.'),
 ('h','Example'),('t','x = 0.83 for the worked-example keratinocyte')],'x, units of Kd (log scale)')
fig('02_mu','IL-17 chemical potential: μ',cells('mu_IL17',Normalize(-7,1)),[
 ('h','What it is'),('t','How hard the cytokine "pushes" on the receptor.\n0 = exactly Kd; +2.3 = 10 times more; −2.3 = 10 times less.'),
 ('f',r'$\mu = \ln x$   (in units of RT)'),('h','Where it comes from'),('t','x from step 4 in the voxel the cell falls into.\nThe same for other cytokines with their own x.'),
 ('h','Example'),('t','μ = ln 0.83 = −0.18')],'μ, RT')
fig('03_theta_chi','IL-17 receptor susceptibility: χ',cells('chi',Normalize(0,0.25)),[
 ('h','What it is'),('t','θ is the share of occupied receptors. χ is how much θ\nchanges for a small change in dose (for example, an antibody).\nMaximum 0.25 at θ = 0.5.'),
 ('f',r'$\theta=\dfrac{x}{1+x},\quad \chi=\theta\,(1-\theta)$'),('h','Where it comes from'),('t','Only x. θ is already used in SkinSignal (GNN input).'),
 ('h','Example'),('t','θ = 0.83 / 1.83 = 0.45;  χ = 0.45 × 0.55 = 0.248\n(near the maximum: the cell is very sensitive to IL-17 blockade)')],'χ (0 … 0.25)')
fig('04_omega','Receptor free energy: Ω',cells('omega',Normalize(-1.5,0),cmap=BLUE.reversed()),[
 ('h','What it is'),('t','Total signal the cell RECEIVES from its neighbours\nacross all cytokines (the cell as receiver). The more negative,\nthe stronger the signal. Darker = stronger.'),
 ('f',r'$\Omega = -\sum_{r} \ln(1+x_r)$'),('h','Where it comes from'),('t','x of five cytokines in the cell\'s voxel:\nIL-17, IL-22, TNF, IL-13, IFN-γ.'),
 ('h','Example'),('t','−[ln 1.83 + ln 1.002 + ln 1.225 + 0 + ln 1.0006] = −0.81')],'Ω, RT')
fig('05_dF','Free energy relative to healthy skin: ΔF',cells('dF_total',LogNorm(1e-2,30)),[
 ('h','What it is'),('t','How far the cell\'s cytokine environment is from healthy\nskin. 0 = as in healthy skin; larger = further from normal.'),
 ('f',r'$\Delta F=\sum_r \left[x_r\ln\dfrac{x_r}{x_{0,r}}-x_r+x_{0,r}\right]$'),('h','Where it comes from'),('t','x_r is the field of cytokine r at the cell (step 4).\nx₀ is the mean x of keratinocytes in the HEALTHY-1 window\n(for IL-17 it is ≈ 0, so a floor of 0.001 is used).'),
 ('h','Example'),('t','IL-17: 0.83·ln(0.83/0.001) − 0.83 + 0.001 = 4.78;\nthe others together ≈ 0.002;  ΔF = 4.78')],'ΔF, RT (log scale)')
sg=sum(G[f'PSO-L-CE5__{c}__s_tot'] for c in tf.KCF)
fig('06_sigma','Entropy production: σ',grid(np.maximum(sg,1e-4),LogNorm(1e-3,3)),[
 ('h','What it is'),('t','How much it "costs" to keep the cytokine uneven\nat this point. High at sources and at niche edges.'),
 ('f',r'$\sigma=\sum_r\left[\dfrac{|\nabla x_r|^2}{x_r}+(u+k)(x_r-x_{0,r})\ln\dfrac{x_r}{x_{0,r}}\right]$'),('h','Where it comes from'),('t','∇x is the difference of x from grid neighbours (field slope),\nu is uptake from step 3, k = 0.0256, x₀ as for ΔF.'),
 ('h','Example'),('t','IL-17: slope (−0.16, −0.30) → 0.115/0.83 = 0.14;\nuptake + decay: 0.106·0.83·ln 834 = 0.59;  σ = 0.75')],'σ (log scale)')
fig('07_info','Receptor information: I, bits',cells('info_bits',Normalize(0,1.5)),[
 ('h','What it is'),('t','How many bits the cell\'s receptor "knows" about where it\nsits in the cytokine pattern. The mean over cells is the\nmutual information. kT·ln2 per bit is the Landauer cost.'),
 ('f',r'$I=\sum_r \mathrm{KL}\left(\theta_r\,\|\,\bar\theta_r\right)$'),('h','Where it comes from'),('t','θ_r of the cell and θ̄_r, the mean occupancy over all\nkeratinocytes of the window (for IL-17 θ̄ = 0.057).\nKL(p‖q) = p·log₂(p/q) + (1−p)·log₂((1−p)/(1−q)).'),
 ('h','Example'),('t','IL-17: 0.45·log₂(0.45/0.057) + 0.55·log₂(0.55/0.943) = 0.93;\nIL-22, TNF, IFN-γ together ≈ 0.05;  I = 0.97 bits')],'I, bits')
print(sorted(os.listdir(OUT)))
