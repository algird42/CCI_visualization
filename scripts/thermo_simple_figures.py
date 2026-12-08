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
    f.text(0.01,0.02,'○ красный — разобранный кератиноцит (701, 376)    □ оранжевый — TRM-источник (698, 359)    серые точки — не кератиноциты',fontsize=8.5,color='#555')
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
fig('01_field','Поле IL-17: x',grid(np.maximum(x17,1e-4),LogNorm(1e-3,3)),[
 ('h','Что это'),('t','Концентрация IL-17 в каждой точке, в единицах Kd:\nx = 1 — рецептор занят наполовину.'),
 ('f',r'$x=\dfrac{c}{0.378}$'),('h','Откуда берётся'),('t','c — решение уравнения поля (шаг 4).\nВход: сырые счёты IL17A + IL17F у TRM, T, NK,\nих координаты и типы клеток.'),
 ('h','Пример'),('t','x = 0.83 у разобранного кератиноцита')],'x, единицы Kd (логарифмическая шкала)')
fig('02_mu','Химический потенциал IL-17: μ',cells('mu_IL17',Normalize(-7,1)),[
 ('h','Что это'),('t','Насколько сильно цитокин «давит» на рецептор.\n0 — ровно Kd; +2.3 — в 10 раз больше; −2.3 — в 10 раз меньше.'),
 ('f',r'$\mu = \ln x$   (в единицах RT)'),('h','Откуда берётся'),('t','x из шага 4 в вокселе, куда попала клетка.\nДля других цитокинов то же самое со своим x.'),
 ('h','Пример'),('t','μ = ln 0.83 = −0.18')],'μ, RT')
fig('03_theta_chi','Восприимчивость рецептора IL-17: χ',cells('chi',Normalize(0,0.25)),[
 ('h','Что это'),('t','θ — доля занятых рецепторов. χ — насколько сильно θ\nизменится при небольшом изменении дозы (например, антитело).\nМаксимум 0.25 при θ = 0.5.'),
 ('f',r'$\theta=\dfrac{x}{1+x},\quad \chi=\theta\,(1-\theta)$'),('h','Откуда берётся'),('t','Только x. θ уже используется в SkinSignal (вход GNN).'),
 ('h','Пример'),('t','θ = 0.83 / 1.83 = 0.45;  χ = 0.45 × 0.55 = 0.248\n(почти максимум: клетка очень чувствительна к блокаде IL-17)')],'χ (0 … 0.25)')
fig('04_omega','Свободная энергия рецепторов: Ω',cells('omega',Normalize(-1.5,0),cmap=BLUE.reversed()),[
 ('h','Что это'),('t','Суммарный сигнал, который клетка ПОЛУЧАЕТ от соседей\nпо всем цитокинам (клетка — приёмник). Чем отрицательнее,\nтем сильнее сигнал. Темнее = сильнее.'),
 ('f',r'$\Omega = -\sum_{r} \ln(1+x_r)$'),('h','Откуда берётся'),('t','x пяти цитокинов в вокселе клетки:\nIL-17, IL-22, TNF, IL-13, IFN-γ.'),
 ('h','Пример'),('t','−[ln 1.83 + ln 1.002 + ln 1.225 + 0 + ln 1.0006] = −0.81')],'Ω, RT')
fig('05_dF','Свободная энергия относительно здоровой кожи: ΔF',cells('dF_total',LogNorm(1e-2,30)),[
 ('h','Что это'),('t','Насколько цитокиновая среда клетки отличается от здоровой\nкожи. 0 — как в здоровой; больше — дальше от нормы.'),
 ('f',r'$\Delta F=\sum_r \left[x_r\ln\dfrac{x_r}{x_{0,r}}-x_r+x_{0,r}\right]$'),('h','Откуда берётся'),('t','x_r — поле цитокина r у клетки (шаг 4).\nx₀ — средний x у кератиноцитов окна HEALTHY-1\n(для IL-17 он ≈ 0, берётся нижняя граница 0.001).'),
 ('h','Пример'),('t','IL-17: 0.83·ln(0.83/0.001) − 0.83 + 0.001 = 4.78;\nостальные вместе ≈ 0.002;  ΔF = 4.78')],'ΔF, RT (логарифмическая шкала)')
sg=sum(G[f'PSO-L-CE5__{c}__s_tot'] for c in tf.KCF)
fig('06_sigma','Производство энтропии: σ',grid(np.maximum(sg,1e-4),LogNorm(1e-3,3)),[
 ('h','Что это'),('t','Сколько «стоит» поддерживать неравномерность цитокина\nв этой точке. Высоко у источников и на краях ниш.'),
 ('f',r'$\sigma=\sum_r\left[\dfrac{|\nabla x_r|^2}{x_r}+(u+k)(x_r-x_{0,r})\ln\dfrac{x_r}{x_{0,r}}\right]$'),('h','Откуда берётся'),('t','∇x — разность x с соседями по сетке (наклон поля),\nu — поглощение из шага 3, k = 0.0256, x₀ — как для ΔF.'),
 ('h','Пример'),('t','IL-17: наклон (−0.16, −0.30) → 0.115/0.83 = 0.14;\nзахват+распад: 0.106·0.83·ln 834 = 0.59;  σ = 0.75')],'σ (логарифмическая шкала)')
fig('07_info','Информация рецепторов: I, бит',cells('info_bits',Normalize(0,1.5)),[
 ('h','Что это'),('t','Сколько бит «знает» рецептор клетки о том, где она\nнаходится в узоре цитокинов. Среднее по клеткам —\nвзаимная информация. kT·ln2 на бит — цена Ландауэра.'),
 ('f',r'$I=\sum_r \mathrm{KL}\left(\theta_r\,\|\,\bar\theta_r\right)$'),('h','Откуда берётся'),('t','θ_r клетки и θ̄_r — средняя занятость по всем\nкератиноцитам окна (для IL-17 θ̄ = 0.057).\nKL(p‖q) = p·log₂(p/q) + (1−p)·log₂((1−p)/(1−q)).'),
 ('h','Пример'),('t','IL-17: 0.45·log₂(0.45/0.057) + 0.55·log₂(0.55/0.943) = 0.93;\nIL-22, TNF, IFN-γ вместе ≈ 0.05;  I = 0.97 бит')],'I, бит')
print(sorted(os.listdir(OUT)))
