"""Plot only aggregate ISMN results. No points reveal station locations."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent/'results'
ink='#152c43'
muted='#476174'
good='#087a70'
bad='#b34520'
grey='#6d7f8d'
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','text.color':ink,
                     'xtick.color':muted,'ytick.color':ink,'axes.labelcolor':muted})
a=pd.read_csv(OUT/'spatial.csv')
a=a[a.subset=='all'].set_index(['scale','parent','method'])
methods=['fixed_rain','SD_9','S9_D','SD_no_cover','SD','SD_ndvi']
labels=['Previous soil, elevation + rain','9 km static + 9 km rain','9 km static + finer rain',
        'Fine inputs without cover','Fine inputs with cover','Fine inputs + cover + HLS']
fig=plt.figure(figsize=(11.4,7.25),facecolor='white')
fig.text(.028,.939,'Does the 1 km grid recover local soil moisture contrasts?',size=18,weight='bold')
fig.text(.028,.893,'Reduction in spatial MSE vs uniform allocation (%)     |     Positive values indicate improvement',
         size=11,color=muted)

def draw(ax,vals,limits,ticks,labels,dec=2):
    ax.set_xlim(limits)
    ax.set_ylim(len(vals)-.45,-.55)
    ax.set_xticks(ticks)
    ax.set_yticks(np.arange(len(vals)),labels if labels else ['']*len(vals))
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis='x',color='#deE7ec',lw=.8,zorder=0)
    ax.axvline(0,color='#71828d',lw=1.05)
    for n,row in enumerate(vals):
        if n%2==0:
            ax.axhspan(n-.5,n+.5,color='#f1f6f9',zorder=-2)
        v,lo,hi=100*row[['skill','lo','hi']].to_numpy(float)
        colour=good if lo>0 else (bad if hi<0 else grey)
        ax.plot([lo,hi],[n,n],color=colour,linewidth=2,solid_capstyle='round',zorder=2)
        ax.scatter(v,n,facecolor=colour,edgecolor='white',s=68,linewidth=.85,zorder=4)
        label=f'{v:+.{dec}f}' if abs(v)>.00499 else '0.00'
        ax.text(1.025,n,label,transform=ax.get_yaxis_transform(),va='center',
                weight='bold',color=colour,size=10.4)
    ax.set_axisbelow(True)


for j,(x,scale,title,limits,ticks) in enumerate([
        (.273,'parent36','A    Across a 36 km cell',(-9,5),[-8,-6,-4,-2,0,2,4]),
        (.641,'within9','B    Inside a 9 km area',(-30,5),[-30,-25,-20,-15,-10,-5,0,5])]):
    fig.text(x,.819,title,size=12,weight='bold')
    draw(fig.add_axes([x,.491,.274,.304]),[a.loc[(scale,'all_parents',k)] for k in methods],
         limits,ticks,labels if j==0 else None)
fig.text(.028,.365,'C    Inside 9 km with only the rainfall input refined',size=12,weight='bold')
names=['r101c218','r069c468','r070c468','all_parents']
draw(fig.add_axes([.273,.144,.642,.186]),[a.loc[('within9',k,'S9_D')] for k in names],
     (-2.2,2.2),[-2,-1,0,1,2],['Texas','Spain, north','Spain, south','Equal parent weights'])
fig.text(.028,.051,'Points show paired estimates. Lines show 95% intervals from 5,000 calendar block resamples at the same locations.',
         size=9.7,color=muted)
fig.text(.028,.021,'53 ISMN stations in three parent cells. Finer rain uses NOAA MRMS in Texas and CSIC PTI-grid in Spain. Axes differ by panel.',
         size=9.4,color=muted)
fig.savefig(OUT/'recovery.png',dpi=148)
