"""Paired comparison rendered from aggregate counts only."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd
import numpy as np

OUT = Path(__file__).resolve().parent/'results'
d = pd.read_csv(OUT/'scores.csv')
tab = d.query("group=='combined' and year==2024 and scope=='within9'").set_index('reference')
a = tab.loc['matched']
b = tab.loc['target']
duration = pd.read_csv(OUT/'duration.csv').query("reference=='matched' and scope=='within9'").iloc[0]
assert a.pairs==duration.pairs and a.s1_ties==0 and a.pairs==a.eligible
ink,secondary,guide = '#132e45','#475f72','#dce4e9'
vv,soil = '#00796e','#b75127'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'font.size':11,
                     'xtick.color':secondary,'ytick.color':secondary})
fig = plt.figure(figsize=(11.5,6.75),facecolor='white')
def rule(y):
    fig.add_artist(Line2D([.04,.96],[y,y],lw=1,color=guide))
fig.text(.04,.925,'Which 1 km pixel was wetter in summer 2024?',weight='bold',size=21)
fig.text(.04,.870,f'ISMN   /   {int(a.pairs)} pairs in {int(a.parents)} parent cells   /   Each pair shares a 9 km tile',
         color=secondary,size=12)
rule(.833)
fig.text(.04,.774,'A    Correctly ordered pairs',weight='bold',size=14)
fig.text(.04,.728,'Agreement with the 2024 mean on shared dates',color=secondary,size=10.5)
fig.text(.565,.774,'B    Where the maps agree',weight='bold',size=14)
fig.text(.565,.728,'Each symbol represents one pair',color=secondary,size=10.5)
ax = fig.add_axes([.188,.349,.324,.319])
for k,(label,color,n) in enumerate([('Sentinel-1 VV',vv,a.s1_hits),('SoilGrids',soil,a.soil_hits),
                                      ('ISMN in 2023',ink,a.prior_hits)]):
    y = 2-k
    pct = n/a.pairs*100
    ax.barh(y,pct,height=.47,color=color)
    ax.text(-3,y,label,ha='right',va='center',weight='bold',size=10.6)
    ax.text(pct-2,y,f'{int(n)}/{int(a.pairs)}',ha='right',va='center',color='white',weight='bold',size=10.5)
    ax.text(pct+2,y,f'{pct:.1f}%',ha='left',va='center',weight='bold',color=color)
ax.set_ylim(-.54,2.53)
ax.set_xlim(0,102)
ax.set_xticks([0,25,50,75,100],['0','25','50','75','100%'])
ax.set_yticks([])
ax.grid(axis='x',color=guide,lw=.9)
ax.set_axisbelow(True)
ax.tick_params(length=0,pad=6,labelsize=10)
ax.spines[:].set_visible(False)
ax2 = fig.add_axes([.565,.347,.395,.327])
entries = [('Both correct',a.both,ink),('Sentinel-1 only',a.s1_only,vv),
           ('SoilGrids only',a.soil_only,soil),('Both incorrect',a.neither,'#99aab5')]
for i,(tag,n,color) in enumerate(entries):
    y = 3-i
    ax2.text(0,y,tag,va='center',size=10.5)
    ax2.scatter(np.arange(n)+8.4,[y]*int(n),s=92,color=color,edgecolors='none')
    ax2.text(19.4,y,str(int(n)),ha='right',va='center',weight='bold',size=12)
ax2.set_xlim(-.03,19.7)
ax2.set_ylim(-.49,3.48)
ax2.set_axis_off()
fig.text(.565,.305,'2023 ISMN is a persistence check only.',color=secondary,size=10.5)
rule(.258)
fig.text(.04,.199,'Sensitivity to record length',weight='bold',size=11.5)
fig.text(.04,.149,f'For 1, 3 and 5 prior summers, VV correctly ordered {int(duration.single_hits)}, '
         f'{int(duration.vv_hits)} and {int(duration.five_hits)} of the same {int(a.pairs)} pairs.',size=10.8)
fig.text(.04,.084,'Broader 2024 sample',weight='bold',size=11.5)
fig.text(.04,.034,f'Requiring observations in 2024 alone gave {int(b.s1_hits)}/{int(b.pairs)} for Sentinel-1 '
         f'and {int(b.soil_hits)}/{int(b.pairs)} for SoilGrids.',size=10.8)
fig.savefig(OUT/'order.png',dpi=140)
plt.close(fig)
