"""Plot only aggregate results. Run after validate.py and ordering.py."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parent/'results'
s = pd.read_csv(OUT/'scores.csv').query("scope=='within9' and subset=='all'")
q = pd.read_csv(OUT/'ordering.csv').query("scope=='within9' and network=='all'")
colors = ['#06766d','#b94b1f']
ink, quiet, gray = '#152e43','#446076','#dae3e8'
plt.rcParams.update({'font.size':11,'font.family':'DejaVu Sans','text.color':ink,
                     'axes.labelcolor':quiet,'xtick.color':quiet,'ytick.color':quiet})
fig = plt.figure(figsize=(12,6.65),facecolor='white')
fig.text(.04,.931,'Can soil water retention locate the wetter 1 km pixel?',
         weight='bold',size=20)
fig.text(.04,.875,'ISMN  |  June to September 2024  |  Comparisons inside the same 9 km tile',
         color=quiet,size=12)
fig.add_artist(Line2D([.04,.96],[.84,.84],color=gray,linewidth=1))
a = fig.add_axes([.163,.275,.304,.372])
b = fig.add_axes([.58,.275,.36,.372])
fig.text(.04,.775,'A    Which pixel was wetter?',weight='bold',size=14)
fig.text(.54,.775,'B    Reduction in spatial MSE',weight='bold',size=14)
fig.text(.04,.723,'Pairs agreeing with the 2024 observed order',color=quiet,size=10.5)
fig.text(.54,.723,'Relative to assigning all pixels the 36 km mean',color=quiet,size=10.5)
for x,labels,palette in [(.04,['ISMN in 2023','Soil map'],[ink,'#627e91']),
                         (.54,['Fixed offset','Proportional'],colors)]:
    for j,label in enumerate(labels):
        pos = x+j*.185
        fig.add_artist(Line2D([pos,pos+.019],[.674,.674],lw=5,color=palette[j],
                              solid_capstyle='butt'))
        fig.text(pos+.027,.674,label,va='center',size=10)
for ax in [a,b]:
    ax.set_yticks([])
    ax.set_ylim(-.5,2.5)
    ax.set_axisbelow(True)
    ax.grid(axis='x',lw=.75,color=gray)
    ax.tick_params(length=0,pad=8,labelsize=10)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for y in [.5,1.5]:
        ax.axhline(y,color=gray,lw=.75)
a.set_xlim(0,106)
a.set_xticks([0,25,50,75,100],['0','25','50','75','100%'])
b.set_xlim(-33,33)
b.set_xticks([-30,-20,-10,0,10,20,30],['−30','−20','−10','0','10','20','30%'])
b.axvline(0,color=quiet,lw=1.3)
for y,role,label in [(2,'external','Previous sites'), (1,'extension','Additional sites'),
                      (0,'combined2024','Combined')]:
    row = q[q.group==role].iloc[0]
    ss = s[s.group==role]
    a.text(-5,y+.20,label,ha='right',va='center',size=10.5,weight='bold')
    a.text(-5,y-.09,f'A   {row.parents} parents',ha='right',va='center',size=9.5,color=quiet)
    a.text(-5,y-.30,f'B   {ss.parents.iloc[0]} parents',ha='right',va='center',size=9.5,color=quiet)
    for j,key in enumerate(['offset','ratio']):
        yy = y+.18-.36*j
        n = [row.same_order,row.soil_correct][j]
        pct = 100*n/row.pairs
        a.barh(yy,pct,height=.265,color=[ink,'#627e91'][j])
        a.text(pct-2.4,yy,f'{n}/{row.pairs}',va='center',ha='right',size=10,
               color='white',weight='bold')
        r = ss[ss.method==key].iloc[0]
        left,mid,right = 100*r.low,100*r.skill,100*r.high
        b.plot([left,right],[yy,yy],color=colors[j],lw=2.2,solid_capstyle='round')
        b.scatter([mid],[yy],s=68,color=colors[j],edgecolors='white',lw=1.2,zorder=3)
        b.text(mid,yy+.091,f'{mid:+.1f}%',ha='center',va='bottom',size=9.5,
               color=colors[j],weight='bold',bbox=dict(facecolor='white',edgecolor='none',pad=.32))
fig.add_artist(Line2D([.04,.96],[.195,.195],color=gray,linewidth=1))
fig.text(.04,.137,'A',weight='bold')
fig.text(.064,.137,'Order uses the summer mean on at least 30 common dates in both years. Counts refer to pixel pairs.',
         size=10.3,color=quiet)
fig.text(.04,.086,'B',weight='bold')
fig.text(.064,.086,'Dots show estimates for all eligible 2024 days. Lines show 95% intervals from resampling 36 km parents.',
         size=10.3,color=quiet)
fig.text(.064,.039,'The combined row pools both samples. The 2023 observations serve only as a diagnostic.',
         size=10.3,color=quiet)
fig.savefig(OUT/'validation.png',dpi=135)
plt.close(fig)
