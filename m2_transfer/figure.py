"""Rebuild the M2 comparison from aggregate tables alone."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

OUT = Path(__file__).resolve().parent/'results'
INK = '#132E47'
MUTED = '#496077'
COLORS = ['#006969','#AD4820']


def main():
    raw = pd.read_csv(OUT/'summary.csv')
    s = raw[(raw['sample']=='complete')&(((raw.method=='z9')&(raw.reference=='m9'))|
                                         ((raw.method=='z1')&(raw.reference=='m1')))]
    omit = pd.read_csv(OUT/'influence.csv')
    omit = omit[omit.cell==89184].rename(columns={'remaining_skill':'skill','remaining_lo':'lo',
                                                'remaining_hi':'hi'})
    def take(name,metric='level'):
        return s[(s.scale==name)&(s.metric==metric)]
    rows = [
        ('Within 9 km, 3+ pixels','2 SOILSCAPE tiles in 2024',take('local3')),
        ('Across 36 km','10 parent cells, 3+ pixels',take('parent')),
        ('Within 9 km, 2+ pixels','18 parent cells',take('local2')),
        ('Same test, one cell omitted','17 parent cells',omit[omit.metric=='level']),
        ('Anomaly, 2+ pixels','16 parent cells',take('local2','anomaly')),
        ('Same test, one cell omitted','15 parent cells',omit[omit.metric=='anomaly'])]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':INK,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'axes.spines.bottom':False,'axes.spines.left':False})
    fig = plt.figure(figsize=(11.6,7.45),facecolor='white')
    fig.text(.035,.938,'Does the Texas depth rule transfer to other locations?',size=18,weight='bold')
    fig.text(.035,.894,'ISMN  |  June to September, 2023 and 2024  |  M2 versus M1 with the same MRMS rainfall',size=11,color=MUTED)
    marks = [Line2D([],[],lw=2,marker=m,color=c,ms=6,label=l)
             for m,c,l in zip(['o','s'],COLORS,['9 km rain','1 km rain'])]
    fig.legend(handles=marks,ncol=2,frameon=False,loc='center left',bbox_to_anchor=(.026,.847))
    fig.text(.962,.838,'Spatial MSE reduction (95% interval)',ha='right',weight='bold',size=10)
    ax = fig.add_axes([.304,.174,.409,.622])
    ax.set(xlim=(-33,12),ylim=(-.5,5.5),yticks=[],xticks=[-30,-20,-10,0,10])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_: f'{v:+g}%' if v else '0%'))
    ax.tick_params(axis='x',length=0,colors=MUTED,pad=6)
    ax.grid(axis='x',color='#DAE5EB',linewidth=.85)
    ax.axvline(0,color=INK,lw=1.2)
    trans = ax.get_yaxis_transform()
    for j,(title,sub,df) in enumerate(rows):
        y = 5-j
        if j:
            ax.plot([-.657,1.61],[y+.5]*2,transform=trans,clip_on=False,
                    color='#AEC2CE' if j%2==0 else '#E6EDF0',lw=1)
        ax.text(-.657,y+.13,title,transform=trans,va='center',size=10.4,weight='bold')
        ax.text(-.657,y-.16,sub,transform=trans,va='center',color=MUTED,size=9.4)
        for i,method in enumerate(['z9','z1']):
            v = df[df.method==method]
            assert len(v)==1
            point,lo,hi = v[['skill','lo','hi']].to_numpy()[0]*100
            pos = y+[.16,-.16][i]
            ax.errorbar(point,pos,xerr=[[point-lo],[hi-point]],fmt=['o','s'][i],color=COLORS[i],
                        capsize=3,lw=2,ms=7,mec='white',mew=1)
            msg = f'{point:+.2f}%  [{lo:+.2f}, {hi:+.2f}]'.replace('-', '\u2212')
            ax.text(1.61,pos,msg,transform=trans,ha='right',va='center',color=COLORS[i],
                    size=9.9,fontfamily='DejaVu Sans Mono')
    fig.text(.035,.081,'Positive values favour M2. Intervals resample dates in 30-day blocks with locations held fixed. The first row is the primary test.',size=9.4,color=MUTED)
    fig.text(.035,.049,'The omission check removes SNOTEL cell 89184. Anomalies use the previous summer. Only complete SoilGrids maps are shown.',size=9.4,color=MUTED)
    fig.savefig(OUT/'comparison.png',dpi=145,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    main()
