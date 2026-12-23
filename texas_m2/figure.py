"""Recreate the figure from the public tables alone."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

OUT = Path(__file__).resolve().parent/'results'
INK = '#152F46'
GRAY = '#4C6376'
COLORS = ['#006C73','#A14413']


def main():
    q = pd.read_csv(OUT/'paired.csv')
    q = q[(q.utc==11)&(q.metric=='level')&(q.block==30)&
          (((q.method=='z9')&(q.reference=='m9')) | ((q.method=='z1')&(q.reference=='m1')))]
    t = pd.read_csv(OUT/'by_tile.csv')
    t = t[(t.utc==11)&(t.metric=='level')&(t.subset=='all')]
    rows = [
        ('Across 36 km','311 days',q[(q.scale=='parent36')&(q.subset=='all')]),
        ('Within 9 km','311 days',q[(q.scale=='within9')&(q.subset=='all')]),
        ('Across 36 km','160 days after WBM fitting',q[(q.scale=='parent36')&(q.subset=='after_fit')]),
        ('Within 9 km','160 days after WBM fitting',q[(q.scale=='within9')&(q.subset=='after_fit')]),
        ('Within 9 km','Two tiles with 11 pixels each',t[t.group=='dense']),
        ('Within 9 km','Two tiles with 2 pixels each',t[t.group=='sparse'])]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':INK,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'axes.spines.bottom':False,'axes.spines.left':False})
    fig = plt.figure(figsize=(11,7.2), facecolor='white')
    fig.text(.035,.946,'Does a variable response depth reduce spatial error?',weight='bold',size=18)
    fig.text(.035,.902,'Texas  |  TxSON morning soil moisture  |  1 January to 7 November 2022',color=GRAY,size=11)
    marks = [Line2D([],[],lw=2,marker=m,color=c,markersize=6,label=l)
             for m,c,l in zip(['o','s'],COLORS,['9 km MRMS','1 km MRMS'])]
    fig.legend(handles=marks, frameon=False, ncol=2, bbox_to_anchor=(.026,.874),
               loc='center left',handlelength=2,fontsize=10)
    fig.text(.963,.866,'MSE reduction vs matched M1 (95% interval)',ha='right',weight='bold',size=10)
    ax = fig.add_axes([.27,.166,.46,.665])
    ax.set(xlim=(-11.3,8.8), ylim=(-.5,5.5),yticks=[],xticks=[-10,-5,0,5])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_: f'{x:+g}%' if x else '0%'))
    ax.tick_params(axis='x',length=0,colors=GRAY,pad=6)
    ax.grid(axis='x',color='#DBE3E9',lw=.85)
    ax.axvline(0, color=INK, lw=1.25)
    trans = ax.get_yaxis_transform()
    for j,(label,sub,sel) in enumerate(rows):
        y = 5-j
        if j:
            ax.plot([-.51,1.51],[y+.5]*2,transform=trans,clip_on=False,
                    color='#B7C7D1' if j%2==0 else '#E8EEF1',lw=1)
        ax.text(-.51,y+.13,label,transform=trans,va='center',size=11,weight='bold')
        ax.text(-.51,y-.16,sub,transform=trans,va='center',size=9.1,color=GRAY)
        for i,key in enumerate(['z9','z1']):
            r = sel[sel.method==key]
            assert len(r)==1
            pt,lo,hi = r[['skill','lo','hi']].to_numpy()[0]*100
            pos = y+[.165,-.165][i]
            ax.errorbar(pt,pos,xerr=[[pt-lo],[hi-pt]],fmt=['o','s'][i],color=COLORS[i],
                        capsize=3,lw=1.9,ms=7,mec='white',mew=1)
            line = f'{pt:+.2f}%  [{lo:+.2f}, {hi:+.2f}]'.replace('-', '\u2212')
            ax.text(1.51,pos,line,transform=trans,va='center',ha='right',size=10,
                    color=COLORS[i],fontfamily='DejaVu Sans Mono')
    fig.text(.035,.068,'Positive values indicate lower MSE with M2 at the same rainfall resolution. Intervals use 5,000 paired 30-day block draws.',
             color=GRAY,size=9.3)
    fig.text(.035,.036,'Across the parent, pixels have equal weight. Within tiles, eligible tiles have equal weight. The last two rows are exploratory.',
             color=GRAY,size=9.3)
    fig.savefig(OUT/'comparison.png',dpi=155,facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    main()
