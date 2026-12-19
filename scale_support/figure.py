"""Compare agreement under changes in time and monitoring location."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

OUT = Path(__file__).resolve().parent/'results'
INK = '#152e44'
GRAY = '#52677a'
BLUE = '#155984'
TEAL = '#08776c'
ORANGE = '#b84e1e'


def main():
    s = pd.read_csv(OUT/'scores.csv')
    a = s[s.design=='primary'].set_index(['km','metric'])
    plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'xtick.color':GRAY,
                         'axes.spines.left':False,'axes.spines.right':False,'axes.spines.top':False})
    fig = plt.figure(figsize=(12.6,5.55),facecolor='white')
    fig.text(.03,.90,'Wetness order was less consistent when monitoring locations changed',
             fontsize=17.5,weight='bold')
    fig.text(.031,.832,'ISMN   /   Agreement on which grid cell was wetter   /   Two consecutive summers per pair',
             fontsize=11.5,color=GRAY)
    panels = [('repeat','Same locations','Consecutive summers',BLUE),
              ('within_year','Different locations','Same summer',TEAL),
              ('replace','Different locations','Consecutive summers',ORANGE)]
    for j,(key,heading,subtitle,col) in enumerate(panels):
        x = [.172,.452,.732][j]
        ax = fig.add_axes([x,.297,.195,.355])
        fig.text(x,.729,heading,weight='bold',fontsize=12.5,color=col)
        fig.text(x,.682,subtitle,fontsize=10.8,color=INK)
        ax.set_ylim(-.5,2.5)
        ax.set_xlim(0,100)
        ax.set_xticks([0,25,50,75,100],labels=['0','25','50','75','100%'])
        ax.set_yticks([])
        ax.spines['bottom'].set_color('#bccbd5')
        ax.tick_params(axis='x',length=0,pad=7,labelsize=9.6)
        ax.axvline(50,linewidth=1.1,ls=(0,(4,2)),color='#8196a4')
        for i,k in enumerate([1,3,9]):
            z = a.loc[(k,key)]
            y = 2-i
            if not j:
                fig.text(.031,.297+.355*(y+.5)/3+.012,f'{k} km',weight='bold',fontsize=12,va='center')
                fig.text(.031,.297+.355*(y+.5)/3-.026,
                         f'{int(z.pairs)} pairs, {int(z.parents)} regions',fontsize=9.4,color=GRAY,va='center')
            ax.axhline(y,color='#dfe8ed',lw=1,zorder=0)
            ax.plot([100*z.lo,100*z.hi],[y,y],lw=2.7,color=col,solid_capstyle='round')
            ax.scatter(100*z['mean'],y,s=102,color=col,edgecolor='white',lw=1.2,zorder=3)
            ax.text(106,y,f"{z['mean']:.1%}",color=col,weight='bold',va='center',fontsize=11.6)
    fig.text(.031,.139,'Each grid cell was split into two groups of monitoring locations. All balanced splits receive equal weight within a pair.',
             fontsize=10.7)
    fig.text(.031,.073,'Intervals resample 36 km regions 20,000 times (95%). Dashed lines mark 50% agreement. The available pairs differ across scales.',
             fontsize=10.2,color=GRAY)
    fig.savefig(OUT/'comparison.png',dpi=150,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    main()
