"""Show repeated ground order and recovery from static scores on the same pairs."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

OUT = Path(__file__).resolve().parent/'results'
INK = '#162d47'
GRAY = '#475f75'
ORANGE = '#a74613'
TEAL = '#00746f'


def main():
    data = pd.read_csv(OUT/'scores.csv')
    data = data[(data.panel=='strict')&(data.test=='observed_repeat')]
    labels = [('prior','ISMN order repeats'),('hand','Lower HAND'),('soil','SoilGrids'),
              ('joint','Mean of the two ranks')]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':INK,
                         'xtick.color':GRAY,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.spines.left':False})
    fig = plt.figure(figsize=(12.6,5.6),facecolor='white')
    fig.text(.03,.91,'Persistent soil moisture differences were hard to predict',weight='bold',fontsize=19)
    fig.text(.031,.844,'Independent ISMN test   /   1 km pixels   /   Matched mornings in consecutive summers',
             fontsize=11.8,color=GRAY)
    for i,(scope,title) in enumerate([('tile9','Same 9 km tile'),('parent36','Same 36 km cell')]):
        sub = data[data.scope==scope].set_index('method')
        x = [.214,.611][i]
        row = sub.loc['prior']
        fig.text(x,.744,title,fontsize=13,weight='bold')
        fig.text(x,.705,f'{int(row.pairs)} pairs in {int(row.parents)} parent cells',fontsize=10.5,color=GRAY)
        ax = fig.add_axes([x,.278,.253,.389])
        ax.set_xlim(0,100)
        ax.set_ylim(-.5,3.7)
        ax.set_yticks([])
        ax.set_xticks([0,25,50,75,100],labels=['0','25','50','75','100%'])
        ax.tick_params(axis='x',length=0,labelsize=10,pad=6)
        ax.spines['bottom'].set_color('#bacad3')
        ax.axvline(50,color='#798ea0',ls=(0,(3,2)),lw=1.15)
        ax.axhline(2.64,lw=.8,color='#c6d3dd')
        for j,(k,title) in enumerate(labels):
            v = sub.loc[k]
            y = [3.24,2,1,0][j]
            col = ORANGE if not j else TEAL
            if i==0:
                ax.text(-5,y,title,ha='right',va='center',fontsize=11.5,
                        color=ORANGE if not j else INK,weight='bold' if not j else 'normal')
            ax.plot([100*v.lo,100*v.hi],[y,y],color=col,lw=2.4,solid_capstyle='round')
            ax.scatter(100*v.accuracy,y,color=col,edgecolor='white',linewidth=1.2,
                       s=104 if not j else 80,zorder=3)
            ax.text(103,y,f'{v.accuracy:.1%}',va='center',fontsize=11.4,weight='bold',
                    color=ORANGE if not j else INK)
            ax.text(125,y,f'{v.correct:g}/{int(v.pairs)}',va='center',fontsize=9.5,color=GRAY)
    fig.text(.031,.132,'Orange',weight='bold',color=ORANGE,fontsize=10.8)
    fig.text(.099,.132,'Same observed order in both summers.',fontsize=10.6)
    fig.text(.404,.132,'Green',weight='bold',color=TEAL,fontsize=10.8)
    fig.text(.46,.132,'Correct predictions of the later summer from fixed maps.',fontsize=10.6)
    fig.text(.031,.069,'Lines show 95% intervals from 20,000 resamples of 36 km cells. The dashed line marks 50%. The wider sample includes the local pairs.',
             fontsize=9.9,color=GRAY)
    fig.savefig(OUT/'comparison.png',dpi=150,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    main()
