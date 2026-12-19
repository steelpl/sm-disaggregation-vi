"""Plot accuracy on common pairs. Whiskers resample entire 36 km parents."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

OUT = Path(__file__).resolve().parent/'results'
DARK = '#142f45'
MUTED = '#496479'
ACCENT = '#ae461e'
OTHERS = '#136e77'
KEYS = ['retained','response','vv','soil']
LABELS = ['Drying contrast   M − D','Combined   (W + M)/2 − D','Long-term VV','SoilGrids']


def main():
    scores = pd.read_csv(OUT/'scores.csv')
    d = scores[(scores.year==2025)&(scores.test=='common')]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':DARK,
                         'axes.labelcolor':MUTED,'xtick.color':MUTED,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.spines.left':False})
    fig = plt.figure(figsize=(12,5.15),facecolor='white')
    fig.text(.028,.912,'Can Sentinel-1 identify the wetter 1 km pixel?',fontsize=19,weight='bold')
    fig.text(.029,.845,'ISMN  |  June to September 2025     •     No overlap with the earlier 53 parent cells',
             color=MUTED,fontsize=11.3)
    for panel,(key,title) in enumerate([('tile9','Within a 9 km tile'),('parent36','Within a 36 km cell')]):
        sub = d[d.scope==key].set_index('method').loc[KEYS]
        left = [.242,.621][panel]
        ax = fig.add_axes([left,.263,.251,.403])
        fig.text(left,.737,title,weight='bold',fontsize=13)
        fig.text(left,.693,f'{sub.pairs.iloc[0]} pairs in {sub.parents.iloc[0]} parent cells',
                 color=MUTED,fontsize=10.5)
        ax.set_xlim(0,100)
        ax.set_ylim(-.5,3.5)
        ax.set_yticks([])
        ax.set_xticks([0,25,50,75,100],labels=['0','25','50','75','100%'])
        ax.tick_params(axis='x',length=0,pad=7,labelsize=10)
        ax.spines['bottom'].set_color('#bbcbd5')
        ax.axvline(50,ls=(0,(3,2)),lw=1.2,color='#758b98')
        for i,k in enumerate(KEYS):
            row = sub.loc[k]
            y = 3-i
            col = ACCENT if not i else OTHERS
            weight = 'bold' if not i else 'normal'
            ax.axhline(y,color='#e3ebef',lw=1,zorder=0)
            if not panel:
                ax.text(-5,y,LABELS[i],color=ACCENT if not i else DARK,ha='right',va='center',
                        fontsize=11.2,weight=weight)
            ax.plot([100*row.lo,100*row.hi],[y,y],color=col,lw=2.45,solid_capstyle='round')
            ax.scatter([100*row.accuracy],[y],s=105 if not i else 82,c=col,edgecolors='white',lw=1.3,zorder=3)
            ax.text(104,y,f'{row.accuracy:.1%}',ha='left',va='center',weight='bold',
                    color=ACCENT if not i else DARK,fontsize=11.6)
            ax.text(126,y,f'{row.correct:g}/{int(row.pairs)}',va='center',color=MUTED,fontsize=9.8)
    fig.text(.029,.108,'Correctly ordered pairs (%)',weight='bold',fontsize=10.6)
    fig.text(.252,.108,'Whiskers show 95% intervals from 20,000 resamples of whole 36 km cells.',fontsize=10.3,color=MUTED)
    fig.text(.029,.052,'The dashed line marks 50% accuracy. Each panel uses the same pairs for all methods. The broader sample includes the local pairs.',
             fontsize=9.7,color=MUTED)
    fig.savefig(OUT/'comparison.png',dpi=150,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    main()
