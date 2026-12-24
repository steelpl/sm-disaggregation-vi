"""Render the two distinct comparisons in the research note from aggregate tables."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent/'results'
INK,TEAL,ORANGE,MUTED = '#152F41','#006D71','#AD4A20','#445C6A'


def main():
    ref = pd.read_csv(OUT/'split_reference.csv').query("sample=='all' and band!='3_coords'").copy()
    ref['km'] = ref.band.astype(int)
    ref = ref.sort_values('km',ascending=False)
    tx = pd.read_csv(OUT/'split_common.csv').sort_values('km',ascending=False)
    assert len(tx)==len(ref)==3 and tx.cell.nunique()==tx.year.nunique()==1
    assert tx.cell.iloc[0]==101218
    plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'font.size':10.8,
                         'xtick.color':MUTED,'ytick.color':INK,'axes.labelcolor':MUTED})
    fig,axes=plt.subplots(1,2,figsize=(11.8,4.18))
    fig.subplots_adjust(left=.125,right=.97,bottom=.26,top=.73,wspace=.38)
    def heading(x,title,description):
        fig.text(x,.885,title,size=14.3,weight='bold')
        fig.text(x,.801,description,size=10.7,color=MUTED)
    heading(.027,'a   Does the observation date matter?',
            'Same-day agreement minus the date-shuffled expectation')
    heading(.545,'b   Does the finer map reduce error?',
            f'TxSON, {tx.year.iloc[0]}     |     {tx.stations.iloc[0]} stations on {tx.days.iloc[0]} common mornings')
    for ax in axes:
        ax.spines[:].set_visible(False)
        ax.set_ylim(2.52,-.52)
        ax.set_axisbelow(True)
        ax.tick_params(length=0,pad=6)
        ax.grid(axis='x',color='#E1E9ED',lw=.8)
        ax.axvline(0,color='#869AA4',lw=1.15)
    a,b=axes
    a.set(xlim=(-5.45,5.45),xticks=[-4,-2,0,2,4],yticks=np.arange(3),
          yticklabels=[f'{v.km} km   (n={v.parents})' for v in ref.itertuples()])
    a.set_xlabel('Additional agreement (percentage points)',labelpad=8)
    for j,v in enumerate(ref.itertuples()):
        if np.isfinite(v.lo):
            a.plot([v.lo*100,v.hi*100],[j,j],lw=2.4,c=TEAL)
        a.scatter(100*v.extra,j,s=62,c=TEAL,zorder=3)
        a.annotate(f'{100*v.extra:+.2f}'.replace('-','−'),(100*v.extra,j),
                   xytext=(0,11),textcoords='offset points',ha='center',size=10.4,weight='bold',
                   bbox=dict(fc='white',ec='none',pad=.8))
    b.set(xlim=(-42,17),xticks=[-40,-30,-20,-10,0,10],yticks=np.arange(3),
          yticklabels=[f'{k} km' for k in tx.km])
    b.set_xlabel('Spatial MSE reduction vs uniform 36 km (%)',labelpad=8)
    for j,v in enumerate(tx.itertuples()):
        b.plot([100*v.fixed_skill,100*v.daily_skill],[j,j],color='#BECBD0',lw=1.8)
        b.scatter(v.fixed_skill*100,j,marker='s',s=48,c=ORANGE,zorder=3)
        b.scatter(v.daily_skill*100,j,s=62,c=TEAL,zorder=3)
        b.annotate(f'{100*v.daily_skill:+.1f}%'.replace('-','−'),(100*v.daily_skill,j),
                   xytext=(0,11),textcoords='offset points',ha='center',size=10.4,weight='bold',
                   bbox=dict(fc='white',ec='none',pad=.8))
    fig.text(.027,.04,'n counts 36 km cells. Lines show 95% intervals for n ≥ 6.',size=10,color=MUTED)
    fig.text(.59,.04,'■  Previous summer',size=10.5,color=ORANGE,weight='bold')
    fig.text(.79,.04,'●  Daily water balance',size=10.5,color=TEAL,weight='bold')
    fig.savefig(OUT/'split_evidence.png',dpi=156,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    main()
