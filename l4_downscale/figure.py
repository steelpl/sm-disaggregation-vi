"""A scale-specific comparison from aggregate scores. No locations are plotted."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import pandas as pd
import numpy as np

OUT = Path(__file__).resolve().parent/'results'
INK,GRAY,BLUE,TEAL,RUST = '#172f44','#51687a','#3869a5','#037669','#ab4828'
mpl.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','text.color':INK,
    'axes.spines.top':False,'axes.spines.left':False,'axes.spines.right':False,
    'axes.edgecolor':'#b2c3ce','xtick.color':GRAY,'ytick.color':INK})
METHODS = ['common','transfer','separated','one_rain','multi_rain','multi_rate']
NAMES = ['Common WBM','Regional rainfall memory','Previous scale separation',
         'One summer + rain','Three summers + rain','Three summers + rain + VI']
COLORS = [GRAY,GRAY,GRAY,BLUE,TEAL,RUST]


def panel(fig,p,scope,x,title,desc,xlim,ticks):
    fig.text(x,.824,title,weight='bold',fontsize=13)
    fig.text(x,.795,desc,color=GRAY,fontsize=9.5)
    ax = fig.add_axes([x,.487,.279,.278])
    data = p[p.scope==scope].set_index('method').loc[METHODS]
    ax.axvline(0,lw=1.1,color=INK)
    ys = np.arange(len(data))[::-1]
    for j,(y,row) in enumerate(zip(ys,data.itertuples())):
        color = COLORS[j]
        ax.plot([100*row.lo,100*row.hi],[y,y],lw=2,color=color,solid_capstyle='round')
        ax.scatter(row.skill*100,y,s=70,color=color,edgecolor='white',lw=1,zorder=3)
        ax.text(1.04,y,f'{100*row.skill:+.2f}%',transform=ax.get_yaxis_transform(),
                ha='left',va='center',fontsize=10,weight='bold',color=color)
    ax.set_xlim(xlim)
    ax.set_ylim(-.56,5.56)
    ax.set_xticks(ticks)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:f'{v:.0f}%'))
    ax.set_yticks(ys,labels=NAMES if scope=='spatial' else [])
    for i,t in enumerate(ax.get_yticklabels()):
        t.set_color(COLORS[i])
        if i>=4:
            t.set_weight('bold')
    ax.tick_params(axis='y',length=0,pad=10)
    ax.tick_params(axis='x',length=3,labelsize=9)
    ax.grid(axis='x',color='#e2ebef')
    ax.set_axisbelow(True)


def main():
    df = pd.read_csv(OUT/'comparisons.csv')
    p = df[(df.group=='external')&(df.length==30)&(df.reference=='uniform')]
    agg = pd.concat([pd.read_csv(OUT/f'{name}.csv') for name in ['scores','geography']])
    fig = plt.figure(figsize=(12.8,8.2),facecolor='white')
    fig.text(.038,.943,'Can the model distinguish 1 km pixels inside a 9 km cell?',fontsize=19,weight='bold')
    fig.text(.039,.899,'ISMN spatial MSE reduction relative to uniform allocation. Positive values indicate lower error.',fontsize=11,color=GRAY)
    panel(fig,p,'spatial',.235,'A    Across 36 km parents','9 parents   /   44 pixels   /   5,145 pixel-days',
          (-4,10.6),[-4,-2,0,2,4,6,8,10])
    panel(fig,p,'within9',.615,'B    Within 9 km cells','7 parents   /   16 pairs   /   1,023 cell-days',
          (-3.6,2.25),[-3,-2,-1,0,1,2])
    fig.text(.039,.415,'Points show equal-parent estimates for June to September 2024. Lines show 95% paired 30-day block intervals at those sites.',color=GRAY,fontsize=9.6)
    fig.text(.038,.355,'C    Performance of the full model varies across networks',weight='bold',fontsize=13)
    data = agg[(agg.method=='multi_rate')&agg.scope.isin(['spatial','within9'])].pivot(
        index='scope',columns='group',values='skill')
    groups = ['SNOTEL','SOILSCAPE','XMS-CAT','repeat','texas']
    titles = ['SNOTEL','SOILSCAPE','XMS-CAT','REMEDHUS','TxSON']
    notes = ['6 parents','2 parents','1 parent','Repeat, 2024','Texas, 2022']
    for i,label in enumerate(['Across 36 km','Within 9 km']):
        fig.text(.04,.202-.063*i,label,weight='bold',fontsize=10.6,va='center')
    for i,(g,label,note) in enumerate(zip(groups,titles,notes)):
        x = .23+i*.146
        fig.text(x+.071,.298,label,weight='bold',ha='center',fontsize=10.7)
        fig.text(x+.071,.268,note,color=GRAY,ha='center',fontsize=9)
        for j,scope in enumerate(['spatial','within9']):
            y = .202-.063*j
            val = data.loc[scope,g]
            fc = '#eef2f5' if np.isnan(val) else '#e1f1ed' if val>=0 else '#f8e8e0'
            fig.add_artist(plt.Rectangle((x,y-.029),.142,.058,transform=fig.transFigure,fc=fc,ec='none'))
            fig.text(x+.071,y,'No pair' if np.isnan(val) else f'{100*val:+.2f}%',ha='center',va='center',
                     weight='bold',fontsize=10.7,color=GRAY if np.isnan(val) else TEAL if val>=0 else RUST)
    fig.text(.038,.052,'Panel C shows the complete three-summer model with VI. REMEDHUS and Texas are separate checks. Earlier Texas data informed the rate fit.',color=GRAY,fontsize=9.4)
    fig.savefig(OUT/'validation.png',dpi=150)
    plt.close(fig)


if __name__=='__main__':
    main()
