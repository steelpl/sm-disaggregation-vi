"""Render from the aggregate CSVs only."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

OUT = Path(__file__).resolve().parent/'results'
INK,GRAY,TEAL,BLUE,RED = '#152f46','#566f80','#007568','#255c9d','#aa4823'
mpl.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','text.color':INK,
    'axes.labelcolor':INK,'xtick.color':GRAY,'ytick.color':INK,'axes.spines.top':False,
    'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#bdcbd1'})
METHODS = ['uniform','original','joint','split','split18','common','gain_static','history']
NAMES = ['Uniform','Original VI','Joint correction','Scale separation','18 km variant','Common WBM',
         'Rescaled background¹','Previous summer²']
COLORS = [GRAY,RED,RED,TEAL,TEAL,BLUE,BLUE,GRAY]


def main():
    scores = pd.read_csv(OUT/'scores.csv').query("sample=='external'")
    pairs = pd.read_csv(OUT/'comparisons.csv').query(
        "sample=='external' and unit=='parent' and method=='split'")
    fig = plt.figure(figsize=(12.6,8.1),facecolor='white')
    fig.text(.037,.947,'Restoring 9 km soil moisture from a 36 km mean',fontsize=20,weight='bold')
    fig.text(.038,.906,'June to September 2024    /    9 parent cells weighted equally    /    3 networks',color=GRAY,fontsize=11)
    for ix,(stream,title,subtitle,xlim) in enumerate([
        ('L4mean','A    SMAP L4 field','Aggregated L4 input   ·   17,552 cell-days',.056),
        ('ISMN','B    ISMN observations','PGMN-filled L3 input   ·   3,777 cell-days',.072)]):
        x = [.203,.616][ix]
        ax = fig.add_axes([x,.488,.349,.29])
        fig.text(x,.845,title,fontsize=14,weight='bold')
        fig.text(x,.815,subtitle,color=GRAY,fontsize=10)
        data = scores[scores.stream==stream].set_index('method').loc[METHODS]
        ys = np.arange(len(data))[::-1]
        ax.axvline(data.spatial_rmse.iloc[0],color=GRAY,ls='--',lw=1,zorder=2)
        ax.barh(ys,data.spatial_rmse,height=.45,color=COLORS,zorder=3)
        for j,(y,z) in enumerate(zip(ys,data.spatial_rmse)):
            ax.text(z+xlim*.014,y,f'{z:.5f}',va='center',fontsize=9,
                    weight='bold' if j==3 else 'normal',color=COLORS[j],bbox=dict(fc='white',ec='none',pad=.55))
        ax.set_yticks(ys,labels=NAMES if ix==0 else [])
        if not ix:
            ax.get_yticklabels()[3].set_weight('bold')
            ax.get_yticklabels()[3].set_color(TEAL)
        ax.set(xlim=(0,xlim),ylim=(-.58,7.58),xlabel='Spatial RMSE (m³/m³)   ·   lower is better')
        ax.set_xticks(np.arange(0,xlim,.01))
        ax.grid(axis='x',color='#e6edf0',lw=.8,zorder=0)
        ax.tick_params(axis='y',length=0,pad=12)
        ax.tick_params(axis='x',length=3,labelsize=9)
        refs = ['original','joint','common','uniform']
        labels = ['Original VI','Joint correction','Common WBM','Uniform']
        ax = fig.add_axes([x,.156,.349,.15])
        effect = pairs[pairs.stream==stream].set_index('reference').loc[refs]
        ax.axvline(0,color=INK,lw=1)
        for j,(ref,z) in enumerate(effect.iterrows()):
            y = 3-j
            color = TEAL if z.lo>0 else RED if z.hi<0 else GRAY
            ax.plot([100*z.lo,100*z.hi],[y,y],lw=2,color=color)
            ax.scatter(100*z.skill,y,s=46,color=color,edgecolor='white',zorder=3)
            ax.text(104,y,f'{100*z.skill:+.1f}%',ha='right',va='center',fontsize=9.5,color=color,weight='bold')
        ax.set_xlim(-39,106)
        ax.set_ylim(-.55,3.55)
        ax.set_xticks([-30,0,30,60,90])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:f'{v:.0f}%'))
        ax.set_yticks([3,2,1,0],labels=labels if ix==0 else [])
        ax.tick_params(axis='y',length=0,pad=12)
        ax.tick_params(axis='x',length=3,labelsize=9)
        ax.grid(axis='x',color='#e6edf0',lw=.8)
        ax.set_axisbelow(True)
    fig.text(.038,.367,'C    MSE reduction with scale separation',weight='bold',fontsize=13)
    fig.text(.038,.333,'Each row gives the comparator. Positive values favour scale separation. Lines show 95% intervals from resampling parents.',color=GRAY,fontsize=10)
    fig.text(.038,.075,'¹ The gain uses 2023 L4 from other networks.   ² The summer mean contrast uses 2023 L4 at the same location.',color=GRAY,fontsize=9.5)
    fig.text(.038,.04,'The parent mean is removed before scoring. ISMN points sample 32 of 144 cells. Parent resampling cannot capture all regional uncertainty.',color=GRAY,fontsize=9.5)
    fig.savefig(OUT/'recovery.png',dpi=155)
    plt.close(fig)


if __name__ == '__main__':
    main()
