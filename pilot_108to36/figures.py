"""Plot matched native-retrieval results and block-average moisture contrasts."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from acquire import BLOCKS
from recover import contrast
from targets import RESULTS
from score import read

INK, MUTED, GUIDE = '#152F43', '#476173', '#DDE6EB'
TEAL, ORANGE = '#00776F', '#B54D28'
LABELS = {
    'uniform':'Uniform parent',
    'original':'Original inversion',
    'spatial':'Spatial transfer',
    'proportional':'Proportional NDVI',
    'one_slope':'Single spatial slope',
    'static_vi':'Persistent NDVI only',
    'nearby':'Nearby training',
    'coarse_only':'108 km calibration',
    'local_history':'Local SM history*',
}
NAMES = {'TX_W':'Texas, west', 'TX_E':'Texas, east',
         'ES_W':'Spain, west', 'ES_E':'Spain, east'}
plt.rcParams.update({'font.family':'DejaVu Sans', 'text.color':INK,
                     'xtick.color':MUTED, 'ytick.color':INK,
                     'axes.labelcolor':MUTED, 'axes.titlecolor':INK,
                     'font.size':10, 'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.spines.bottom':False, 'axes.spines.left':False})


def comparison():
    df = pd.read_csv(RESULTS/'scores.csv')
    q = df[(df.group == 'ALL') & (df.subset == 'native')].set_index('method').loc[list(LABELS)]
    colors = [dict(uniform=INK, original=ORANGE, spatial=TEAL).get(i, '#91A9B8') for i in q.index]
    y = np.array([0,1,2,3.55,4.55,5.55,6.55,7.55,9.1])
    fig, axes = plt.subplots(1, 2, figsize=(11.5,6.5))
    fig.subplots_adjust(left=.218, right=.966, top=.765, bottom=.17, wspace=.13)
    fig.text(.036,.925,'Recovering 36 km soil moisture from a 108 km mean', fontsize=17, weight='bold')
    fig.text(.037,.87, f"2024   /   {q.block_days.iloc[0]} complete SMAP block-days   /   36 cells in Texas and Spain",
             fontsize=11, color=MUTED)
    for j, (ax, col, heading) in enumerate(zip(axes, ['spatial_rmse','median_ubrmse'],
                                  ['a    Spatial RMSE', 'b    Median temporal ubRMSE'])):
        v = q[col].values
        ax.set_title(heading, loc='left', pad=12, weight='bold', fontsize=12)
        ax.axvline(v[0], ls=(0,(3,2)), color=INK, lw=1, zorder=1)
        ax.set_axisbelow(True)
        ax.grid(axis='x', color=GUIDE, linewidth=.65)
        ax.barh(y, v, color=colors, height=.58, zorder=2)
        ax.set_yticks(y, labels=list(LABELS.values()) if j == 0 else ['']*len(y))
        ax.set_ylim(y[-1]+.55, -.55)
        ax.set_xlim(0, max(v)*1.28)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1,2,4,5,10]))
        ax.tick_params(length=0, axis='both', pad=8)
        for level in (2.78,8.32):
            ax.axhline(level, color=GUIDE, lw=1.2)
        for i, a in enumerate(v):
            ax.text(a+.021*max(v), y[i], f'{a:.5f}', va='center', fontsize=9.4,
                    bbox=dict(facecolor='white', pad=.35, edgecolor='none'),
                    color=colors[i] if i<3 else MUTED, weight='bold' if i<3 else 'normal')
        if j == 0:
            for i, t in enumerate(ax.get_yticklabels()[:3]):
                t.set_color(colors[i])
                t.set_weight('bold')
    fig.text(.036,.074,'Errors in m³/m³. Lower values are better. Dashed lines mark uniform allocation.', color=INK)
    fig.text(.036,.032,'* Local history uses prior 36 km observations at the target. It diagnoses persistent patterns.', color=MUTED)
    fig.savefig(RESULTS/'comparison.png', dpi=155, facecolor='white')
    plt.close(fig)


def patterns(base):
    r = read(base)
    keys = ('observed', 'original', 'spatial', 'local_history')
    values = np.zeros((4,4,3,3))
    for row, b in enumerate(BLOCKS):
        days = r[b]['use']['native']
        for col, key in enumerate(keys):
            a = r[b]['truth'] if key=='observed' else r[b]['maps'][key]
            values[row,col] = 1000*contrast(a[days]).mean(0).reshape(3,3)
    limit = max(10, np.ceil(abs(values).max()/5)*5)
    cmap = LinearSegmentedColormap.from_list('moisture', ['#983B13','#F4C490','#FAFAF7','#8CC6CE','#064671'])
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
    fig, ax = plt.subplots(4,4,figsize=(9.4,8.7))
    fig.subplots_adjust(left=.206, right=.899, bottom=.121, top=.817, hspace=.15, wspace=.05)
    fig.text(.044,.944,'Which cells stay wetter than their parent?', fontsize=17, weight='bold')
    fig.text(.045,.899,'Mean 2024 departures from the daily 108 km mean on fully observed dates', fontsize=11,color=MUTED)
    for i, b in enumerate(BLOCKS):
        for j, title in enumerate(['SMAP','Original','Spatial transfer','Local history*']):
            a = ax[i,j]
            arr = values[i,j]
            im = a.imshow(arr, cmap=cmap, norm=norm, interpolation='nearest')
            for x,y in np.ndindex(3,3):
                val = arr[y,x]
                a.text(x, y, str(round(float(val))), color='white' if abs(val)>.70*limit else INK,
                       ha='center',va='center',fontsize=10)
            if i==0:
                a.set_title(title,weight='bold',fontsize=10.5,pad=10)
            if j==0:
                a.text(-.19,.56,NAMES[b],transform=a.transAxes,ha='right',weight='bold',fontsize=10)
                a.text(-.19,.39,str(r[b]['use']['native'].sum())+' days',transform=a.transAxes,
                       ha='right',fontsize=10,color=MUTED)
            a.set_xticks([])
            a.set_yticks([])
            for k in [.5,1.5]:
                a.axvline(k,color='white',lw=1)
                a.axhline(k,color='white',lw=1)
    cb = fig.colorbar(im,cax=fig.add_axes([.907,.228,.014,.47]))
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0)
    cb.ax.set_title('Wetter',fontsize=9,pad=10,color=MUTED)
    cb.ax.text(.5,-.06,'Drier',ha='center',transform=cb.ax.transAxes,color=MUTED,fontsize=9)
    fig.text(.045,.065,'Values in 10⁻³ m³/m³, rounded after averaging. North is up. Each square represents one 36 km cell.',fontsize=9.6)
    fig.text(.045,.031,'* Local history uses the 2022 and 2023 mean SMAP contrasts at the same cells.',fontsize=9.6,color=MUTED)
    fig.savefig(RESULTS/'patterns.png', dpi=150, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    comparison()
    patterns(Path(sys.argv[1]))
