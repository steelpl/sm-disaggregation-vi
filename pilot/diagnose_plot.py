"""Plot diagnostic contrasts and the effects of changing just the dNDVI term."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import numpy as np
import pandas as pd

OUT = Path(__file__).parent/'results'
navy, gray, sea, clay = '#142F44', '#50677B', '#007678', '#BB4B17'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'text.color': navy,
                     'axes.labelcolor': navy, 'axes.edgecolor': '#b6c6d0',
                     'xtick.color': gray, 'ytick.color': gray,
                     'axes.spines.top': False, 'axes.spines.right': False})


def figure():
    a = pd.read_csv(OUT/'forward_parent.csv').query("signal == 'level'").set_index('parent')
    b = pd.read_csv(OUT/'forward_spatial.csv').query(
        "coverage == 0.9 and signal == 'level'").set_index('parent')
    s = pd.read_csv(OUT/'driver_temporal.csv').query("subset == 'all'")
    fig = plt.figure(figsize=(11.4, 5.6))
    fig.text(.05, .913, 'Testing the link between NDVI and daily soil moisture',
             size=17, weight='bold')
    fig.text(.05, .852, 'Three SMAP cells   /   53 ISMN stations   /   15,604 paired station-days',
             color=gray, size=11)
    ax = fig.add_axes([.16, .24, .29, .415])
    bx = fig.add_axes([.59, .24, .35, .415])
    fig.text(.05, .755, 'A   Does the relationship hold across space?', weight='bold', size=11)
    fig.text(.54, .755, 'B   What if we reduce the daily NDVI term?', weight='bold', size=11)
    parents = ['r101c218', 'r069c468', 'r070c468']
    y = np.arange(2, -1, -1)
    ax.set_axisbelow(True)
    ax.axvline(0, color='#afc2d0', linewidth=1)
    for dy, lab, values, color in [(.16, '36 km temporal r', a.loc[parents, 'r'], navy),
                                   (-.16, '1 km spatial r', b.loc[parents, 'median_r'], clay)]:
        bars = ax.barh(y+dy, values, height=.245, color=color, label=lab)
        ax.bar_label(bars, fmt='%.2f', padding=4, color=color, fontsize=9)
    ax.set(xlim=(-1, 1.32), ylim=(-.53, 2.65), yticks=y,
           yticklabels=['TxSON', 'REMEDHUS N', 'REMEDHUS S'],
           xticks=[-1, -.5, 0, .5, 1], xlabel='Pearson correlation')
    ax.legend(bbox_to_anchor=(.35, 1.125), loc='upper center', frameon=False,
              ncol=2, fontsize=9, handlelength=1.5, columnspacing=1.3)
    for net, color, marker in [('TxSON', sea, 'o'), ('REMEDHUS', clay, 's')]:
        g = s[s.network == net].set_index('method').median_ubrmse
        keys = ['zero', 'tenth', 'half', 'replay']
        bx.plot([0, .1, .5, 1], g.loc[keys], marker=marker, markersize=6, label=net,
                lw=1.9, color=color)
        bx.axhline(g['coarse'], color=color, lw=1.2, ls='--')
    bx.set(xlim=(-.045, 1.045), xticks=[0, .1, .5, 1],
           xticklabels=['0', '0.1', '0.5', '1.0'], ylim=(.041, .0765),
           yticks=[.045, .050, .055, .060, .065, .070, .075],
           xlabel='Multiplier on the NDVI change term', ylabel='Median ubRMSE (m³/m³)')
    bx.yaxis.set_major_formatter(FormatStrFormatter('%.3f'))
    bx.set_axisbelow(True)
    bx.grid(axis='y', color='#e4ebef')
    bx.legend(loc='upper center', bbox_to_anchor=(.5, 1.125), ncol=2, frameon=False, fontsize=9)
    for axis in [ax, bx]:
        axis.tick_params(length=0, pad=6)
    fig.text(.05, .085, 'A   NDVI versus weighted soil moisture. Spatial r is the', size=9, color=gray)
    fig.text(.05, .043, '      median across days. Four pixels had gauges in the south cell.', size=9, color=gray)
    fig.text(.54, .085, 'B   Dashed lines mark the 36 km baselines. At zero,', size=9, color=gray)
    fig.text(.54, .043, '      initial spatial contrasts can still persist in the model.', size=9, color=gray)
    fig.savefig(OUT/'diagnosis.png', dpi=155)
    plt.close(fig)


if __name__ == '__main__':
    figure()
