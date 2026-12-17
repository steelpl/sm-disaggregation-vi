"""Plot only derived statistics and annual averages. No station identifiers."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, MultipleLocator, FormatStrFormatter
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from scipy.io import loadmat

from inputs import CELLS, cell_path

OUT = Path(__file__).parent / 'results'
NAVY, GREY, BLUE, ORANGE = '#152f45', '#52677a', '#007d83', '#c05924'
PARENTS = [(area, cell_path(Path(area), *rc)) for area in CELLS for rc in CELLS[area]]
LABELS = ['TxSON', 'REMEDHUS N', 'REMEDHUS S']
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                     'text.color': NAVY, 'axes.labelcolor': NAVY,
                     'axes.edgecolor': '#afbfcb', 'axes.titleweight': 'bold',
                     'xtick.color': GREY, 'ytick.color': GREY,
                     'axes.spines.top': False, 'axes.spines.right': False})


def validation(base):
    st = pd.read_csv(base/'scores_private.csv')
    sp = pd.read_csv(OUT/'spatial.csv')
    paired = st[st.subset == 'all'].pivot(index=['network', 'station'],
                                          columns='method', values='ubrmse')
    spatial = sp[sp.subset == 'all'].pivot(index='parent', columns='method',
                                            values='spatial_rmse')
    fig = plt.figure(figsize=(11.2, 5.55), facecolor='white')
    increased = int((paired.fine > paired.coarse).sum())
    total = len(paired)
    title = (f'Downscaling increased ubRMSE at all {total} stations' if increased == total
             else f'ubRMSE increased at {increased} of {total} stations')
    fig.text(.063, .92, title,
             size=18, weight='bold')
    fig.text(.063, .862, 'Morning PGMN SMAP L3  /  HLS-VI NDVI  /  matched ISMN observations',
             color=GREY, size=11)
    a = fig.add_axes([.090, .190, .347, .535])
    b = fig.add_axes([.620, .190, .331, .535])
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis='x', color='#e6edf0', linewidth=.8)
        ax.tick_params(length=0, pad=7)
        ax.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    a.set_title('A   Temporal error by station', loc='left', pad=19, fontsize=12)
    a.grid(axis='y', color='#e6edf0', linewidth=.8)
    lim = np.ceil(100*paired[['coarse', 'fine']].max().max())/100 + .006
    a.plot([0, lim], [0, lim], color='#718496', ls='--', lw=1.2)
    for net, color, marker, label in [('TxSON', BLUE, 'o', 'TxSON 2022'),
                                        ('REMEDHUS', ORANGE, '^', 'REMEDHUS 2024')]:
        q = paired.loc[net]
        a.scatter(q.coarse, q.fine, label=f'{label} ({len(q)})', s=45, marker=marker,
                  color=color, alpha=.85, edgecolor='white', linewidth=.7)
    a.set(xlim=(0, lim), ylim=(0, lim), xlabel='36 km ubRMSE (m³/m³)', ylabel='1 km ubRMSE (m³/m³)')
    a.xaxis.set_major_locator(MaxNLocator(5))
    a.yaxis.set_major_locator(MaxNLocator(5))
    a.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    a.legend(loc='lower right', frameon=False, fontsize=9, borderpad=.1)
    b.set_title('B   Error in within-cell contrasts', loc='left', pad=19, fontsize=12)
    y = np.array([2, 1, 0])
    q = spatial.loc[[p.name for _, p in PARENTS]]
    for shift, key, label, color in [(.15, 'coarse', '36 km', '#8c9ca9'),
                                       (-.15, 'fine', '1 km', NAVY)]:
        h = b.barh(y+shift, q[key], .24, color=color, label=label)
        b.bar_label(h, fmt='%.4f', padding=5, color=color, fontsize=9)
    b.set(yticks=y, yticklabels=LABELS, xlabel='Spatial RMSE (m³/m³)', ylim=(-.52, 2.68),
          xlim=(0, q[['coarse', 'fine']].max().max()*1.24))
    b.xaxis.set_major_locator(MultipleLocator(.02))
    b.legend(loc='upper right', ncol=2, frameon=False, fontsize=9, borderpad=.1)
    fig.text(.063, .038, 'A   Points above the line have larger error at 1 km.        '
             'B   Each day is centred over the same sampled 1 km pixels.', color=GREY, size=9)
    fig.savefig(OUT/'validation.png', dpi=160)
    plt.close(fig)


def maps(base):
    rows = []
    for area, path in PARENTS:
        d = loadmat(base/path/'daily_1km.mat', simplify_cells=True)
        v = loadmat(base/path/'vi.mat', simplify_cells=True)
        dates = d['dates']
        ndvi = v['vi'][:, :, -len(dates):].mean(axis=2, dtype=float)
        sm = (d['fine']-d['coarse'][None, None, :]).mean(axis=2)
        assert abs(np.nanmean(sm)) < 1e-4
        rows.append((ndvi, sm, str(dates[0])[:4]))
    fig, ax = plt.subplots(2, 3, figsize=(10.5, 7.65))
    fig.subplots_adjust(top=.784, bottom=.103, left=.086, right=.82, wspace=.09, hspace=.15)
    fig.text(.07, .923, 'Annual patterns within the three SMAP cells', size=18, weight='bold')
    fig.text(.07, .87, 'Each square contains 36 × 36 nested pixels. The bottom row shows '
             'the mean departure from daily SMAP.', color=GREY, size=10)
    cm = LinearSegmentedColormap.from_list('wet', ['#9e4611', '#f0bf84', '#f8f8f4', '#7cc9ca', '#005f73'])
    vmax = np.ceil(max(np.nanmax(np.abs(z[1])) for z in rows)*100)/100
    for j, (vi, sm, year) in enumerate(rows):
        ax[0, j].set_title(f'{LABELS[j]}   /   {year}', fontsize=11, pad=10)
        v = ax[0, j].imshow(vi, cmap='YlGn', vmin=0, vmax=1, interpolation='nearest')
        s = ax[1, j].imshow(sm, cmap=cm, vmin=-vmax, vmax=vmax, interpolation='nearest')
        for a in ax[:, j]:
            a.set(xticks=[], yticks=[])
            a.set_facecolor('#9fa7b0')
            for edge in a.spines.values():
                edge.set_visible(False)
    for i, label in enumerate(['Mean NDVI', 'Mean SM departure']):
        ax[i, 0].set_ylabel(label, weight='bold', labelpad=10)
    for img, pos, label in [(v, .468, 'NDVI'), (s, .104, 'm³/m³')]:
        cb = fig.colorbar(img, cax=fig.add_axes([.85, pos, .016, .308]))
        cb.set_label(label, labelpad=9)
        cb.outline.set_visible(False)
    fig.text(.07, .039, 'EASE-Grid 2.0 Global  /  north up  /  grey pixels lack sufficient land observations. '
             'The maps span the full test year.', color=GREY, size=9)
    fig.savefig(OUT/'patterns.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    validation(Path(sys.argv[1]))
    maps(Path(sys.argv[1]))
