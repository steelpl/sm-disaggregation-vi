"""A paired, descriptive summary of spatial support and sampling sensitivity."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

OUT = Path(__file__).resolve().parent/'results'
INK, GRAY, TEAL, RUST, GRID = '#132f42', '#516673', '#00756c', '#ab431a', '#d2dee3'


def main():
    d = pd.read_csv(OUT/'daily.csv').set_index(['design', 'km'])
    metrics = pd.read_csv(OUT/'diagnostics.csv').set_index(['design', 'km'])
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'text.color': INK,
                         'xtick.color': GRAY, 'axes.spines.left': False,
                         'axes.spines.right': False, 'axes.spines.top': False})
    fig = plt.figure(figsize=(12.4, 5.95), facecolor='white')
    fig.text(.04, .906, 'ISMN groups agree more often within a cell than on differences between cells',
             weight='bold', fontsize=16.1)
    fig.text(.04, .843, 'Local morning soil moisture   /   June to September   /   Mean of at least three earlier summers removed',
             color=GRAY, fontsize=11.6)
    fig.text(.167, .743, 'A   Daily anomaly agreement', fontsize=13, weight='bold')
    fig.text(.594, .743, 'B   Change in spatial agreement', fontsize=13, weight='bold')
    fig.text(.167, .687, '●  Within a cell', color=TEAL, fontsize=10.9, weight='bold')
    fig.text(.319, .687, '◆  Between cells', color=INK, fontsize=10.9, weight='bold')
    fig.text(.594, .687, '●  All pairs', color=INK, fontsize=10.9, weight='bold')
    fig.text(.72, .687, '■  Constant series excluded', color=RUST, fontsize=10.9, weight='bold')
    a = fig.add_axes([.166, .267, .353, .364])
    b = fig.add_axes([.596, .267, .350, .364])
    for ax in [a, b]:
        ax.set_ylim(-.5, 2.5)
        ax.set_yticks([])
        ax.spines['bottom'].set_color(GRID)
        ax.xaxis.grid(True, color=GRID, lw=.75)
        ax.set_axisbelow(True)
        ax.tick_params(axis='x', length=0, pad=8, labelsize=10)
        for y in [.5, 1.5]:
            ax.axhline(y, color='#eaf0f3', lw=1)
    a.set_xlim(38, 94)
    a.set_xticks([40, 50, 60, 70, 80, 90], labels=['40', '50', '60', '70', '80', '90%'])
    b.set_xlim(-17, 17)
    b.set_xticks([-15, -10, -5, 0, 5, 10, 15])
    b.axvline(0, color='#8398a5', lw=1.15)
    for y, k in [(2, 1), (1, 3), (0, 9)]:
        main = d.loc[('primary', k), :]
        clean = d.loc[('no_flat', k), :]
        yfig = .267+.364*(y+.5)/3
        fig.text(.04, yfig+.008, f'{k} km', weight='bold', fontsize=12.5)
        fig.text(.04, yfig-.03, f'{int(main.pairs)} pairs / {int(main.parents)} regions',
                 fontsize=9.8, color=GRAY)
        within = 100*metrics.loc[('primary', k), 'cell_agreement']
        spatial = 100*main.anomaly
        a.plot([spatial, within], [y, y], lw=2.3, color='#afc1c7')
        for val, color, marker, lab, align in [(within, TEAL, 'o', 1.6, 'left'),
                                               (spatial, INK, 'D', -1.6, 'right')]:
            a.scatter(val, y, s=60, marker=marker, color=color, zorder=4)
            a.text(val+lab, y, f'{val:.1f}', color=color, va='center', ha=align, weight='bold', fontsize=11)
        for val, yy, color, marker in [(main.difference*100, y+.16, INK, 'o'),
                                       (clean.difference*100, y-.16, RUST, 's')]:
            b.plot([0, val], [yy, yy], lw=2.1, color=color, alpha=.65)
            b.scatter(val, yy, s=48, color=color, marker=marker, zorder=4)
            b.text(val+(.9 if val >= 0 else -.9), yy, f'{val:+.1f}', color=color, va='center',
                   ha='left' if val >= 0 else 'right', weight='bold', fontsize=10.7)
    fig.text(.342, .172, 'Agreement across disjoint groups (%)', ha='center', fontsize=10.8)
    fig.text(.771, .172, 'Anomaly minus raw (percentage points)', ha='center', fontsize=10.8)
    fig.text(.04, .092, 'Within a cell, both groups place the day on the same side of their own historical mean. Between cells, they agree on the order.',
             fontsize=10, color=GRAY)
    fig.text(.04, .048, 'Each pair receives equal weight. Excluding pairs with a constant test series leaves 6, 15 and 21 pairs. Regions are 36 km cells.',
             fontsize=10, color=GRAY)
    fig.savefig(OUT/'comparison.png', dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    main()
