"""Plot paired spatial scores and an input-selected storm on the remote machine."""
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from balance import OUT, EVAL, np, pd

INK = '#142f43'
MUTED = '#536b78'
TEAL = '#00786b'
RED = '#ad4522'


def scores():
    table = pd.read_csv(OUT/'spatial.csv')
    df = table.query("utc==11 and metric=='level' and subset=='all'").set_index(['scale','method'])
    fig = plt.figure(figsize=(12.2,5.0))
    fig.text(.04,.89,'Finer rainfall did not consistently reduce spatial soil moisture error',
             weight='bold',fontsize=17)
    fig.text(.04,.81,'TxSON, Texas    /    1 January to 7 November 2022    /    36 stations in 32 sampled pixels    /    11 UTC MRMS',
             color=MUTED,fontsize=11.1)
    for idx,(scale,title) in enumerate([('parent36','A    Across the 36 km parent'),
                                         ('within9','B    Within the same 9 km tile')]):
        x0 = .13 + .457*idx
        ax = fig.add_axes([x0,.295,.303,.353])
        fig.text(x0,.69,title,fontsize=12.4,weight='bold')
        ax.set_xlim(-18,12)
        ax.set_xticks([-15,-10,-5,0,5,10])
        ax.set_ylim(-.5,2.5)
        ax.set_yticks([0,1,2],labels=[] if idx else ['1 km','3 km','9 km'])
        ax.tick_params(length=0,pad=9,colors=MUTED,labelsize=11)
        ax.spines[:].set_visible(False)
        ax.grid(axis='x',color='#dce5eb',lw=.8)
        ax.axvline(0,color='#758d9b',lw=1.2)
        for j,name in enumerate(['m1','m3','m9']):
            r = df.loc[(scale,name),:]
            v = r.skill*100
            col = TEAL if v>.0001 else RED if v<-.0001 else MUTED
            ax.plot([r.lo*100,r.hi*100],[j,j],lw=2.8,color=col,solid_capstyle='round')
            ax.scatter(v,j,c=col,s=73,zorder=3,edgecolors='white',linewidths=1)
            label = f'{v:+.2f}%' if abs(v)>.0001 else '0.00%'
            ax.text(13.1,j,label,ha='left',va='center',fontsize=11.4,color=col,weight='bold')
    fig.text(.509,.165,'Spatial MSE reduction relative to 36 km rainfall (%)',ha='center',fontsize=11.4)
    fig.text(.04,.061,'Positive values indicate lower error. Lines show paired 95% intervals from 5,000 resamples of 30-day blocks.',
             fontsize=10.4,color=MUTED)
    fig.savefig(OUT/'comparison.png',dpi=150)
    plt.close(fig)


def storm(base):
    with np.load(base/'fields11_private.npz') as f:
        p = f['rain'][365:].reshape(-1,36,36)
        v = p.reshape(-1,4,9,4,9).var((2,4)).mean((1,2))
        t = np.argmax(v)
        fields = [p[t]]+[f[k][365+t].reshape(36,36) for k in ['m9','m3','m1']]
        parent = f['parent'][365+t]
    fig = plt.figure(figsize=(12.1,4.85))
    fig.text(.036,.894,f'One rainfall event and three WBM estimates on {EVAL[t]:%d %B %Y}'.replace('03 September','3 September'),
             fontsize=16,weight='bold')
    fig.text(.036,.815,f'Each map spans 36 km. The three soil moisture fields have the same mean of {parent:.3f} m³/m³.',
             color=MUTED,fontsize=11)
    sm = LinearSegmentedColormap.from_list('soil',['#9b4924','#eabc82','#f1eddc','#6bb4bc','#00527b'])
    for idx,(field,title) in enumerate(zip(fields,['MRMS rainfall','9 km rainfall','3 km rainfall','1 km rainfall'])):
        ax = fig.add_axes([.033+idx*.243,.279,.214,.454])
        img = ax.imshow(field,cmap=sm if idx else 'Blues',
                        vmin=.20 if idx else 0,vmax=.48 if idx else 80,interpolation='nearest')
        ax.set_xticks([])
        ax.set_yticks([])
        ax.spines[:].set_visible(False)
        ax.set_title(title,fontsize=11.6,weight='bold',pad=8,color=INK)
        if idx in (0,3):
            cax = fig.add_axes([.049 if not idx else .383,.205,.179 if not idx else .486,.022])
            bar = fig.colorbar(img,cax=cax,orientation='horizontal',
                               ticks=[.20,.27,.34,.41,.48] if idx else [0,20,40,60,80])
            bar.outline.set_visible(False)
            bar.ax.tick_params(length=0,labelsize=9.2,pad=4,colors=MUTED)
            bar.set_label('Morning volumetric soil moisture (m³/m³)' if idx else '24 h total (mm)',fontsize=10)
    fig.text(.036,.026,'Selected by the largest mean within-tile rainfall variance. The morning fields are simulations. North is up.',
             fontsize=9.7,color=MUTED)
    fig.savefig(OUT/'storm.png',dpi=140)
    plt.close(fig)


if __name__ == '__main__':
    plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'axes.labelcolor':INK})
    scores()
    storm(Path(sys.argv[1]))