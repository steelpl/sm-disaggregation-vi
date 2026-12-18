"""Compare spatial offsets at the same station and a different station in its 1 km pixel."""
import sys
from itertools import combinations
from base import np,pd,labels,source,Path,publish
from screen import DAYS
from windows import station_data
from reconstruct import inputs


def pairs(base,a,inv):
    c=a.cell
    src=source(base)
    meta=np.load(src/f'obs_{c}_private.npz')
    pixels=meta['pix']
    support=inv[(inv.network==a.network)&(inv.cell==c)]
    idx=np.load(src/f'maps_{c}.npz')['ix']
    offsets=inputs(src,c)['static'][0]
    reports=[]
    for pix,g in support.groupby('pixel'):
        if g.station.nunique()<2:continue
        # A common reference of at least two other pixels removes the daily parent error.
        rest=pixels!=pix
        all_other=meta['y'][:,rest]-offsets[pixels[rest]]
        n=np.isfinite(all_other).sum(1)
        ref=np.nansum(all_other,1)/np.where(n>=2,n,np.nan)
        x=station_data(src/'subset',g,meta['seconds'])
        paired=x-offsets[pix]-ref
        for j,k in combinations(range(len(x)),2):
            both=np.isfinite(paired[[j,k]]).all(0)
            for period in ['previous_summer','first_month']:
                train=idx[:30] if period=='first_month' else DAYS.get_indexer(DAYS[idx]-pd.DateOffset(years=1))
                assert np.all(train>=0) and train.max()<idx[30]
                cal=train[both[train]]
                test=idx[30:][both[idx[30:]]]
                if len(cal)<(15 if period=='first_month' else 60) or len(test)<30:continue
                pred=paired[[j,k]][:,cal].mean(1)
                target=paired[[j,k]][:,test]
                spread=x[j,test]-x[k,test]
                reports.append(dict(cell=c,pixel=pix,network=a.network,period=period,nt=len(test),nc=len(cal),
                    ref=np.mean(target**2),own=np.mean((target-pred[:,None])**2),
                    other=np.mean((target-pred[::-1,None])**2),separation=np.mean(spread**2),
                    persistent=np.mean(spread)**2))
    return reports


def main(base):
    inv=pd.read_csv(source(base)/'subset'/'inventory_private.csv',dtype={'station':str})
    t=labels(base)
    data=[]
    for a in t[t.role=='external'].itertuples():data.extend(pairs(base,a,inv))
    out=[]
    df=pd.DataFrame(data)
    if len(data):
        df.to_csv(base/'pairs_private.csv',index=False)
        for (net,period),q in df.groupby(['network','period']):
            g=q.groupby(['cell','pixel'])[['ref','own','other','separation','persistent']].mean().mean()
            out.append(dict(network=net,period=period,parents=q.cell.nunique(),pixels=q.groupby(['cell','pixel']).ngroups,
                pairs=len(q),pair_days=q.nt.sum(),separation_rms=np.sqrt(g.separation),
                stable_share=g.persistent/g.separation,reference_rmse=np.sqrt(g.ref),
                same_rmse=np.sqrt(g.own),other_rmse=np.sqrt(g.other),
                same_skill=1-g.own/g.ref,other_skill=1-g.other/g.ref))
    result=pd.DataFrame(out)
    publish(result,'replicates')
    print(result.round(5).to_string(index=False),flush=True)


if __name__=='__main__':main(Path(sys.argv[1]))
