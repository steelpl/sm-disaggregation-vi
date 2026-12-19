"""Diagnostic only. Check persistence and the map on the very same pixel pairs."""
from itertools import combinations
import sys
from panel import Path, np, pd, panel, observations, summer, GROUP, save


def paired(b):
    rows = []
    for s in panel(b):
        ix,p,y,_,_,_,_ = observations(b,s)
        before = summer(s.year-1)
        with np.load(b/f'grids_{s.cell}.npz') as z:
            f = z['f'][p]
            mask = z['mask'][p]
        live = np.isfinite(y[ix])
        local = np.any([live[:,GROUP[p]==k].sum(1)>=2 for k in np.unique(GROUP[p])],axis=0)
        within = s.role!='extension' or local.sum()>=60
        for i,j in combinations(range(len(p)),2):
            if not mask[i] or not mask[j]:
                continue
            now = y[ix,i]-y[ix,j]
            prev = y[before,i]-y[before,j]
            both = np.isfinite(now) & np.isfinite(prev)
            if both.sum() < 30:
                continue
            a,b0,soil = now[both].mean(), prev[both].mean(), f[i]-f[j]
            if min(abs(a),abs(b0),abs(soil)) < 1.e-12:
                continue
            same = GROUP[p[i]]==GROUP[p[j]]
            rows.append(dict(group=s.role, site=s.site, network=s.network,
                             local=same and within, days=int(both.sum()),
                             repeats=a*b0>0, map_right=a*soil>0,
                             current=a, previous=b0, static=soil))
    return pd.DataFrame(rows)


def report(z):
    rows = []
    for scope,d in [('all_pairs',z), ('within9',z[z.local])]:
        for role,g in d.groupby('group'):
            for net,h in [('all',g)]+list(g.groupby('network')):
                avg = h.groupby('site')[['repeats','map_right']].mean().mean()
                rows.append(dict(group=role,scope=scope,network=net,parents=h.site.nunique(),
                                 pairs=len(h),pair_days=h.days.sum(),same_order=h.repeats.sum(),
                                 soil_correct=h.map_right.sum(),repeat_fraction=h.repeats.mean(),
                                 soil_fraction=h.map_right.mean(),
                                 repeat_parent_mean=avg.repeats,soil_parent_mean=avg.map_right,
                                 median_abs_observed=h.current.abs().median(),
                                 median_abs_map=h.static.abs().median()))
    tab = pd.DataFrame(rows)
    save(tab,'ordering')
    print(tab[tab.network=='all'].iloc[:,:10].to_string(index=False))


if __name__=='__main__':
    root = Path(sys.argv[1])
    z = paired(root)
    z.to_csv(root/'ordering_private.csv',index=False)
    both = z[z.group.isin(['external','extension'])].copy()
    both['group'] = 'combined2024'
    report(pd.concat([z,both],ignore_index=True))
