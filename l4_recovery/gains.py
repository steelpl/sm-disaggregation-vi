"""Exploratory check of amplitude after the first comparison. Two 2023 donor-only slopes."""
from scipy.signal import lfilter
from study import np, pd, DAYS, CAL, SPIN, down, center, output, inputs, source


def rain(b,c,year):
    a = np.load(source(b)/f'rain_{c}.npz')
    dates = pd.date_range(f'{year}-05-01',f'{year}-09-30')
    ids = pd.Index(DAYS[a['ix']]).get_indexer(dates)
    assert ids.min()>=0
    gamma = np.load(b.parent/'wbm_update'/'training_-1_private.npz')['full'][10]
    z = center(np.log1p(a['rain'][ids].astype(float)))
    return down(.012*gamma*lfilter([1.],[1.,-np.exp(-1/3)],z,axis=0))[31:]


def estimate(b,table):
    moments,results,records = {},{},[]
    for c in table.cell:
        g = inputs(source(b),c)
        h = down(g['static'][0])
        np.testing.assert_allclose(rain(b,c,2024),down((g['common']-g['static'])[31:153]),
                                   rtol=0,atol=1e-12)
        u = rain(b,c,2023)
        y = center(np.load(b/f'children_2023_{c}.npy')[31:])
        assert len(y)==len(u)==len(CAL) and CAL[-1]<SPIN[0]
        d = u-u.mean(0)
        v = y-y.mean(0)
        moments[c] = np.array([np.mean(h*y.mean(0)),np.mean(h*h),np.mean(d*v),np.mean(d*d)])
        results[c] = {'offset':u.mean(0)}
    for net,k in table.groupby('network'):
        t = table[table.network!=net]
        rows = [np.mean([moments[c] for c in group.cell],axis=0) for _,group in t.groupby('network')]
        assert not set(k.cell)&set(t.cell)
        a,b0,d,e = np.mean(rows,axis=0)
        stat,dyn = max(0.,a/b0),max(0.,d/e)
        records.append(dict(holdout=net,parents=len(t),networks=t.network.nunique(),
                            static_gain=stat,rain_gain=dyn))
        for c in k.cell:
            results[c].update(static=stat,rain=dyn)
    output(records,'gains')
    return results
