"""Post hoc control. Change the rain source on the same previous US observations."""
from census import Path, sys, np, pd, OUT
from weather import grid, filename, collect
from radar_fields import history, phases, aggregate, features, TILE
import time


def main(b):
    old = b.parent/'s1_holdout'
    d = pd.read_csv(old/'comparisons_private.csv')
    d = d[(d.year==2025)&d.common&d.local].copy()
    assert len(d)==17
    cells = {c:{grid(c,q) for t in g.itertuples() for q in [t.i,t.j]} for c,g in d.groupby('cell')}
    for y in range(2022,2025):
        points = sorted({(lat,lon) for coords in cells.values() for _,lat,lon in coords
                         if not filename(b,y,lat,lon).is_file()})
        for i in range(0,len(points),5):
            collect(b,y,points[i:i+5])
            time.sleep(1.1)
    out = []
    for c,g in d.groupby('cell'):
        with np.load(old/'maps'/f'{c}_2025.npz') as f:
            dates,db = pd.DatetimeIndex(f['dates']),f['db']
            a,e = history(b,cells[c],dates)
            states = phases(a,e,5)&np.isfinite(a+e)[None,:,:]
            med,_ = aggregate(db,states[:,:,TILE],minimum=2)
            pred = features(med)
            for q in g.itertuples():
                assert TILE[q.i]==TILE[q.j]
                for method in ['retained','response','loss_signed']:
                    v = f[method][q.i]-f[method][q.j]
                    assert abs(v-getattr(q,method))<1e-10
                    out.append(dict(method=method,site=q.site,obs=q.obs,aorc=v,era5=pred[method][q.i]-pred[method][q.j]))
    z = pd.DataFrame(out)
    z.to_csv(b/'rain_check_private.csv',index=False)
    rows = []
    for method,g in z.groupby('method'):
        t = g.dropna()
        rows.append(dict(method=method,original_pairs=len(g),matched=len(t),parents=t.site.nunique(),
                         correct_aorc=((1+np.sign(t.obs*t.aorc))/2).sum(),
                         correct_era5=((1+np.sign(t.obs*t.era5))/2).sum(),
                         flipped=(t.aorc*t.era5<0).sum()))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT/'rain_check.csv',index=False)
    print(frame.to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
