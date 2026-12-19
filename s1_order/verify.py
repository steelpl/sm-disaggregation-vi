"""Verify time cutoffs, independent medians, rank rasters and paired counts."""
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import rasterio as rio

OUT = Path(__file__).resolve().parent/'results'


def check_map(path,year,levels):
    with np.load(path) as z:
        d = pd.DatetimeIndex(z['dates'])
        db = z['db']
        assert d.is_monotonic_increasing and d.normalize().is_unique
        assert d.max()<pd.Timestamp(year,1,1) and d.min()>=pd.Timestamp(year-levels,1,1)
        assert d.month.isin([6,7,8,9]).all()
        # Derive the middle order statistics by sorting, independently of nanmedian.
        field = np.zeros(db.shape[1])
        idx = np.arange(len(field))
        for k in range(year-levels,year):
            v = np.sort(db[d.year==k],axis=0)
            if not len(v):
                field[:] = np.nan
                break
            n = np.isfinite(v).sum(axis=0)
            med = (v[(n-1)//2,idx]+v[n//2,idx])/2
            med[n<3] = np.nan
            field += med/levels
        np.testing.assert_allclose(field,z['score'],atol=1.e-11,rtol=0,equal_nan=True)
        v = z['score']
    if not np.isfinite(v).any():
        return 0
    with rio.open(path.with_suffix('.tif')) as ds:
        assert ds.crs.to_epsg()==6933 and ds.shape==(36,36) and ds.count==2
        assert int(ds.tags()['last_year'])==year-1
        a,rank = ds.read(masked=True).filled(np.nan).reshape(2,-1)
        np.testing.assert_array_equal(a,v.astype('float32'))
        np.testing.assert_array_equal(np.isfinite(rank),np.isfinite(v))
        order = np.arange(1296).reshape(4,9,4,9).transpose(0,2,1,3).reshape(16,81)
        for row in order:
            p = row[np.isfinite(v[row])]
            if len(p):
                assert abs(rank[p].mean(dtype='f8')-50)<1.e-5
                assert np.all(np.diff(rank[p][np.argsort(v[p])])>=0)
    return 1


def verify(b):
    sample = pd.read_csv(b.parent/'simple_offsets'/'panel_private.csv').set_index('site')
    maps = pd.read_csv(OUT/'coverage.csv')
    n = 0
    for row in maps.itertuples():
        c = sample.loc[row.site,'cell']
        label = 'five' if row.summers==5 else str(row.target)
        n += check_map(b/'maps'/f'{c}_{label}.npz',row.target,row.summers)
    pairs = pd.read_csv(b/'pairs_private.csv')
    table = pd.read_csv(OUT/'scores.csv')
    assert not pairs.duplicated(['site','year','reference','i','j']).any()
    for row in table.itertuples():
        grp = ['external','extension'] if row.group=='combined' else [row.group]
        g = pairs[pairs.group.isin(grp) & (pairs.year==row.year) & (pairs.reference==row.reference)]
        if row.scope=='within9':
            g = g[g.local]
        assert row.eligible==len(g)
        g = g.dropna(subset=['vv','soil'])
        assert len(g)==row.pairs and g.site.nunique()==row.parents
        for key,reported in [('vv',row.s1_hits),('soil',row.soil_hits)]:
            assert ((g[key]*g.observed>0).sum()+.5*(g[key]==0).sum())==reported
        assert abs(row.difference-(row.s1_hits-row.soil_hits)/len(g))<1e-8
    matched = table.query("group=='combined' and year==2024 and reference=='matched'")
    assert matched.loc[matched.scope=='within9','eligible'].item()==23
    assert matched.loc[matched.scope=='all_pairs','eligible'].item()==137
    archive = json.loads((b/'queue_private.json').read_text())
    extra = json.loads((b/'edges'/'queue_private.json').read_text())
    win = json.loads((b/'windows_private.json').read_text())
    links = json.loads((b/'edges'/'links_private.json').read_text())
    cat = {x['id']:x for x,_ in archive+extra}
    main,primary = set(),set()
    for s in sample.itertuples():
        cell = str(s.cell)
        for k in win[cell][str(s.year)]:
            main.add(k)
            primary.add(k)
            primary.update(links[cell].get(k,[]))
    for d in links.values():
        for k,neighbors in d.items():
            for j in neighbors:
                assert cat[j]['day']==cat[k]['day'] and cat[j]['track']==cat[k]['track']
                assert cat[j]['direction']==cat[k]['direction'] and k[:3]==j[:3]
                assert abs((pd.Timestamp(cat[j]['when'])-pd.Timestamp(cat[k]['when'])).total_seconds())<=65
    out = dict(central_frames=len(archive),edge_frames=len(extra),unique_frames=len(cat),
               primary_centers=len(main),primary_unique_frames=len(primary),map_checks=len(maps),
               geotiffs=n,score_rows=len(table),zero_support=int((maps.valid_pixels==0).sum()))
    print(out)
    pd.DataFrame([out]).to_csv(OUT/'checks.csv',index=False)


if __name__=='__main__':
    verify(Path(sys.argv[1]))
