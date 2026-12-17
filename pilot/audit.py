"""Recheck the maps and quantify the extra variance of the downscaled series."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import loadmat
import rasterio

from inputs import CELLS, cell_path, corner
from prepare_vi import cube, interpolate

OUT = Path(__file__).parent/'results'


def audit(base):
    rows, inventory, summary = [], [], []
    for area in CELLS:
        scenes = pd.read_csv(base/area/'scenes.csv')
        assert scenes.scene.is_unique
        for key in ('Fmask', 'NDVI'):
            for url in scenes[key]:
                assert (base/area/'hls'/url.split('/')[-1]).is_file()
        inventory.append(scenes[['scene', 'date', 'cloud']].assign(network=area))
        for rc in CELLS[area]:
            path = cell_path(base/area, *rc)
            q = pd.read_csv(path/'matches_private.csv', parse_dates=['date'])
            v = loadmat(path/'vi.mat', simplify_cells=True)
            d = loadmat(path/'daily_1km.mat', simplify_cells=True)
            n = len(v['dates'])-len(d['dates'])
            land = d['land'].astype(bool)
            # Every accepted calibration observation remains a knot, and
            # the final calibration endpoint cannot depend on a future scene.
            sampled = v['sampled'][land]
            acq = v['acq'].astype(int)-1
            interp = v['vi'][land]
            ok = np.isfinite(sampled)
            np.testing.assert_allclose(interp[:, acq][ok], sampled[ok], atol=1e-7)
            last = np.where(ok & (acq < n), acq, -1).max(axis=1)
            assert (last >= 0).all()
            np.testing.assert_allclose(interp[:, n-1], interp[np.arange(len(last)), last])
            # Archived 30 m aggregates are float32. Interpolating after
            # rounding can shift daily NDVI by one float32 unit.
            vi, days, support = interpolate(acq, v['sampled'].reshape(-1, len(acq)).T,
                                            n, len(v['dates']))
            np.testing.assert_allclose(cube(vi), v['vi'], rtol=0, atol=np.finfo('f4').eps)
            np.testing.assert_array_equal(cube(days), v['nearest_days'])
            np.testing.assert_array_equal(cube(support), v['support'])
            with rasterio.open(path/'daily_1km.tif') as src:
                np.testing.assert_allclose(src.xy(0, 0, offset='ul'), corner(*rc), atol=.01, rtol=0)
                band = pd.DatetimeIndex(src.descriptions).get_indexer(q.date)
                assert (band >= 0).all()
                a = src.read().astype(float)
                np.testing.assert_allclose(a[band, q.i, q.j], q.fine, atol=1e-7)
                np.testing.assert_allclose(np.nanmean(a, axis=(1, 2)), d['coarse'], atol=1e-4, rtol=0)
                age = v['nearest_days'][:, :, n:].transpose(2, 0, 1)
                profile = src.profile.copy()
                profile.update(dtype='int16', nodata=-1, predictor=2)
                with rasterio.open(path/'nearest_HLS_days.tif', 'w', **profile) as out:
                    out.write(age)
                    out.descriptions = src.descriptions
                    out.update_tags(units='days', meaning='distance to nearest accepted HLS NDVI')
                with rasterio.open(path/'nearest_HLS_days.tif') as chk:
                    assert np.array_equal(chk.read(), age) and chk.descriptions == src.descriptions
            par = d['par']
            gain = par['L'] * sum(par['alpha']**j for j in range(par['k']))
            summary.append(dict(network=area, parent=path.name,
                stations=q.station.nunique(), distinct_1km=q[['i', 'j']].drop_duplicates().shape[0],
                first_match=q.date.min().date(), last_match=q.date.max().date(),
                max_age_at_matches=int(q.nearest_days.max()),
                pixels_with_age_gt_60d=(age.max(axis=0) > 60).sum(), full_window_gain=gain))
            for label, pairs in [('all', q), ('SMAP', q[q.flag == 1]), ('PGMN', q[q.flag == 2])]:
                for key, h in pairs.groupby('station'):
                    if len(h) < 30:
                        continue
                    delta = (h.fine-h.coarse).to_numpy()
                    residual = (h.observed-h.coarse).to_numpy()
                    var = delta.var()
                    twice_cov = 2*np.mean((delta-delta.mean())*(residual-residual.mean()))
                    diff = np.var(h.fine-h.observed) - np.var(h.coarse-h.observed)
                    np.testing.assert_allclose(diff, var-twice_cov, atol=1e-12, rtol=0)
                    rows.append(dict(network=area, subset=label, station=key, n=len(h),
                                     adjustment_variance=var, twice_covariance=twice_cov,
                                     delta_ubmse=diff))
    components = pd.DataFrame(rows)
    components.to_csv(base/'decomposition_private.csv', index=False)
    g = components.groupby(['network', 'subset'])
    table = g[['adjustment_variance', 'twice_covariance', 'delta_ubmse']].mean()
    table['stations'] = g.size()
    table['pairs'] = g.n.sum()
    table['ubrmse_increased'] = g.delta_ubmse.apply(lambda a: int((a > 0).sum()))
    scores = pd.read_csv(OUT/'temporal.csv').query("subset in ['all','SMAP','PGMN'] and method == 'fine'")
    for row in scores.itertuples():
        x = table.loc[(row.network, row.subset)]
        assert row.pairs == x.pairs and row.stations == x.stations
        assert row.better_ubrmse == (components.query('network == @row.network and subset == @row.subset').delta_ubmse < 0).sum()
    table.to_csv(OUT/'decomposition.csv', float_format='%.10g')
    pd.DataFrame(summary).to_csv(OUT/'support.csv', index=False, float_format='%.9g')
    pd.concat(inventory).to_csv(OUT/'hls_scenes.csv', index=False)
    print(pd.DataFrame(summary).to_string(index=False))
    print(table.to_string())
    all_pairs = components[components.subset == 'all']
    print('Checked', len(all_pairs), 'stations,', all_pairs.n.sum(), 'pairs,',
          sum(len(x) for x in inventory), 'HLS scenes')


if __name__ == '__main__':
    audit(Path(sys.argv[1]))
