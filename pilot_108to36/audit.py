"""Verify the blind predictions, independent scores and remote GeoTIFF products."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin
from scipy.io import loadmat

from acquire import BLOCKS, scenes
from inputs import DX, corner
from recover import inputs, native_training, spatial_predictions, project, METHODS
from score import read
from targets import RESULTS, DAYS, SPLIT


def export(folder, key, array, name, unit='m3/m3'):
    n = 1 if array.shape[1] == 1 else 3
    file = folder / (key + '.tif')
    dates = list(DAYS[SPLIT:].strftime('%Y-%m-%d'))
    assert array.shape == (len(dates), n*n)
    pages = array.reshape(-1, n, n).astype('u1' if unit == 'flag' else 'f4')
    x0, y0 = corner(*BLOCKS[name])
    transform = from_origin(x0, y0, DX*3/n, DX*3/n)
    with rasterio.open(file, 'w', driver='GTiff', count=len(dates), dtype=pages.dtype,
                       width=n, height=n, transform=transform, crs='EPSG:6933') as out:
        out.write(pages)
        out.descriptions = tuple(dates)
        if unit == 'flag':
            out.update_tags(codes='1=SMAP_AM,2=PGMN')
        out.update_tags(units=unit, block=name, variable=key)
    with rasterio.open(file) as src:
        assert src.transform.almost_equals(transform) and src.crs.to_epsg() == 6933
        assert list(src.descriptions) == dates
        np.testing.assert_array_equal(src.read(), pages)


def audit(base):
    records = read(base)
    data = {b: inputs(base/b) for b in BLOCKS}
    training = {b: native_training(base/b) for b in BLOCKS}
    table = pd.read_csv(RESULTS/'scores.csv')
    support = pd.read_csv(RESULTS/'support.csv')
    ci = pd.read_csv(RESULTS/'uncertainty.csv')
    sel = pd.read_csv(RESULTS/'acquisitions.csv')
    assert sorted(sel.scene) == sorted(s['scene'] for s in scenes(base))
    assert not sel.duplicated('scene').any()
    for name, r in records.items():
        print('checking', name, flush=True)
        folder = base / name
        # Remove *all* calibration SM labels of the target. Alter every donor's
        # 2024 optical series. Neither perturbation may change a blind estimate.
        blind = {b: v for b, v in training.items() if b != name}
        altered = {b: {**d, 'vi':d['vi'].copy()} for b,d in data.items()}
        for b in altered:
            if b != name:
                altered[b]['vi'][SPLIT:] = np.nan
        replay, _ = spatial_predictions(name, altered, blind)
        for m, x in replay.items():
            d = data[name]
            np.testing.assert_allclose(project(x,d['parent'][SPLIT:],d['phi']), r['maps'][m],
                                       atol=1.e-12,rtol=0)
        hls = np.load(folder/'hls_1km.npz')
        land = hls['support'][0] >= 4
        assert np.array_equal(np.isfinite(hls['vi']).all(0), land)
        # Rebuild all nine time series by an independent reshape and reduction.
        v = np.nanmean(hls['vi'].astype(float).reshape(len(DAYS),3,36,3,36), axis=(2,4))
        np.testing.assert_allclose(v.reshape(len(DAYS),9), data[name]['vi'], atol=5.e-8,rtol=0)
        hls.close()
        with np.load(folder/'reference.npz') as f:
            flags = f['flag'][SPLIT:]
        root = folder/'maps'
        root.mkdir(exist_ok=True)
        export(root, 'parent_108km', data[name]['parent'][SPLIT:, None], name)
        export(root, 'reference_36km', r['truth'], name)
        export(root, 'source_36km', flags, name, unit='flag')
        for m in METHODS:
            export(root, m+'_36km', r['maps'][m], name)
        use = r['use']['native']
        n = support[(support.block==name) & (support.year==2024)].all_native.iloc[0]
        assert int(n) == int(use.sum())
        for m in METHODS:
            a = r['maps'][m][use]
            y = r['truth'][use]
            e = (a-a.mean(1)[:,None]) - (y-y.mean(1)[:,None])
            row = table[(table.subset=='native') & (table.group==name) & (table.method==m)].iloc[0]
            rmse = np.linalg.norm(e)/np.sqrt(e.size)
            assert abs(rmse-row.spatial_rmse) < 1.e-9
            assert abs(np.median(e.std(0))-row.median_ubrmse) < 1.e-9
    for m in METHODS:
        sub = table[(table.subset=='native') & (table.method==m)]
        total = sub[sub.group=='ALL'].iloc[0]
        blocks = sub[sub.group.isin(BLOCKS)]
        assert abs(np.sqrt((blocks.spatial_rmse**2).mean())-total.spatial_rmse) < 1.e-9
        cirow = ci[(ci.group=='ALL') & (ci.method==m)].iloc[0]
        assert abs(total.skill-cirow.skill) < 1.e-8
        u = table[(table.subset=='native') & (table.method=='uniform') & (table.group=='ALL')].iloc[0]
        assert abs((total.median_ubrmse-u.median_ubrmse)-cirow.delta_median_ub) < 1.e-9
    previous = base.parent/'pilot_1km'/'REMEDHUS'/'r069c468'/'vi.mat'
    if previous.exists():
        old = loadmat(previous, variable_names=['vi'])['vi']
        delta = np.max(abs(data['ES_W']['vi'][:,8]-np.nanmean(old.astype(float), (0,1))))
        print('Prior Spain cell NDVI max difference',delta)
        assert delta < 1.e-6
    print('PASS: independent contrasts, blind replay, dates, HLS and GeoTIFF round trips.')


if __name__ == '__main__':
    audit(Path(sys.argv[1]))
