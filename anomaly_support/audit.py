"""Reread original hourly records, then audit centering and partition scores."""
from concurrent.futures import ThreadPoolExecutor
from panel import Path, sys, np, pd, OUT, YEARS
from raw_check import read
from verify import splits


def original_series(base, points):
    files = pd.read_csv(base.parent/'scale_support'/'files_private.csv', dtype={'station': str})
    files = files[files.point.isin(points)]
    with ThreadPoolExecutor(6) as pool:
        data = dict(pool.map(read, files.itertuples()))
    # The selected pairs all use northern summers.
    hourly = pd.DataFrame.from_dict(data, orient='index').loc[files.index]
    assert hourly.shape[1] == 122*len(YEARS)
    hourly.index = pd.MultiIndex.from_frame(files[['point', 'station']])
    values = hourly.groupby(level=[0, 1]).mean().groupby(level=0).mean()
    assert set(points) == set(values.index)
    return values, len(files)


def independent_score(x, n, count):
    # Label the smaller half first for odd sizes. Reverse the right group
    # assignment explicitly. This enumeration differs from panel.cell_groups.
    i, j = splits(n)
    u, v = splits(len(x)-n)
    a, b = x[:n][i].mean(1), x[:n][j].mean(1)
    c, d = x[n:][u].mean(1), x[n:][v].mean(1)
    assert 2*len(a)*len(c) == count

    def agree(p, q):
        tie = (abs(p) <= 1.e-12) | (abs(q) <= 1.e-12)
        same = (~tie) & ((p > 0) == (q > 0))
        return np.count_nonzero(same) + .5*np.count_nonzero(tie)

    day, season, err = 0., 0., 0.
    step = max(1, 5000//len(c))
    for start in range(0, len(a), step):
        sl = slice(start, start+step)
        for l, r in [(c, d), (d, c)]:
            p, q = a[sl, None]-l[None, :], b[sl, None]-r[None, :]
            day += agree(p, q)
            season += agree(p.mean(-1), q.mean(-1))
            err += np.square(p-q).sum()
    obs = count*x.shape[1]
    cell = .5*(agree(a, b)/a.size + agree(c, d)/c.size)
    return np.array([day/obs, season/count, err/obs, cell])


def main(base):
    OUT.mkdir(exist_ok=True)
    scores = pd.read_csv(base/'daily_private.csv')
    files = [base/'series'/f'{t.key}_{t.year}.npz' for t in scores.itertuples()]
    unique = set()
    for f in files:
        with np.load(f) as z:
            unique.update(z['points'])
    values, nfiles = original_series(base, unique)
    nvalid = int(values.notna().sum().sum())
    print('Reparsed files', nfiles, 'locations', len(unique), flush=True)
    max_daily, max_group, nflat, nref = 0., 0., 0, 0
    location_sets = {}
    for t, f in zip(scores.itertuples(), files):
        with np.load(f) as z:
            ids, days, y = z['points'], z['days'], t.year-2015
            v = values.loc[ids].to_numpy().reshape(len(ids), len(YEARS), 122)
            raw = v[:, y, days]
            assert np.isfinite(raw).all() and len(days) == t.days
            has_flat = any(max(r)-min(r) <= 1.e-12 for r in raw)
            assert has_flat == t.flat_test
            nflat += int(has_flat)
            constant = set(ids[np.ptp(raw, axis=1) <= 1.e-12])
            for design, eligible in [('primary', t.nref >= 3), ('all', True)]:
                if eligible:
                    loc, flat = location_sets.setdefault((design, t.km), (set(), set()))
                    loc.update(ids)
                    flat.update(constant)
            means, years = [], []
            for j in range(y):
                present = ~np.isnan(v[:, j])
                idx = np.where(present.sum(0) == len(ids))[0]
                if min(present.sum(1)) >= 60 and len(idx) >= 30:
                    means.append(v[:, j, idx].mean(1))
                    years.append(2015+j)
                    nref += len(idx)
                    assert np.array_equal(idx, np.where(z['reference_mask'][j])[0])
            assert len(years) == t.nref and max(years) < t.year
            np.testing.assert_array_equal(z['reference_years'], years)
            np.testing.assert_allclose(z['reference_by_point'], np.array(means).T, atol=1.e-12, rtol=0)
            mu = np.mean(means, axis=0)[:, None]
            anom = raw-mu
            members = [z[k] for k in ('left_a', 'left_b', 'right_a', 'right_b')]
            assert sorted(np.concatenate(members)) == sorted(ids) and len(set(ids)) == len(ids)
            actual = np.array([anom[np.isin(ids, m)].mean(0) for m in members])
            max_group = max(max_group, np.max(abs(actual-z['group_anomaly'].reshape(4, -1))))
            for source, x in [('raw', raw), ('anom', anom), ('last', raw-means[-1][:, None])]:
                expected = [getattr(t, source+'_'+col) for col in
                            ('space_daily', 'space_summer', 'space_mse', 'cell_daily')]
                got = independent_score(x, t.n1, t.partitions)
                max_daily = max(max_daily, np.max(abs(got-expected)))
    assert max_group < 1.e-12 and max_daily < 1.e-12 and nref == scores.ref_days.sum()
    checks = dict(files=nfiles, locations=len(unique), valid_location_mornings=nvalid,
                  pairs=len(scores), partitions=scores.partitions.sum(), flat_test_pairs=nflat,
                  reference_pair_days=nref, test_pair_days=scores.days.sum(),
                  test_partition_days=(scores.days*scores.partitions).sum(),
                  max_group_error=max_group, max_score_error=max_daily)
    pd.DataFrame([checks]).to_csv(OUT/'audit.csv', index=False, float_format='%.6g')
    support = []
    for (design, km), (loc, flat) in sorted(location_sets.items()):
        v = scores[scores.km == km]
        if design == 'primary':
            v = v[v.nref >= 3]
        support.append(dict(design=design, km=km, pairs=len(v), parents=v.cell.nunique(),
                            networks=v.network.nunique(), locations=len(loc), flat_locations=len(flat),
                            flat_pairs=v.flat_test.sum(), start_year=v.year.min(), end_year=v.year.max(),
                            pair_days=v.days.sum(), ref_pair_days=v.ref_days.sum(),
                            one_prior=(v.nref == 1).sum(), two_prior=(v.nref == 2).sum(),
                            three_plus=(v.nref >= 3).sum(), five_plus=(v.nref >= 5).sum()))
    pd.DataFrame(support).to_csv(OUT/'support.csv', index=False)
    print(checks)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
