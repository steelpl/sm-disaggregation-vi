"""Validate the matched TxSON records and a time-stratified MRMS source sample."""
from concurrent.futures import ThreadPoolExecutor
import os
from balance import HERE, DATES, Path, sys, pd, np, save

sys.path.insert(0, str(HERE.parent/'fine_recovery'))
from mrms import one, PRODUCT


def check_gauges(base):
    inv = pd.read_csv(base.parent/'pilot_1km'/'TxSON'/'inventory_private.csv',
                      dtype={'station':str}).set_index('station')
    files = {p.name:p for p in (Path(os.environ['ISMN_ROOT'])/'TxSON').glob('*/*_sm_*_0.050000_*.stm')}
    with np.load(base.parent/'texas_drydown'/'series_private.npz') as a:
        obs, sec, stations = a['y'], a['sec'], a['site']
        assert len(stations) == len(inv) and len(set(stations)) == len(stations)
        np.testing.assert_array_equal(a['pixel'], (inv.i*36+inv.j).loc[stations])
    date_index = {d.strftime('%Y/%m/%d').encode():n for n,d in enumerate(DATES)}

    def read(site):
        v = np.full((len(DATES), 3), np.nan)
        with files[inv.loc[site, 'file']].open('rb') as handle:
            for line in handle:
                if line[:10] not in date_index or line[11:16] not in [b'12:00', b'13:00', b'14:00']:
                    continue
                tokens = line.split()
                if tokens[13] == b'G' and 0 <= float(tokens[12]) <= 1:
                    assert float(tokens[10]) == float(tokens[11]) == .05
                    i, j = date_index[tokens[0]], int(tokens[1][:2])-12
                    assert np.isnan(v[i, j])
                    v[i, j] = float(tokens[12])
        return np.where(sec == 43200, v[:, 0], v[:, 1:].mean(1))

    with ThreadPoolExecutor(5) as pool:
        reference = np.array(list(pool.map(read, stations))).T
    np.testing.assert_allclose(obs, reference, rtol=0, atol=1.e-12)
    return dict(files=len(inv), warmup_matches=int(np.isfinite(reference[:365]).sum()),
                matches=int(np.isfinite(reference[365:]).sum()),
                max_observation_error=np.nanmax(abs(obs-reference)))


def check_radar(base, hour):
    with np.load(base/f'fields{hour:02}_private.npz') as a:
        rain, rebuilt = a['rain'], a['rebuilt']
    # Sample month starts, both endpoints, reconstructed dates and the ten
    # most spatially variable storms, selected using rainfall alone.
    pick = set(np.flatnonzero(DATES.is_month_start | rebuilt)) | {0, len(rain)-1}
    pick.update(np.argsort(rain.std(1))[-10:])
    root = base.parent

    def check(j):
        end = DATES[j]+pd.Timedelta(hours=hour)
        folder = root/('texas_drydown' if hour and end < pd.Timestamp('2021-12-01') else 'fine_recovery')/'mrms'
        intervals = [12, 6, 3, 1, 1, 1] if rebuilt[j] else [24]
        x = np.zeros((36,36))
        start = end-pd.Timedelta(days=1)
        for length in intervals:
            start += pd.Timedelta(hours=length)
            product = PRODUCT.replace('24H', f'{length:02d}H')
            path = folder/f'MRMS_{product}_{start:%Y%m%d-%H}0000.grib2.gz'
            assert path.is_file()
            x += one(start, folder, hours=length)
        assert start == end
        diff = np.max(abs(x.astype('f4').ravel()-rain[j]))
        assert diff < 1.e-5
        return diff, len(intervals)

    # Reproject one GRIB at a time using the original explicit affine transforms.
    checks = [check(j) for j in sorted(pick)]
    return dict(utc=hour, rain_dates=len(pick), gribs=sum(q[1] for q in checks),
                max_rain_error_mm=max(q[0] for q in checks))


def main(base):
    gauge = check_gauges(base)
    print(gauge, flush=True)
    rows = [dict(**gauge, **check_radar(base, h)) for h in (11, 0)]
    save('sources', rows)
    print(rows)


if __name__ == '__main__':
    main(Path(sys.argv[1]))