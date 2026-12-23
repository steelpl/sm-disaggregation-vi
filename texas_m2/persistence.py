"""Exploratory separation of time-mean and varying errors on identical matches."""
from simulate import Path, sys, np, pd, MAIN, KM, HOURS, OUT, save


def decompose(frame, scale):
    # Use precisely the pixel, tile and day weights of the level score.
    px = frame.groupby(['date','tile','px'])[['observed']+MAIN].mean().reset_index()
    keys = ['date'] if scale=='parent36' else ['date','tile']
    n = px.groupby(keys).px.transform('size')
    px = px[n >= (3 if scale=='parent36' else 2)].copy()
    w = 1/n.loc[px.index]
    w = w/w.groupby(px.date).transform('sum')/px.date.nunique()
    err = px[MAIN].sub(px.observed,axis=0)
    err -= err.groupby([px[k] for k in keys]).transform('mean')
    avg = err.mul(w,axis=0).groupby(px.px).transform('sum').div(
        w.groupby(px.px).transform('sum'), axis=0)
    terms = {}
    for key, v in [('total',err), ('time_mean',avg), ('varying',err-avg)]:
        terms[key] = v.pow(2).mul(w,axis=0).sum()
    np.testing.assert_allclose(terms['time_mean']+terms['varying'],terms['total'],rtol=0,atol=1.e-13)
    return terms


def main(base):
    rows = []
    table = pd.read_csv(OUT/'spatial.csv')
    for h in HOURS:
        g = pd.read_csv(base/f'match_{h:02}_level_private.csv.gz', parse_dates=['date'])
        for subset in ['all','after_fit']:
            sample = g[g.date>='2022-06-01'] if subset=='after_fit' else g
            for scale in ['parent36','within9']:
                a = decompose(sample, scale)
                s = table[(table.utc==h)&(table.metric=='level')&(table.scale==scale)&
                          (table.subset==subset)].set_index('method').loc[MAIN]
                np.testing.assert_allclose(s.rmse**2, a['total'], rtol=0, atol=1.e-12)
                for k in KM:
                    m,z = f'm{k}',f'z{k}'
                    for key, val in a.items():
                        rows.append(dict(utc=h, scale=scale, subset=subset, method=z, reference=m,
                                         component=key, mse=val[z], reference_mse=val[m],
                                         contribution=(val[m]-val[z])/a['total'][m]))
    save('persistence',rows)
    print('Weighted time-mean and varying error terms match the total level scores.')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
