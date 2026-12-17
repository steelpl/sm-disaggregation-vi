"""Post-hoc signal checks. These calculations never supply model parameters."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from recover import native_training, inputs, contrast
from score import read, correlation
from targets import SPLIT, RESULTS


def corr(x, y):
    return np.corrcoef(x.ravel(), y.ravel())[0, 1]


def diagnostics(base):
    records = read(base)
    rows = []
    for b, r in records.items():
        use = r['use']['native']
        y = contrast(r['truth'][use])
        x = contrast(r['vi'][use])
        h = native_training(base/b)[1].mean(0)
        v = contrast(inputs(base/b)['vi'][:SPLIT]).mean(0)
        ym, xm = y.mean(0), x.mean(0)
        inv = contrast(r['maps']['original'][use])
        out = contrast(r['maps']['spatial'][use])
        # Squared error relative to zero is predicted power minus twice the
        # aligned cross product. Normalise by the power of the true contrast.
        q = np.mean(y*y)
        row = dict(block=b, native_days=len(y), static_share=np.mean(ym**2)/q,
                   repeatability_r=corr(ym, h), prior_vi_r=corr(ym, v),
                   concurrent_mean_vi_r=corr(ym, xm), changing_vi_r=corr(y-ym, x-xm),
                   median_daily_vi_r=np.nanmedian(correlation(x,y,1)),
                   original_static_r=corr(ym, inv.mean(0)), spatial_static_r=corr(ym,out.mean(0)))
        for kind, a in [('original',inv), ('spatial',out)]:
            power = np.mean(a*a)/q
            aligned = 2*np.mean(y*a)/q
            row[kind+'_relative_power'] = power
            row[kind+'_twice_relative_alignment'] = aligned
            row[kind+'_skill'] = aligned-power
            assert abs((aligned-power) - (1-np.mean((y-a)**2)/q)) < 1.e-12
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS/'diagnostics.csv', index=False, float_format='%.9g')
    print(df.round(4).to_string(index=False))


if __name__ == '__main__':
    diagnostics(Path(sys.argv[1]))
