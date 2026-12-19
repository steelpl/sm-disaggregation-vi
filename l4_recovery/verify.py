"""Independent checks from archived predictions, no aggregation code imported from the scorer."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent/'results'


def verify(b):
    df = pd.read_csv(b.parent/'independent_recovery'/'support_private.csv')
    ext = df.query("role == 'external'")
    scores = pd.read_csv(OUT/'scores.csv').query("sample == 'external'")
    summary = []
    for stream in ['L4mean','PGMN']:
        rows = scores[scores.stream==stream]
        count = 0
        err,raw,check,clo = [],[],[],[]
        for c in ext.cell:
            p = np.load(b/f'pred_{stream}_{c}.npz')
            ix = p['valid']
            t = np.load(b/f'children_2024_{c}.npy')[31:][ix]
            x = np.stack([p[k][ix] for k in rows.method],axis=2)
            # The sum over all unordered pair errors divided by n^2 equals population variance.
            i,j = np.triu_indices(16,1)
            d = x-t[:,:,None]
            err.append(np.mean(np.sum((d[:,i]-d[:,j])**2,axis=1)/256,axis=0))
            raw.append(np.mean(d*d,axis=(0,1)))
            clo.append(np.abs(x.mean(1)-p['m'][ix,None]).max())
            count += len(t)
            f = np.load(b/f'fine_{stream}_{c}.npz')['field'][ix].reshape(-1,36,36)
            child = np.stack([f[:,9*r:9*r+9,9*s:9*s+9].mean((1,2))
                              for r in range(4) for s in range(4)],axis=1)
            check.append(np.max(np.abs(child-p['split'][ix])))
        a = np.sqrt(np.mean(err,axis=0))
        b1 = np.sqrt(np.mean(raw,axis=0))
        assert count==1097 and len(ext)==9 and max(check)<1e-12 and max(clo)<1e-12
        np.testing.assert_allclose(a,rows.spatial_rmse,atol=1e-10,rtol=0)
        np.testing.assert_allclose(b1,rows.absolute_rmse,atol=1e-10,rtol=0)
        if stream=='L4mean':
            np.testing.assert_allclose(a,b1,atol=1e-12,rtol=0)
        summary.append(dict(stream=stream,models=len(rows),tiles=16*len(ext),days=count,
                         tile_days=16*count,closure=max(clo),nested=max(check),
                         pairwise_vs_reported=abs(a-rows.spatial_rmse).max(),
                         absolute_vs_reported=abs(b1-rows.absolute_rmse).max()))
    # Rebuild the ground support using row and column pairs and plain daily loops.
    support = []
    for stream in ['ISMN','matchedL4']:
        scores1 = scores[scores.stream==stream]
        losses = []
        nobs = 0
        days = 0
        for c in ext.cell:
            p = np.load(b/f'pred_PGMN_{c}.npz')
            obs = np.load(b.parent/'independent_recovery'/f'obs_{c}_private.npz')
            l4 = np.load(b/f'children_2024_{c}.npy')[31:]
            x = np.stack([p[k] if k!='L4' else l4 for k in scores1.method],axis=2)
            rows,cols = np.unravel_index(obs['pix'],(36,36))
            ids = 4*(rows//9)+(cols//9)
            day = []
            for t in np.where(p['valid'])[0]:
                vals = obs['y'][p['ix'][t]]
                kk = np.unique(ids[np.isfinite(vals)])
                if len(kk)<2:
                    continue
                y = np.array([np.nanmean(vals[ids==j]) for j in kk]) if stream=='ISMN' else l4[t,kk]
                day.append(np.var(x[t,kk]-y[:,None],axis=0))
                nobs += len(kk)
                days += 1
            losses.append(np.mean(day,axis=0))
        delta = abs(np.sqrt(np.mean(losses,axis=0))-scores1.spatial_rmse.to_numpy()).max()
        assert days==1083 and nobs==3777 and delta<1e-10
        support.append(dict(stream=stream,days=days,tile_days=nobs,max_rmse_difference=delta))
    pd.DataFrame(support).to_csv(OUT/'ground_checks.csv',index=False,float_format='%.10g')
    assert len(pd.read_csv(OUT/'granules.csv').granule.unique())==612
    assert len(pd.read_csv(OUT/'hls.csv').scene.unique())==140
    assert pd.read_csv(OUT/'coefficients.csv').target_mask_check.all()
    print(pd.DataFrame(summary).to_string(index=False))
    pd.DataFrame(summary).to_csv(OUT/'checks.csv',index=False,float_format='%.10g')


if __name__ == '__main__':
    verify(Path(sys.argv[1]))
