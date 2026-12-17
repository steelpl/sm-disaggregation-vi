"""Stage 1. Compare amounts and mean-removed rain patterns with MRMS."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from tx_inputs import load_rain, EVAL, RAIN_DATES, OUT
from metrics_tx import corr, gain, parts

CANDIDATES=['P0','P1','P3','MRMS9','MSWEP_center']


def amounts(f,sub,days):
    y=f['P2'][days]
    obs=y.mean(1)
    rows=[]
    for k,x0 in f.items():
        x=x0[days]
        m=x.mean(1)
        wet=obs>=1
        hit=(m>=1)&wet
        rows.append(dict(subset=sub,method=k,days=len(obs),mean_mm=m.mean(),total_mm=m.sum(),
            mean_bias_mm=(m-obs).mean(),mean_rmse_mm=np.sqrt(np.mean((m-obs)**2)),
            mean_r=corr(m,obs),pixel_rmse_mm=np.sqrt(np.mean((x-y)**2)),pixel_r=corr(x,y),
            wet_observed=wet.sum(),wet_predicted=(m>=1).sum(),hits=hit.sum(),
            csi=hit.sum()/np.sum(wet | (m>=1))))
    return rows


def rolling(x,idx,n):
    s=np.vstack([np.zeros(x.shape[1]),x.cumsum(axis=0)])
    return (s[idx+1]-s[idx+1-n]).clip(min=0)


def check_date(all_rain):
    rows=[]
    for y in [2021,2022]:
        # Compare shifts only as diagnostics. Different offsets have the same support.
        ii=np.where(RAIN_DATES.year==y)[0][1:-1]
        r=all_rain['P2'][ii]
        for lag in [-1,0,1]:
            z=all_rain['P1'][ii+lag]
            rows.append(dict(year=y,label_offset_days=lag,days=len(ii),
                   mean_r=corr(z.mean(1),r.mean(1)),pixel_r=corr(z,r),
                   mean_rmse_mm=np.sqrt(np.mean((z.mean(1)-r.mean(1))**2))))
    pd.DataFrame(rows).to_csv(OUT/'rain_clock.csv',index=False,float_format='%.10g')


def evaluate(base):
    all_rain=load_rain(base)
    check_date(all_rain)
    ix=RAIN_DATES.get_indexer(EVAL)
    assert np.min(ix)>30 and np.all(np.diff(ix)==1)
    fields={k:a[ix] for k,a in all_rain.items()}
    wet=fields['P2'].max(1)>=5
    subsets={'all':np.arange(len(ix)),'wet':np.flatnonzero(wet),'other':np.flatnonzero(~wet)}
    rows=[]
    for name,idx in subsets.items():
        rows+=amounts(fields,name,idx)
    amounts_df=pd.DataFrame(rows)
    amounts_df.to_csv(OUT/'rain_totals.csv',index=False,float_format='%.10g')
    print(amounts_df[amounts_df.subset=='all'].round(4).to_string(index=False))
    scores,paired,losses=[],[],[]
    for period in (1,3,7):
        acc={k:rolling(x,ix,period) for k,x in all_rain.items()}
        decomposition={k:parts(x) for k,x in acc.items()}
        for scale,y in decomposition['P2'].items():
            error={'flat':np.mean(y*y,axis=1)}
            for k in CANDIDATES:
                x=decomposition[k][scale]
                e=error[k]=np.mean((x-y)**2,axis=1)
                for name,days in subsets.items():
                    a,b=x[days],y[days]
                    mae=np.abs(a-b).mean()
                    rms_x=np.sqrt(np.mean(a*a))
                    rms_y=np.sqrt(np.mean(b*b))
                    rho=corr(a,b)
                    nx=np.sqrt(np.mean(a*a,axis=1))
                    ny=np.sqrt(np.mean(b*b,axis=1))
                    use=(nx>1.e-9)&(ny>1.e-9)
                    rs=(a[use]*b[use]).mean(1)/(nx[use]*ny[use])
                    stats=gain(e[days],error['flat'][days],days)
                    if np.isfinite(rho):
                        np.testing.assert_allclose(stats['skill'],2*rho*rms_x/rms_y-(rms_x/rms_y)**2,atol=1.e-9)
                    scores.append(dict(accum_days=period,scale=scale,subset=name,method=k,days=len(days),
                             rmse_mm=np.sqrt(e[days].mean()),mae_mm=mae,reference_rms_mm=rms_y,
                             predicted_rms_mm=rms_x,rms_ratio=rms_x/rms_y,r=rho,n_daily_r=use.sum(),
                             median_daily_r=np.median(rs) if len(rs) else np.nan,**stats))
            if scale=='within9':
                for k in ('P3','MRMS9'):
                    np.testing.assert_allclose(error[k],error['flat'],atol=1.e-10,rtol=0)
            if scale=='between9':
                np.testing.assert_allclose(error['P3'],error['P1'],atol=1.e-10,rtol=0)
            for k,ref in [('P1','P3'),('P1','P0'),('P3','P0'),('P1','MSWEP_center')]:
                for name,days in subsets.items():
                    paired.append(dict(accum_days=period,scale=scale,subset=name,method=k,reference=ref,
                         days=len(days),**gain(error[k][days],error[ref][days],days)))
            losses.append(pd.DataFrame(dict(date=EVAL,scale=scale,accum_days=period,wet=wet,**error)))
    z=pd.DataFrame(scores)
    z.to_csv(OUT/'rain_spatial.csv',index=False,float_format='%.10g')
    pd.DataFrame(paired).to_csv(OUT/'rain_paired.csv',index=False,float_format='%.10g')
    pd.concat(losses).to_csv(base/'rain_losses.csv.gz',index=False)
    print(z[(z.subset=='all')&(z.accum_days==1)][['scale','method','rms_ratio','r','rmse_mm',
             'skill','lo','hi']].round(5).to_string(index=False))
    print('Stage 1 complete')


if __name__=='__main__':
    evaluate(Path(sys.argv[1]))
