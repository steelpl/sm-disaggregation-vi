"""Out-of-network predictions. The prediction function has no test ground columns."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from brf import brf,donors,distances

KEYS=['network','cell','t']
MODELS=['raw','curve','qm','brf','reverse','pooled','rate_only','initial_only','retain_noise','WBM','anchor']
H=5


def cols(prefix):
    return [prefix+str(i) for i in range(H)]


def panel(z,clock='previous',warm=True):
    d=z[z.clock==clock]
    if warm:d=d[d.warm]
    train=d[(d.year<=2022)&d.mok&d.gok&(d.ntrain>=90)].copy()
    # Every test feature is either a location, time, flag or product measurement.
    keep=KEYS+['year','month','span','native','flag0','lat','lon','offset','mu','pmean',
                'm0','mk','mf','mr2','mok','mbound']+cols('m')[1:]+cols('s')+cols('w')
    test=d[d.year>=2023][keep].copy()
    assert not test.duplicated(KEYS).any()
    return train,test


def eligible(train,network,excluded):
    left=train[(train.network!=network)&~train.cell.isin(excluded)].copy()
    # Only one network can represent a donor cell. Prefer greater calibration coverage.
    site=left.sort_values(['cell','ntrain','network'],ascending=[True,False,True]).drop_duplicates('cell')
    left=left.merge(site[['cell','network']],on=['cell','network'],validate='many_to_one')
    assert not left.duplicated(['cell','t']).any()
    assert not left.cell.isin(excluded).any()
    assert (left.year<=2022).all()
    return left,site.set_index('cell').sort_index()


def fit_net(train,test,network):
    block=test[test.network==network].copy()
    left,meta=eligible(train,network,block.cell.unique())
    reports=[]
    for key in ['brf','qm','reverse','pooled']:
        block[key+'_k']=np.nan
        block[key+'_theta']=np.nan
    for cell,d in block[block.mok].groupby('cell'):
        site=d.iloc[0]
        ids,sign=donors(meta,site)
        all_ids,_=donors(meta,site,pooled=True)
        s=left[left.cell.isin(ids)]
        wide=left[left.cell.isin(all_ids)]
        assert s.network.ne(network).all()
        km=distances(site.lat,site.lon,meta.loc[ids])
        assert km.min()>=108 and len(s)>=30
        def run(u,rev=False):
            return brf(u[['mk','m0']].values,u[['gk','g0']].values,d[['mk','m0']].values,rev)
        joint,qm,audit=run(s)
        rev,_,_=run(s,True)
        pooled,_,_=run(wide)
        for name,v in [('brf',joint),('qm',qm),('reverse',rev),('pooled',pooled)]:
            block.loc[d.index,[name+'_k',name+'_theta']]=v
        reports.append(dict(network=network,cell=cell,distance=km.min(),donor_grids=len(ids),
            donor_events=len(s),donor_nets=s.network.nunique(),available_grids=len(all_ids),
            bias_sign=sign,**audit))
    return block,pd.DataFrame(reports)


def reconstruct(frame):
    raw=frame[cols('m')].to_numpy()
    w=frame[cols('w')].to_numpy()
    active=frame.mok.to_numpy(bool)
    out={'raw':raw,'WBM':w,'anchor':raw[:,0:1]+w-w[:,0:1]}
    def curve(k,initial):
        # Equal shift in initial wetness and asymptote preserves the original amplitude.
        delta=(frame.m0-frame.mf).to_numpy()[:,None]
        p=np.asarray(initial)[:,None]+delta*np.expm1(-np.asarray(k)[:,None]*np.arange(H))
        return np.where(active[:,None],p,raw)
    out['curve']=curve(frame.mk,frame.m0)
    for name in ['qm','brf','reverse','pooled']:
        out[name]=curve(frame[name+'_k'],frame[name+'_theta'])
    out['rate_only']=curve(frame.brf_k,frame.m0)
    out['initial_only']=curve(frame.mk,frame.brf_theta)
    out['retain_noise']=raw+(out['brf']-out['curve'])
    for key in MODELS:
        y=out[key]
        assert np.isfinite(y).all(),key
        if key not in ['WBM','anchor']:np.testing.assert_array_equal(y[~active],raw[~active])
        # Keep daily water contents physically nonnegative, including the WBM control.
        frame[cols(key+'_')]=np.maximum(y,0.)
        frame[key+'_clipped']=(y<0.).any(1)
    return frame


def forecast(train,test,quiet=False):
    frames=[]
    check=[]
    for key in sorted(test.network.unique()):
        pred,audit=fit_net(train,test,key)
        frames.append(pred)
        if len(audit):check.append(audit)
        if not quiet:print('Predicted',key,len(pred),'windows',len(audit),'active cells',flush=True)
    return reconstruct(pd.concat(frames).sort_index()),pd.concat(check,ignore_index=True)


def main(base):
    d=pd.read_csv(base/'events_private.csv.gz')
    for name,clock,warm in [('primary','previous',True),('production','production',True),
                             ('all_months','previous',False)]:
        tr,te=panel(d,clock,warm)
        print(name,len(tr),'training fits',len(te),'test windows',flush=True)
        pred,checks=forecast(tr,te)
        pred.to_csv(base/(name+'_pred_private.csv.gz'),index=False)
        checks.to_csv(base/(name+'_audit_private.csv'),index=False)


if __name__=='__main__':
    main(Path(sys.argv[1]))
