"""Direct check of spatial recession rates on matched Texas drydowns."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from assessment import save
from drivers import OUT


def main(base):
    tx=base.parent/'texas_drydown'
    events=pd.read_csv(tx/'events_private.csv.gz').query("year==2022 and case=='primary'")
    y=np.load(tx/'series_private.npz')['y']
    p=dict(np.load(base/'Texas_sample_private.npz'))
    old=np.load(base.parent/'wbm_vi'/'heldout_private.npz')['joint']
    for key in ['full','mean','nearby','no_rate','no_rain','nearby_b','nearby_k']:
        assert p[key].shape[0]==311
    a=np.load(base/'Texas_reference_private.npz')
    np.testing.assert_array_equal(a['pixels'],p['pixels'])
    p['old_joint']=old[:,p['pixels']]
    p['background_rain']=a['background_rain']
    p['rain_update_b']=a['rain_update_b']
    rows=[]
    for (t,pix),g in events.groupby(['event','pixel']):
        pair=y[[t,t+4]][:,g.sid.to_numpy(int)]
        good=np.isfinite(pair).all(0)
        if not good.any():continue
        j=np.flatnonzero(p['pixels']==pix).item()
        i=t-365
        start,end=pair[:,good].mean(1)
        assert start>0 and end>0
        for method in ['full','mean','nearby','old_joint','background_rain','rain_update_b',
                       'no_rate','no_rain','nearby_b','nearby_k']:
            s,e=p[method][[i,i+4],j]
            assert min(s,e)>0
            row=dict(method=method,event=t,pixel=pix,y0=start,drop=start-end,rate=np.log(start/end)/4.,
                     initial=s,decline=s-e,implied=np.log(s/e)/4.)
            if method+'__decay' in p:
                row['k']=p[method+'__decay'][i+1:i+5,j].mean()
                row['bias']=p[method+'__offset'][i,j]
            rows.append(row)
    df=pd.DataFrame(rows)
    output=[]
    for method,d in df.groupby('method'):
        assert len(d)==188 and d.event.nunique()==10
        for col,target in [('initial','y0'),('decline','drop'),('implied','rate'),('k','rate'),('bias','y0')]:
            if d[col].isna().all():continue
            h=d[[col,target]]-d.groupby('event')[[col,target]].transform('mean')
            x,g=h[col],h[target]
            groups=pd.DataFrame(dict(err=(x-g)**2,ref=g*g,prod=x*g,sim=x*x)).groupby(d.event).mean()
            err,ref,prod,sim=groups.mean()
            idx=np.random.default_rng(20261218).integers(len(groups),size=(5000,len(groups)))
            v=1-groups.err.values[idx].sum(1)/groups.ref.values[idx].sum(1)
            lo,hi=np.quantile(v,[.025,.975])
            output.append(dict(method=method,target=target,quantity=col,storms=len(groups),
                 pixels=d.pixel.nunique(),pixel_events=len(d),rmse=np.sqrt(err),ref_rmse=np.sqrt(ref),
                 skill=1-err/ref,lo=lo,hi=hi,r=prod/np.sqrt(sim*ref),rms_ratio=np.sqrt(sim/ref)))
    data=pd.DataFrame(output)
    old=pd.read_csv(OUT.parent.parent/'wbm_vi'/'results'/'storms.csv')
    np.testing.assert_allclose(data.query("method=='old_joint'").skill,old.iloc[[0,2,3]].skill,atol=1.e-9)
    save(data,'storms')
    print(data.query("quantity in ['k','decline']").round(5).to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
