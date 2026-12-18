"""Compare the archived merged series with fixed-footprint TxSON event means."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from events import read, windows, fit, passed, OUT, DATES
from repeat import cor, NBOOT

def summarize(x,y):
    a,b=np.asarray(x),np.asarray(y)
    ok=np.isfinite(a)&np.isfinite(b)
    a,b=a[ok],b[ok]
    if not len(a):return dict(n=0)
    return dict(n=len(a),ref_mean=a.mean(),est_mean=b.mean(),bias=(b-a).mean(),
                mae=np.mean(abs(b-a)),rmse=np.sqrt(np.mean((b-a)**2)),
                r=cor(a,b) if len(a)>=5 else np.nan)


def signals(v):
    k=fit(v)
    return dict(theta0=v[0],loss4=v[0]-v[4],k_raw=k[0],r2=k[2],
                k=k[0] if passed(k) else np.nan,ok=int(passed(k)))


def samples(a,t,end,weighting):
    y=a['y'][t:end+1]
    good=np.isfinite(y).all(0)
    where=a['pixel'][good]
    unique,j=np.unique(where,return_index=True)
    assert len(unique)>=8
    pixels=np.column_stack([y[:,good][:,where==p].mean(1) for p in unique])
    if weighting=='areas':
        tile=a['tile'][good][j]
        pixels=np.column_stack([pixels[:,tile==h].mean(1) for h in np.unique(tile)])
    return pixels.mean(1),len(unique)


def parent(base):
    rows,changes,daily=[],[],[]
    a,rain=read(base)
    for label,weight,clock,shift in [('primary','pixels',11,0),('areas','areas',11,0),
                 ('early_cutoff','pixels',0,0),('delayed','pixels',11,1)]:
        p=rain if clock==11 else read(base,True)[1]
        for idx,t,end in windows(p,shift):
            truth,count=samples(a,t,end,weight)
            z=a['sm'][t:end+1]
            flag=a['flag'][t:end+1]
            info=dict(case=label,event=idx,year=DATES[t].year,month=DATES[t].month,
                      pixels=count,span=end-t,native=(flag==1).sum(),start_flag=flag[0])
            summary={f'{h}_{key}':v for h,x in [('ground',truth),('merged',z)] for key,v in signals(x).items()}
            rows.append(dict(**info,**summary))
            if label!='primary':continue
            for j in range(len(z)):
                daily.append(dict(event=idx,year=DATES[t].year,lag=j,flag=flag[j],ground=truth[j],
                                  merged=z[j],ground_loss=truth[0]-truth[j],merged_loss=z[0]-z[j]))
                if j==0:continue
                changes.append(dict(event=idx,year=DATES[t].year,prev=flag[j-1],now=flag[j],
                            ground=truth[j]-truth[j-1],merged=z[j]-z[j-1]))
    results=pd.DataFrame(rows)
    day=pd.DataFrame(daily)
    step=pd.DataFrame(changes)
    results.to_csv(base/'parents_private.csv',index=False)
    day.to_csv(base/'parent_days_private.csv',index=False)
    step.to_csv(base/'steps_private.csv',index=False)
    z=results[results.case=='primary']
    tables=[]
    for name,x in [('all',z),('2021',z[z.year==2021]),('2022',z[z.year==2022]),
                   ('warm',z[z.month.between(3,10)]),('native_in_window',z[z.native>0]),
                   ('no_native_in_window',z[z.native==0]),('start_native',z[z.start_flag==1]),
                   ('start_filled',z[z.start_flag==2]),
                   *[(l,g) for l,g in results[results.case!='primary'].groupby('case')]]:
        for key in ['theta0','loss4','k','k_raw']:
            tables.append(dict(sample=name,target=key,windows=len(x),ground_pass=x.ground_ok.sum(),
                merged_pass=x.merged_ok.sum(),joint_pass=(x.ground_ok*x.merged_ok).sum(),
                **summarize(x['ground_'+key],x['merged_'+key])))
    for k,c in [('all_days',day),('native',day[day.flag==1]),('filled',day[day.flag==2])]:
        tables.append(dict(sample=k,target='level',windows=c.event.nunique(),**summarize(c.ground,c.merged)))
    df=pd.DataFrame(tables)
    df.to_csv(OUT/'parent_scores.csv',index=False,float_format='%.10g')
    print(df[df['sample'].isin(['all','2022','all_days','native','filled'])].round(5).to_string(index=False))
    groups=[]
    for name,c in [('all',step),('same',step[step.prev==step.now]),('switch',step[step.prev!=step.now]),
                   *[(str(i)+'to'+str(j),c) for (i,j),c in step.groupby(['prev','now'])]]:
        groups.append(dict(pair=name,events=c.event.nunique(),rise_ground=(c.ground>.005).mean(),
                   rise_merged=(c.merged>.005).mean(),**summarize(c.ground,c.merged)))
    tab=pd.DataFrame(groups)
    tab.to_csv(OUT/'steps.csv',index=False,float_format='%.10g')
    print(tab.round(5).to_string(index=False))
    # Within-event contrast in mean absolute daily change error on switching and stable pairs.
    step['err']=abs(step.merged-step.ground)
    step['delta']=step.merged-step.ground
    step['changed']=step.prev!=step.now
    step['direction']=step.prev.astype(str)+'to'+step.now.astype(str)
    vals=[]
    for key,metric,col,left,right in [('switch_minus_same','err','changed',True,False),
            ('native_to_fill_minus_fill_to_native','delta','direction','1to2','2to1')]:
        paired=step.groupby(['event',col])[metric].mean().unstack().dropna(subset=[left,right])
        diff=(paired[left]-paired[right]).values
        rng=np.random.default_rng(20261218)
        lo,hi=np.quantile(rng.choice(diff,size=(NBOOT,len(diff))).mean(1),[.025,.975])
        vals.append(dict(test=key,events=len(diff),difference=diff.mean(),lo=lo,hi=hi,positive=(diff>0).sum()))
    pd.DataFrame(vals).to_csv(OUT/'step_pairs.csv',index=False,float_format='%.10g')
    print(pd.DataFrame(vals).round(5).to_string(index=False))
    print('Median support',z.pixels.median(),z.pixels.min(),z.pixels.max())


if __name__=='__main__':
    parent(Path(sys.argv[1]))
