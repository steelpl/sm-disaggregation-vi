"""One series per nominal kilometre. Availability and quality flags only for selection."""
import sys
from inventory import Path,np,pd,OUT
from screen import DAYS
from windows import station_data
from catalog import TX


def matches(base):
    src=base/'subset'
    s=np.load(src/'sm_private.npz')
    w=np.load(src/'physics_private.npz')
    d=pd.read_csv(src/'inventory_private.csv',dtype={'station':str})
    report=[]
    for (network,cell),g in d.groupby(['network','cell']):
        j=np.where(s['cells']==cell)[0].item()
        yr=2022 if cell==TX else 2024
        use=(DAYS.year==yr)&(DAYS.month>=6)&(DAYS.month<=9)
        flag=s['flag'][:,j]
        native=flag==1
        info=dict(network=network,cell=cell,year=yr,possible=g.pixel.nunique(),
                  available=int(((flag>0)&use).sum()),native=int((native&use).sum()),days=0,active=0,stations=0)
        if np.isfinite(s['sm'][DAYS.year==yr,j]).sum()>=100 and w['seen'][j]>0:
            sec=s['sec'][:,j].astype(float)
            past=sec[native&(DAYS.year<yr)]
            sec[~native]=np.median(past)
            p=np.sort(g.pixel.unique())
            obs=[]; stations=0
            for px in p:
                a=station_data(src,g[g.pixel==px],sec)
                stations+=np.any(np.isfinite(a[:,use]),axis=1).sum()
                n=np.isfinite(a).sum(0)
                obs.append(np.nansum(a,0)/np.where(n>0,n,np.nan))
            y=np.stack(obs).T
            y[flag==0]=np.nan
            info.update(days=int(((np.isfinite(y).sum(1)>=3)&use).sum()),
                        active=int(np.isfinite(y[use]).any(0).sum()),stations=int(stations))
            np.savez_compressed(base/f'obs_{cell}_private.npz',y=y,pix=p,seconds=sec,flag=flag,
                parent=s['sm'][:,j],phi=s['phi'][j],wbm=w['wbm'][1:,j])
        report.append(info)
    a=pd.DataFrame(report)
    a['role']=np.where(a.days<60,'excluded',np.where(a.cell==TX,'donor',
                     np.where(a.network=='REMEDHUS','repeat','external')))
    print(a.to_string(index=False))
    a.to_csv(base/'support_private.csv',index=False)


if __name__=='__main__':
    matches(Path(sys.argv[1]))
