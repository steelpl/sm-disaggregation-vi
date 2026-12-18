"""Compare co-registered nominal 1 km maps from two independent reads of a VV asset."""
from inventory import Path,np,pd,OUT
from catalog import select
from radar import warp,getrange
import sys


def main(base):
    table=pd.read_csv(base/'support_private.csv')
    out=[]
    for row in table[table.role!='excluded'].itertuples():
        cell=row.cell
        obs=select(base,cell)
        scene=next(i for i in obs if i['when'].startswith(str(row.year)+'-07'))
        u=scene['href']
        data=getrange(u,0,8388607)
        a=warp(data,cell,4)
        try:
            b=warp(data,cell,3)
        except Exception:
            b=warp(data+getrange(u,len(data),12582911),cell,3)
        with np.load(base/'vv'/(scene['id']+'.npz')) as z:
            np.testing.assert_allclose(a,z['vv'][z['cells']==cell][0],atol=1.e-7)
        valid=np.isfinite(a+b)&(a>0)&(b>0)
        x,y=np.log(a[valid]),np.log(b[valid])
        out.append(dict(network=row.network,cell=cell,pixels=len(x),r=np.corrcoef(x,y)[0,1],
                        log_rmse=np.sqrt(((x-y)**2).mean()),mean_log_difference=(x-y).mean()))
        print(cell,len(x),out[-1]['r'],flush=True)
    pd.DataFrame(out).to_csv(base/'quality_private.csv',index=False)


if __name__=='__main__':main(Path(sys.argv[1]))
