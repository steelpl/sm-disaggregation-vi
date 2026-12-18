"""Filter by availability only. Use the same private grid readers as brf36."""
import sys
from concurrent.futures import ThreadPoolExecutor
from inventory import Path,HERE,np,pd
sys.path.insert(0,str(HERE.parent/'brf36'))
from grids import collect
from stations import cache,DAYS


def screen(base,ism,prod):
    d=pd.read_csv(base/'inventory_private.csv',dtype={'station':str})
    d=d[d.bottom.between(.049,.051)&(d.top<=.051)&(d.lat.abs()<60)]
    donor=(d.network=='TxSON')&(d.cell==101218)&(d.end>='2022/')&(d.start<'2023/')
    d=d[(d.end>='2024/')&(d.start<'2024/')|donor]
    d=d[d.groupby(['network','cell']).pixel.transform('nunique')>=4]
    print(d.groupby(['network','cell']).pixel.nunique().to_string(),flush=True)
    subset=base/'subset'
    subset.mkdir(exist_ok=True)
    d.to_csv(subset/'inventory_private.csv',index=False)
    with ThreadPoolExecutor(2) as pool:
        s=pool.submit(cache,ism,subset)
        collect(subset,prod)
        s.result()


if __name__=='__main__':
    screen(*map(Path,sys.argv[1:4]))
