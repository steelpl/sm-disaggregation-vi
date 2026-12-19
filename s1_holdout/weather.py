"""Reuse published NOAA tiles on the research drive and read missing ones from AWS."""
import sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'s1_response'))
import hourly


def main(b):
    sites = pd.read_csv(b/'sites_private.csv').drop_duplicates('cell')
    cells = sites.cell.to_numpy()
    original = hourly.raw

    def source(work,year,key):
        cached = b.parent/'s1_response'/'aorc'/str(year)/key.replace('/','_')
        if cached.is_file():
            return cached.read_bytes()
        return original(work,year,key)

    hourly.raw = source
    grid = hourly.weights(cells)
    print('Parents',len(cells),'weather blocks',len(grid),flush=True)
    for year in [2022,2023,2024,2021]:
        hourly.year_data(b,year,grid,cells,10)


if __name__=='__main__':
    main(Path(sys.argv[1]))
