"""From remote archives, rebuild the historical features, predictions and scores."""
import argparse,os,subprocess,sys
from pathlib import Path

HERE=Path(__file__).resolve().parent


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('archive',type=Path)
    speed=parser.add_mutually_exclusive_group()
    speed.add_argument('--cached',action='store_true',help='Use cached land derivatives and monthly NDVI arrays')
    speed.add_argument('--assets',action='store_true',help='Use downloaded assets and completed 30 m aggregation')
    parser.add_argument('--no-figure',action='store_true')
    a=parser.parse_args()
    base=a.archive.resolve()
    if base.is_relative_to(HERE.parent):parser.error('Choose a private archive outside Git')
    base.mkdir(exist_ok=True,parents=True)
    (HERE/'results').mkdir(exist_ok=True)
    def run(script,*args):
        print('Running',script,*args,flush=True)
        subprocess.run([sys.executable,'-B','-u',str(HERE/(script+'.py')),str(base),*args],
           check=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONIOENCODING='utf-8'))
    if not (a.cached or a.assets):
        for step in ['scenes','acquire','land_cache','terrain','optics','supplement']:run(step)
    if not a.cached:run('supplement','--fill')
    for step in ['features','model','score','diagnosis','replicates','verify']:run(step)
    if not a.no_figure:run('figure')


if __name__=='__main__':main()
