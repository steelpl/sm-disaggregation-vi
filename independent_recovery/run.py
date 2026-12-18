"""Run from a complete private archive or fetch inputs. All site data stay off Git."""
import argparse,subprocess,os,sys
from pathlib import Path

HERE=Path(__file__).resolve().parent
ENV=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONIOENCODING='utf-8')


def main():
    p=argparse.ArgumentParser()
    p.add_argument('archive',type=Path)
    for key in ['ismn','product','resources','mswep']:
        p.add_argument('--'+key,type=Path)
    p.add_argument('--cached',action='store_true',help='Use previously screened observations, radar and forcing')
    opts=p.parse_args()
    base=opts.archive.resolve()
    if base.is_relative_to(HERE.parent):
        p.error('Choose an archive outside the repository.')
    def run(script,*args):
        print('Running',script,flush=True)
        subprocess.run([sys.executable,'-B','-u',str(HERE/(script+'.py')),str(base),*map(str,args)],env=ENV,check=True)
    (HERE/'results').mkdir(exist_ok=True)
    if not opts.cached:
        if not all([opts.ismn,opts.product,opts.resources,opts.mswep]):
            p.error('Supply all four source locations for an uncached run.')
        run('inventory',opts.ismn)
        run('screen',opts.ismn,opts.product)
        run('support')
        run('catalog')
        run('forcing',opts.resources,opts.mswep)
        run('radar')
        run('overview_check')
    for script in ['signal_vv','reconstruct','evaluate','persistence','transfer_bias','drydowns','verify','figure']:
        run(script)


if __name__=='__main__':main()
