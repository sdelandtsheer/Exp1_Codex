"""Run from the checkout with the pinned environment."""
import argparse
import os
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'src'))
for var in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[var]='1'

if __name__=='__main__':
    from spaceclones.controller import ORDER, run
    p=argparse.ArgumentParser()
    p.add_argument('--until',choices=ORDER,default='FINALISE')
    p.add_argument('--rebuild',action='store_true')
    args=p.parse_args()
    state=run(until=args.until,refresh=args.rebuild)
    print(state.get('outcome') or state['steps'][args.until])
