#!/usr/bin/env python3
"""Sufficient tests for two independent observed efficiencies, using rationals.

Usage: python3 -I -B region.py 0.8 0.8
       python3 -I -B region.py --table
Endpoint equality with a Bell bound gives no violation.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse
import json
CAP=json.loads((Path(__file__).resolve().parent/'certificates/lower.json').read_text())
C=F(CAP['zonal_cap'])+sum(F(b['cap']) for b in CAP['branches'])
# Upper enclosures for direct-model parameters. See joint.check.
U=F('1.104882112131230')
D=F('2.599554584481798')
GAMMA=F('0.060869203006633')
DELTA=1+C-D
# Lower enclosures of the positive bilinear coefficients, followed by
# two nonnegative penalties and a local maximum.
TESTS=[
 (F('168329528553869.1355974277529259'),72236607487005,0,59999999999994),
 (F('88400601766.7407181430149639'),20468361072,20545003620,23687403600),
 (F('794628308553488.77358631119866'),192868411610446,192868411610446,201837537501376)
]

def classify(a,b):
    a,b=F(a),F(b)
    if not (0<a<=1 and 0<b<=1 and DELTA>0):raise ValueError('invalid parameters')
    x,y=1/b,1/a
    z=max(F(0),(1+C-x-y)/DELTA)
    possible=(z<=1 and min(x,y)>=1+z*(U-1) and (x-1)*(y-1)>=z*GAMMA)
    bad=any(q*a*b-min(p*a+r*b,p*b+r*a)>L for q,p,r,L in TESTS)
    if possible and bad:raise ArithmeticError('incompatible certificates')
    return 'local' if possible else 'nonlocal' if bad else 'undetermined'

def transition(a,places=6):
    """Largest b certified local and smallest b excluded, on a decimal grid."""
    scale=10**places
    def first(accept):
        l,r=0,scale+1
        while r-l>1:
            m=(l+r)//2
            if accept(classify(a,F(m,scale))):r=m
            else:l=m
        return r
    return F(first(lambda v:v!='local')-1,scale),F(first(lambda v:v=='nonlocal'),scale)

def table():
    print('  fixed a   b local through   b excluded from  (grid step 0.000001)')
    for x in [100,95,90,85,80,75,70,65,60]:
        a=F(x,100)
        L,H=transition(a)
        print('    %4.2f         %8.6f          %8s'%(float(a),float(L),'%.6f'%float(H) if H<=1 else 'none'))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--table',action='store_true')
    parser.add_argument('efficiencies',nargs='*',type=F)
    args=parser.parse_args()
    if args.table:table()
    elif len(args.efficiencies)==2:print(classify(*args.efficiencies))
    else:parser.error('provide two efficiencies or --table')

