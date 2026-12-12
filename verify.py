#!/usr/bin/env python3
"""Verify PC-852 bounds from integer and rational data, offline."""
import json
from pathlib import Path
import os
import subprocess
import tempfile
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from geometry import BLOCKS, N, act, axes, group, require, I
import extended, lower, bernstein, joint, seven, square_one
from fractions import Fraction as F
import argparse
from equal import unpack, finite_model, decode
HERE=Path(__file__).resolve().parent

def load(name):
    return json.loads((HERE/'certificates'/(name+'.json')).read_text(encoding='utf8'))

def classical(data,one,G,compiler=None):
    M,D,u,L,_=unpack(data,G)
    split=[v*33//100 for v in u]
    p=[v for block,v in zip(BLOCKS,one['single']) for _ in block]
    V=one['seeds']
    require(len(p)==N and len(V)==99 and all(len(v)==N for v in V),'seed lengths')
    require(0<one['start']<2**60 and 0<L<2**60,'search floors')
    require(all(any(v) for v in V),'zero column')
    def norm(x):return sum(abs(j) for j in x)
    # Total absolute coefficient sums dominate any partial signed sum.
    # A triangle loss is bounded by twice the first sum.
    for size in (len(G)*sum(norm(v) for v in V)+norm(p),
                 sum(norm(v) for v in M+D)+2*norm(u)):
        require(4*size < 2**63,'signed 64-bit guard')
    inp=G+[[L]]+M+D+[u,split,[one['start'],len(V)],p]+V
    extra=load('extended')
    inp+=extended.inputs(extra,G)
    perfect=load('square_one')
    inp+=square_one.inputs(perfect,G)
    small=load('compact')
    inp+=extended.inputs(small,G,True)
    require(all(type(x) is int for row in inp for x in row),'integer data required')
    stdin=''.join(' '.join(map(str,row))+'\n' for row in inp)
    with tempfile.TemporaryDirectory() as tmp:
        target=str(Path(tmp)/'enumerate')
        subprocess.run([compiler or os.environ.get('CXX','c++'),'-std=c++17','-O3',
                        str(HERE/'enumerate.cpp'),'-o',target],check=True)
        proc=subprocess.run([target],input=stdin,text=True,capture_output=True,check=True)
    print(proc.stdout.rstrip())
    reps,eq,oside,more,sq1,short=[line.split() for line in proc.stdout.splitlines()]
    require(sq1[0]=='perfect_square' and int(sq1[1])==perfect['local'],'square perfect maximum')
    require(reps==['orbits','120714','366333'],'unexpected orbit count')
    require(eq[0]=='equal' and int(eq[1])==L,'equal local maximum')
    require([int(c[3]) for c in (eq,oside,more,sq1,short)]==[60729,23366,501423,1029,181630],
            'initial block pair counts')
    require(oside[0]=='one' and oside[4]=='witness','missing maximizing assignment')
    top=int(oside[1]); a=decode(oside[5])
    value=sum(abs(sum(x*y for x,y in zip(a,act(g,v)))) for g in G for v in V)
    value+=sum(x*abs(y) for x,y in zip(p,a))
    require(value==top and top>one['start'],'local witness check')
    require(top==one['local'],'one-sided local maximum')
    X=axes()
    Q=I(sum(p))
    for v in V:
        vec=[sum(c*x for c,x in zip(v,row)) for row in zip(*X)]
        length=sum(t*t for t in vec).sqrt()
        require(length.lo>0,'one-sided direction undefined')
        Q+=len(G)*length
    eta=top/Q
    print('One-sided quantum slope',Q.bounds(16))
    print('One-sided threshold',eta.bounds(20))
    require(sum(p)==-72236607487005 and top==59999999999994,'one-sided constants')
    require(eta.lo>=F('0.62439563012393312428') and eta.hi<=F('0.62439563012393312429'),
            'one-sided threshold')
    require(Q.lo>=F('96092921066864.1355974277529259') and
            Q.hi<=F('96092921066864.1355974277529260'),'one-sided slope')
    from region import TESTS
    q,pa,pb,bound=TESTS[0]
    require(len(TESTS)==3 and 0<q<=Q.lo-sum(p) and (pa,pb,bound)==(-sum(p),0,top),
            'regional one-perfect Bell constants')
    extended.verify(extra,G,more)
    extended.verify(small,G,short,True)
    square_one.model(perfect,G)
    return eta

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exact-boxes',action='store_true',
                        help='keep all integers in subdivisions using Python')
    parser.add_argument('--direct-products',action='store_true',
                        help='multiply the polynomials first for each harmonic in the joint proof')
    parser.add_argument('--part',default='all',choices=['all','lower','upper','example','joint','one','seven','net','directions','two'])
    parser.add_argument('--jobs',type=int,default=1,
                        help='parallel workers for independent polynomial branches (default 1)')
    args=parser.parse_args()
    if args.jobs<1:parser.error('expected a positive worker count')
    joint.DIRECT_PRODUCTS=args.direct_products
    if args.part in ('all','net'):
        import net_bound
        net_bound.constants()
    if args.part in ('all','two'):
        import two, finite_lp
        two.demo()
        finite_lp.demo()
    if args.part in ('all','seven'):
        seven.one_perfect(load('seven_one'))
        seven.check(load('seven'))
    if args.part in ('all','upper'):
        run_bells()
    if args.part in ('all','directions'):
        import directions, bell_91
        directions.prove()
        bell_91.check()
    if args.part in ('all','lower','example'):
        print('Degree-nine example, exact unscaled Python integers')
        x,y=lower.check(load('example'))
        require(9*x==5 and 7*y==5,'example values')
        print('Three-branch example, exact unscaled Python integers')
        x,y=lower.check(load('three'),jobs=args.jobs)
        require(5*x==3 and 4*y==3,'three-branch values')
    if args.part in ('all','lower','one','joint'):
        with tempfile.TemporaryDirectory() as tmp:
            if not args.exact_boxes:
                target=Path(tmp)/'boxes'
                subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                                str(HERE/'boxes.cpp'),'-o',str(target)],check=True)
                bernstein.BOX_PROGRAM=target
                print('Bernstein mode: downward integer rounding, projective rescaling.')
            else:
                print('Bernstein mode: exact unscaled Python integers.')
            if args.part!='joint':
                a,b=lower.check(load('lower'),jobs=args.jobs)
                import region
                require(region.C*a==1,'one-perfect mass in the regional classifier')
                require(a==F(1000000000000,1622986950963) and
                        a>=F('0.616147899036') and b>F('0.762489496665'),'one-sided lower bound')
            if args.part!='one':
                print('Joint integration order:', 'products first' if joint.DIRECT_PRODUCTS else 'monomials first')
                r=joint.check(load('joint'),regional=True,jobs=args.jobs)
                require(r.lo>=F('0.769362571549'),'equal lower bound')
                if args.part!='joint':
                    delta=1+1/a-2/r
                    require(delta.lo>0,'mixing region')
                    print('Unequal-efficiency mixing delta',delta.bounds(18))
                if args.part=='all':
                    separation(r)
            bernstein.BOX_PROGRAM=None
    print('PASS')

def separation(r):
    # The upper and lower checks have run in this process.
    h=F('0.624395630124')
    converted=2*h/(1+h)
    target=F(7693,10000)
    require(converted<F('0.768772851324')<target<r.lo,'role-exchange gap')
    gap=(1+1/h)*target**2-2*target
    remainder=gap/(1/h-1)
    require(gap>F('0.0010550') and remainder>F('0.0017538'),
            'role-exchange quantitative gap')
    print('Ceiling from one-perfect tables below',converted,I(converted).bounds(18))
    print('At 7693/10000, excess',I(gap).bounds(16),
          'minimum weight outside the class at least',I(remainder).bounds(16))

def run_bells():
    G=group()
    equal=load('equal')
    one=load('one')
    print('Verified the signed group of order',len(G),'on',N,'axes.')
    eta=classical(equal,one,G)
    require(eta.hi<F('0.624395630124'),'one-perfect ceiling')
    t=finite_model(equal,G)
    require(t.lo>=F('0.80210165409796560030') and t.hi<=F('0.80210165409796560031'),
            'square threshold')


if __name__=='__main__': main()
