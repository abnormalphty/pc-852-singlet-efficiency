#!/usr/bin/env python3
"""Generate and check a 31 by 91 integer Bell test in physical spin labels."""
from fractions import Fraction as F
import argparse
import json
from itertools import combinations
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from directions import BASE, ALL, X, BLOCKS, N, I, act, load, norms, group, require, decode

SCALE=10**12
DEST=BASE/'compact-91.json'
WORD='++--++--0+--++-0+-+0-++-0--++-0'


def scalar(a,b):
    return sum(x*y for x,y in zip(a,b))


def unit(a):
    s=I(sum(x*x for x in a)).sqrt()
    return [(v/s).enclose() for v in a]


def coords(a):
    counters=[round((v.lo+v.hi)*SCALE/2) for v in a]
    e=[x-y for x,y in zip(unit(counters),a)]
    require(sum(max(abs(t.lo),abs(t.hi))**2 for t in e)<F(1,10**20),'ray error')
    return counters


def build():
    data=load('compact')
    G=group()
    sizes=[]
    columns=[]
    for seed,row in enumerate(data['seeds'],1):
        v,d,q=row[:N],row[N:2*N],row[-2]
        distinct={}
        for g in G:
            t=act(g,v)
            s=1 if next(u for u in t if u)>0 else -1
            key=(tuple(s*u for u in t),tuple(d[abs(i)-1] for i in g))
            distinct[key]=distinct.get(key,0)+1
        sizes.append(len(distinct))
        require(sum(distinct.values())==len(G),'orbit weights')
        for (t,c),count in sorted(distinct.items()):
            length,z=norms(t)
            ray=[(u/length).enclose() for u in z]
            # The last 31 are exactly common by the block argument proved
            # for the compact test. Use their Alice rays, with positive orientation.
            number=0
            if seed>2:
                close=[(i,scalar(ray,x)) for i,x in enumerate(X)
                       if max(abs(scalar(ray,x).lo),abs(scalar(ray,x).hi))>=1]
                require(len(close)==1,'identification of common axis')
                i,h=close[0]
                if h.hi<0:
                    t=tuple(-x for x in t)
                else:
                    require(h.lo>0,'axis orientation')
                number=i+1
                ray=X[i]
            else:
                require(all(max(abs(u.lo),abs(u.hi))<1 for u in
                         (scalar(ray,x) for x in X)),'strictly new axis')
            columns.append(dict(axis=coords(ray),shared_with=number,orbit=seed,
                   multiplicity=count,spin=[-count*u for u in t],
                   double_click=[count*u for u in c],single=count*q))
    require(sizes==[30,30,15,10,6] and len(columns)==91,'labels')
    columns.sort(key=lambda c:(c['shared_with'] or 100,c['orbit'],c['axis']))
    require([c['shared_with'] for c in columns[:N]]==list(range(1,N+1)),'common order')
    return dict(convention='Physical spins on both sides. A miss is zero. Normalize every integer axis to unit length.',
                score='Sum spin_i,j E[A_i B_j] + double_click_i,j E[|A_i B_j|] over i,j, then add all single coefficients times click probabilities.',
                indexing='Indices start at 1. Bob columns 1 to 31 use the same axes as Alice. A shared_with value of zero means an additional axis.',
                local=data['local'],alice_axes=list(map(coords,X)),
                alice_single=[v for part,v in zip(BLOCKS,data['single']) for _ in part],
                bob_columns=columns)


def audit(obj):
    L=obj['local']
    p=obj['alice_single']
    cols=obj['bob_columns']
    Xr=[unit(v) for v in obj['alice_axes']]
    Yr=[unit(c['axis']) for c in cols]
    # Nonparallel after rounding, with no numerical tolerance.
    for a,b in combinations([c['axis'] for c in cols],2):
        require(scalar(a,b)**2<scalar(a,a)*scalar(b,b),'different integer rays')
    require([c['axis'] for c in cols[:N]]==obj['alice_axes'],'preserve common rays')
    word=decode(WORD)
    best=scalar(p,map(abs,word))
    score=I(0)
    for c,y in zip(cols,Yr):
        spin=c['spin']
        click=c['double_click']
        best+=max(0,abs(scalar(spin,word))+scalar(click,map(abs,word))+c['single'])
        score+=sum(click)-sum(k*scalar(x,y) for k,x in zip(spin,Xr))
    require(best==L==113968,'saturation after compression')
    eta=F(4,5)
    excess=eta**2*score+eta*(sum(p)+sum(c['single'] for c in cols))-L
    require(excess.lo>F('25.06585679'),'rounded axes test')
    print('31 Alice axes and 91 distinct Bob axes with 31 shared.')
    print('Expanded physical-spin data reproduce the local maximum',best)
    print('Four-fifths excess with normalized integer rays',excess.bounds(11))


def check(write=False):
    data=build()
    if write:
        DEST.write_text(json.dumps(data,indent=2)+'\n')
    stored=json.loads(DEST.read_text())
    require(stored==data,'expanded inequality does not match the orbit seeds')
    audit(stored)
    print('COMPACT DATA PASSED')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true',help='regenerate compact-91.json')
    check(parser.parse_args().write)
