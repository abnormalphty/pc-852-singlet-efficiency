#!/usr/bin/env python3
"""Send expanded single-label Bob payoffs to the alternate C++ enumerator."""
from pathlib import Path
import json
import os
import subprocess
import tempfile
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from geometry import group, require, N
import square_one

def load(name):
    return json.loads((ROOT/'certificates'/(name+'.json')).read_text())

def marginals(data):
    a,b,c=data['single']
    return [a]*15+[b]*6+[c]*10

def square(data,G):
    M={}
    for a,b,v,d in data['classes']:
        for g in G:
            i,j=g[a-1],g[b-1]
            w=(v if i*j>0 else -v,d)
            for c in [(abs(i),abs(j)),(abs(j),abs(i))]:
                require(M.setdefault(c,w)==w,'square propagation')
    require(len(M)==N*N,'square incomplete')
    # Different split of Bob's single-site terms from the main program.
    for j,b in enumerate(marginals(data),1):
        yield b//3,b-b//3,[M[i,j] for i in range(1,N+1)]

def other(data,G):
    for v in data['seeds']:
        if len(v)==N:v=v+[0]*(N+2)
        require(len(v)==2*N+2,'term length')
        q,o=v[-2:]
        # Apply the inverse action explicitly. The inverses exhaust G.
        for g in G:
            terms=[None]*N
            for j,i in enumerate(g):
                terms[abs(i)-1]=(v[j] if i>0 else -v[j],v[N+j])
            yield o,q-o,terms

def main():
    G=group()
    with tempfile.TemporaryDirectory() as td:
        f=Path(td)/'integer-data'
        with f.open('w') as stream:
            for g in G:print(*g,file=stream)
            for name in ('equal','one','extended','square_one','compact'):
                d=load(name)
                p=marginals(d)
                if name=='square_one':
                    raw=square_one.inputs(d,G)
                    p=raw[-1]
                    labels=[(0,0,[(v,0) for v in col]) for col in zip(*raw[1:-1])]
                else:
                    labels=list((square if name=='equal' else other)(d,G))
                print(d['local'],len(labels),*p,file=stream)
                total=sum(map(abs,p))
                for l,r,terms in labels:
                    s=abs(l)+abs(r)+sum(abs(v)+abs(c) for v,c in terms)
                    if name in ('extended','compact'):require(4*s<2**31,'32-bit field range')
                    total+=s
                    print(l,r,*(x for v,c in terms for x in (c+v,c-v)),file=stream)
                require(4*total<2**63,'64-bit score range')
        prog=str(Path(td)/'recount')
        subprocess.run([os.getenv('CXX','c++'),'-O3','-std=c++17',
                        str(ROOT/'recount.cpp'),'-o',prog],check=True)
        with f.open('r') as stream:
            subprocess.run([prog],stdin=stream,check=True)
if __name__=='__main__':main()
