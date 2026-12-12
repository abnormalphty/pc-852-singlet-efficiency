#!/usr/bin/env python3
"""Regenerate the optional numerical response cache from the exact certificates.

Only for simulate.py. This path is independent of every proof decision.
"""
from pathlib import Path
import sys
import hashlib
import json
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from audit import normal_factors, center
import harmonics as hm
import joint, lower
from geometry import I

def prepare(name):
    raw=(ROOT/'certificates'/(name+'.json')).read_bytes()
    d=json.loads(raw)
    L=d['degree']
    J=d.get('even_degree',0)
    den=d['denominator']
    u=[I(0)]*((L+1)//2)
    v=[I(0)]*(J//2+1)
    first,second,parts=I(0),F(0),[]
    for i,z in enumerate(d['branches']):
        print(name,'branch',i+1,flush=True)
        m,r,lam,poly=lower.decode(z,den,L)
        cap=F(z['cap'])
        if J:
            a,c,_,x,y=joint.read_branch(z,den,L,J,test=False)
        else:
            a,_,_=hm.branch(L,m,r,lam,poly)
            c,x,y=[sum(a)],sum(a),cap
        u=[q+w for q,w in zip(u,a)]
        v=[q+w for q,w in zip(v,c)]
        def rows(poly):
            return [x.tolist() for x in normal_factors(poly,m,den)]
        parts.append(dict(kind='wave',m=m,lam=float(lam),cap=float(cap),
                          S=rows(z['S']),E=rows(z.get('E',[[den]]))))
        first+=x
        second+=y
    if J:
        b=F(d['reserve'])
        # Keep the no-click correction even when too small to be
        # encountered in a typical finite Monte Carlo demonstration.
        E=[0.5]
        for j,t in enumerate(v[1:],1):
            q=sum(hm.primitive([0]+hm.diff_leg(2*j)))
            E.extend([0.,center(-t*(1/(q*2*b)))])
        parts.append(dict(kind='reserve',cap=float(2*b),E=E))
        first+=b
        second+=b
        u[0]+=b/2-sum(v[1:])
    c=F(d['zonal_cap'])
    coeff=[]
    for j,t in enumerate(u):
        m=sum(hm.primitive(hm.diff_leg(2*j+1)))
        coeff.extend([0.,center((int(j==0)-t)*(1/m)/c)])
    parts.append(dict(kind='zonal',cap=float(c),h=coeff))
    first+=1-sum(u)
    second+=c
    return dict(sha256=hashlib.sha256(raw).hexdigest(),
                U=center(first),V=center(second),parts=parts)
if __name__=='__main__':
    names=('example','three','lower','joint')
    dest=ROOT/'demo-data.json'
    if len(sys.argv)>1:
        if not set(sys.argv[1:])<=set(names):raise ValueError('unknown model')
        data=json.loads(dest.read_text())
        data.update((name,prepare(name)) for name in sys.argv[1:])
    else:
        data={name:prepare(name) for name in names}
    data={name:data[name] for name in names}
    dest.write_text(json.dumps(data,allow_nan=False,separators=(',',':'))+'\n')
    print('Wrote',dest.name,'for simulation only.')
