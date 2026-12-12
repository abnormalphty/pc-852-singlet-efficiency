#!/usr/bin/env python3
"""Sample the actual all-direction response functions with no postselection.

Requires NumPy and the included floating-point demo-data.json. The proof
uses neither. The physical +, -, miss outcomes are stored as +1, -1, 0.
"""
import argparse
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import region

def cache():
    data=json.loads((ROOT/'demo-data.json').read_text())
    for name in ('example','three','lower','joint'):
        src=(ROOT/'certificates'/(name+'.json')).read_bytes()
        if hashlib.sha256(src).hexdigest()!=data[name]['sha256']:
            raise ValueError('stale cache, rerun prepare_demo.py')
    return data

def plan(data,model,eff=None):
    """Return a,b and a list of probability, response pair, role order."""
    rows=[]
    def add(prob,part,exchange=False):
        if prob < -2e-13:raise ArithmeticError('negative mass')
        if prob>0:rows.append((prob,part,exchange))
    def include(name,weight,swap):
        for part in data[name]['parts']:
            add(weight*part['cap']*(1-swap),part)
            add(weight*part['cap']*swap,part,True)
    if eff is None:
        if model=='equal':
            j=data['joint']
            a=b=2/(j['U']+j['V'])
            include('joint',a*b,.5)
        elif model=='three-equal':
            a=b=.75
            include('three',a*b,.5)
        else:
            name=model if model in ('example','three') else 'lower'
            a,b=1/data[name]['V'],1.
            include(name,a,0.)
    else:
        a0,b0=map(F,eff)
        status=region.classify(a0,b0)
        if status!='local':
            raise ValueError('requested pair is outside this construction ('+status+')')
        z=float(max(F(0),(1+region.C-1/a0-1/b0)/region.DELTA))
        a,b=float(a0),float(b0)
        j=data['joint']
        lo=1-z+z*j['U']
        hi=(1-z)*data['lower']['V']+z*j['V']
        d=lo+hi
        # Work with probabilities to avoid enormous 1/a at low rates.
        lo,hi,d=(v*a*b for v in (lo,hi,d))
        if hi<=lo:raise ValueError('efficiencies too small for floating point')
        desired=min(a,hi,max(d/2,d-b,lo))
        swap=min(1.,max(0.,(desired-lo)/(hi-lo)))
        include('lower',(1-z)*a*b,swap)
        include('joint',z*a*b,swap)
        add(a-desired,{'kind':'solo_A'})
        add(b-(d-desired),{'kind':'solo_B'})
    add(1-math.fsum(row[0] for row in rows),{'kind':'silence'})
    return a,b,rows

def rotation(rng,n,x,y):
    # A uniform quaternion implements one shared Haar rotation, sampled
    # without using either setting. Rotate each argument separately.
    q=rng.normal(size=(n,4))
    q/=np.linalg.norm(q,axis=1)[:,None]
    u=q[:,1:]
    def apply(v):
        t=2*np.cross(u,v)
        return v+q[:,:1]*t+np.cross(u,t)
    return apply(x),apply(y)

def multiplier(rows,m,t,angle):
    # Associated Legendre recurrence. No evaluation of the ill-conditioned
    # degree-203 power basis in binary64.
    ans=np.zeros_like(t)
    for k,row in enumerate(rows):
        d=k*m
        norm=math.sqrt((1+(d!=0))*(2*d+1)*math.comb(2*d,d)/4**d)
        Y=norm*((1-t)*(1+t))**(.5*d)
        acc=row[0]*Y
        prev=0.
        b=0.
        for ell,w in enumerate(row[1:],d+1):
            a=math.sqrt((ell*ell-d*d)/(4*ell*ell-1))
            new=(t*Y-b*prev)/a
            prev,Y=Y,new
            acc+=w*Y
            b=a
        ans+=acc*np.cos(k*angle)
    return ans

def local(part,v,first):
    """Use only the site's own rotated direction and the shared branch."""
    t=np.clip(v[:,2],-1.,1.)
    kind=part['kind']
    if kind=='wave':
        m=part['m']
        alpha=m*np.arctan2(v[:,1],v[:,0])
        f=t-part['lam']*((1-t)*(1+t))**(.5*m)*np.cos(alpha)
        if first:
            click=np.abs(f)*multiplier(part['S'],m,t,alpha)/part['cap']
        else:
            click=multiplier(part['E'],m,t,alpha)
    elif kind=='reserve':
        f=t
        click=np.abs(t) if first else np.polynomial.legendre.legval(t,part['E'])
    elif kind=='zonal':
        f=t
        click=np.abs(np.polynomial.legendre.legval(t,part['h'])) if first else np.ones_like(t)
    else:raise ValueError(kind)
    if not np.all((click>=-2e-9)&(click<=1+2e-9)):raise ArithmeticError('response outside [0,1]')
    return np.where(f<0,-1,1),np.clip(click,0.,1.)

def sample(rng,law,x,y,N):
    a,b,rows=law
    probs=np.array([p for p,_,_ in rows])
    counts=np.zeros((3,3),dtype=np.int64)
    for number,(_,part,swap) in zip(rng.multinomial(N,probs/probs.sum()),rows):
        for start in range(0,number,12000):
            n=min(number-start,12000)
            sign=2*rng.integers(2,size=n)-1
            if part['kind'] in ('silence','solo_A','solo_B'):
                A=sign*(part['kind']=='solo_A')
                B=-sign*(part['kind']=='solo_B')
            else:
                u,v=rotation(rng,n,x,y)
                g,p=local(part,u,not swap)
                h,q=local(part,v,swap)
                A=sign*g*(rng.random(n)<p)
                B=-sign*h*(rng.random(n)<q)
            i=np.where(A==1,0,np.where(A==-1,1,2))
            j=np.where(B==1,0,np.where(B==-1,1,2))
            counts+=np.bincount(3*i+j,minlength=9).reshape(3,3)
    if int(counts.sum())!=N:raise ArithmeticError('missing trials')
    return counts

def target(a,b,u):
    p=a*b*(1-u)/4
    q=a*b*(1+u)/4
    r=a*(1-b)/2
    s=b*(1-a)/2
    return np.array([[p,q,r],[q,p,r],[s,s,(1-a)*(1-b)]])

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    model=parser.add_mutually_exclusive_group()
    model.add_argument('--model',choices=['example','three','three-equal','one','equal'],default='equal')
    model.add_argument('--eff',nargs=2,metavar=('ALICE','BOB'),help='decimal or fractional efficiencies')
    parser.add_argument('--angle',type=float,default=60.,help='angle in degrees from 0 to 180')
    parser.add_argument('--trials',type=int,default=100000)
    parser.add_argument('--seed',type=int,default=852)
    args=parser.parse_args()
    if args.trials<1 or not 0<=args.angle<=180:parser.error('invalid trial count or angle')
    try:law=plan(cache(),args.model,args.eff)
    except (ValueError,ZeroDivisionError) as e:parser.error(str(e))
    a,b,_=law
    angle=math.radians(args.angle)
    x=np.array([0.,0.,1.])
    y=np.array([math.sin(angle),0.,math.cos(angle)])
    obs=sample(np.random.default_rng(args.seed),law,x,y,args.trials)
    theory=target(a,b,x@y)
    print('Numerical demonstration only. All',args.trials,'trials included. Seed',args.seed)
    print('Alice %.12f, Bob %.12f, angle %.6f degrees'%(a,b,args.angle))
    print('Rows Alice, columns Bob. Order +, -, miss.')
    print('Observed counts\n',obs)
    print('Observed proportions\n',obs/args.trials)
    print('Target probabilities\n',theory)
    print('Maximum absolute frequency error %.6g'%abs(obs/args.trials-theory).max())

if __name__=='__main__':main()
