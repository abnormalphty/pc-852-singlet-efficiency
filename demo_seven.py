#!/usr/bin/env python3
"""Numerically reconstruct the two optimal seven-axis local protocols.

Usage
    python3 -I -B demo_seven.py
    python3 -I -B demo_seven.py --model equal --axis 7 --bob 1 -2 3

Needs NumPy and SciPy. This is a separate numerical diagnostic. For a proof
with rational enclosures and exact consistency use verify.py --part seven.
"""
from pathlib import Path
import argparse
import itertools
import json
import math
import numpy as np
from scipy.spatial import ConvexHull

ROOT=Path(__file__).resolve().parent
X=np.array([[0,0,1],[0,1,0],[1,0,0],[1,-1,-1],[1,-1,1],[1,1,-1],[1,1,1]],float)
X[3:]/=math.sqrt(3)
SIGNS=np.array([0,1,-1])
PREMIA=np.array([6232,2520,2392,2028,2236,1169,936,1428,2204,1412,372,632])
GROUP=[np.diag(h)@np.eye(3)[list(p)] for p in itertools.permutations(range(3))
       for h in itertools.product((-1,1),repeat=3)]
def check(ok):
    if not ok:raise ArithmeticError('numerical reconstruction failed')

def unit(v):
    r=np.linalg.norm(v)
    if not 0<r<np.inf:raise ValueError('expected a finite nonzero Bob vector')
    return np.asarray(v)/r

def decode(s):
    return np.array([{'0':0,'+':1,'-':-1}[c] for c in s])

def apply(words,R):
    """Physically rotate the Alice axes, then reindex and orient the words."""
    G=X@R.T@X.T
    j=np.argmax(abs(G),axis=1)
    u=np.empty_like(words)
    u[:,j]=words*np.rint(G[np.arange(7),j]).astype(int)
    flip=u[np.arange(len(u)),np.argmax(abs(u),axis=1)]
    check(np.all(abs(flip)==1))
    return u*flip[:,None],flip

def target(a,b,u):
    return np.array([[a*b*(1-i*j*u)/4 if i*j else
                      a*(1-b)/2 if i else (1-a)*b/2 if j else (1-a)*(1-b)
                      for j in (1,-1,0)] for i in (1,-1,0)])

def prepare(data,equal):
    raw=np.array([decode(s) for s in data['words']])
    orbits=[np.unique(v,axis=0) for v in np.stack([apply(raw,R)[0] for R in GROUP],axis=1)]
    k,l=abs(raw[:,:3]).sum(axis=1),abs(raw[:,3:]).sum(axis=1)
    rt=math.sqrt(3)
    if equal:
        terms=np.asarray(data['seeds'])
        F,D,q=terms[:,:7],terms[:,7:14],terms[:,14]
        dirs=F@X
        strength=np.linalg.norm(dirs,axis=1)+D.sum(axis=1)
        Q=PREMIA@strength
        a=b=(93468+math.sqrt(93468**2+40720*Q))/(2*Q)
        best=np.array([np.maximum(0,abs(s@F.T)+abs(s)@D.T+q).mean(axis=0)
                       for s in orbits])
        M=np.vstack([np.ones(len(raw)),k,l,best.T])
        goal=np.r_[1.,3*a,4*a,a*b*strength+b*q]
        masses=np.linalg.lstsq(M,goal,rcond=None)[0]
    else:
        a=6/(6*math.sqrt(2)+4*rt-6)
        b=1.
        dirs=np.array([[1,0,0],[1,1,0]],float)
        M=np.vstack([k==1,k==2,k==3,l,np.eye(8)[[0,1,4,6]]])
        goal=a*np.array([2*rt-3,3*math.sqrt(2)-2*rt,2-2*math.sqrt(2)+2*rt/3,
                         4.,.08,.28,.44,.26])
        masses=np.linalg.solve(M,goal)
    check(np.max(abs(M@masses-goal))<1e-11 and np.min(masses)>0)
    entries=sorted((tuple(s),m/len(W)) for W,m in zip(orbits,masses) for s in W)
    S=np.array([s for s,p in entries]);p=np.array([p for s,p in entries])
    check(np.max(abs(abs(S).T@p-a))<1e-11 and abs(p.sum()-1)<1e-11)
    return a,b,S,p,dirs

def models(name):
    equal=name=='equal'
    file='seven.json' if equal else 'seven_one.json'
    data=json.loads((ROOT/'certificates'/file).read_text())
    a,b,S,p,dirs=prepare(data,equal)
    N=len(p)
    lookup={tuple(s):i for i,s in enumerate(S)}
    walls=np.array([[-1,1,0],[0,-1,1],[0,0,-1]])
    rational=np.asarray(data['normals'],float)
    A=np.vstack([walls,np.sort(abs(dirs))[:,::-1],[1,1,1],rational[:,:3]/rational[:,3,None]])
    d=np.linalg.norm(A,axis=1);d[:3]=0.
    Y=[np.zeros(3)]
    prob=[p[:,None]*np.array([1-b,b/2,b/2])]
    # Columns use all 15 moments even for the perfect-detector model.
    V=S[:,None,:]*SIGNS[None,:,None]
    W=np.concatenate([V,abs(V),np.broadcast_to(abs(SIGNS)[None,:,None],(N,3,1))],axis=2)
    ix=np.arange(N)
    for active,out,transfer in data['vertices']:
        y=np.linalg.solve(A[active],d[active])
        ref=decode(out)%3
        P=np.zeros((N,3));P[ix,ref]=p
        rhs=np.r_[a*b*(X@y),[a*b]*7,b]-p@W[ix,ref]
        u=np.array(transfer)
        j,h=np.divmod(u,3) if equal else (u,3-ref[u])
        D=W[j,h]-W[j,ref[j]]
        z=np.linalg.lstsq(D.T,rhs,rcond=None)[0]
        np.add.at(P,(j,h),z);np.add.at(P,(j,ref[j]),-z)
        check(np.max(abs(D.T@z-rhs))<1e-11 and np.min(P)>-1e-11)
        Y.append(y);prob.append(P)
    Y=np.array(Y);prob=np.array(prob)
    check(np.max(Y@A.T-d)<1e-10)
    # A second hull algorithm triangulates each outer face. Join each
    # triangle to the origin and locate directions in the tetrahedra.
    hull=ConvexHull(Y)
    check(len(hull.vertices)==len(Y))
    face=hull.simplices
    face=face[abs(np.linalg.det(Y[face]))>1e-12]
    inv=np.linalg.inv(Y[face].transpose(0,2,1))
    def joint(y):
        idx=np.argsort(-abs(y))
        R=np.diag(np.where(y[idx]<0,-1.,1.))@np.eye(3)[idx]
        c=inv@(R@y)
        weights=np.column_stack([1-c.sum(axis=1),c])
        i=weights.min(axis=1).argmax()
        v=weights[i]
        check(v.min()>-2e-9)
        v=np.maximum(v,0);v/=v.sum()
        ids=np.r_[0,face[i]]
        check(np.linalg.norm(v@Y[ids]-R@y)<1e-10)
        T=np.tensordot(v,prob[ids],axes=1)
        # Restore Bob's output in the original frame. Alice's law stays fixed.
        transformed,flip=apply(S,R)
        J=T[[lookup[tuple(s)] for s in transformed]].copy()
        neg=flip==-1
        J[neg]=J[neg][:,[0,2,1]]
        check(np.max(abs(J.sum(axis=1)-p))<1e-11)
        return J
    def tables(y):
        y=unit(y)
        J=joint(y)
        out=np.zeros((7,3,3))
        for sign in (1,-1):
            for i,s in enumerate((1,-1,0)):
                for j,t in enumerate((1,-1,0)):
                    out[:,i,j]+=(S.T*sign==s)@J[:,int(-sign*t)%3]/2
        return out
    print('%s, a=%.15f, b=%.15f, words=%d, vertices=%d'%(name,a,b,N,len(Y)))
    return a,b,dirs,tables

def run(name,args):
    a,b,dirs,tables=models(name)
    if args.bob is not None:
        y=unit(args.bob);i=args.axis-1
        print('Rows Alice, columns physical Bob, ordered +, -, miss')
        P=tables(y)[i]
        for row in P:print('  '.join('%.12f'%t for t in row))
        print('Largest absolute discrepancy %.3g'%np.max(abs(P-target(a,b,X[i]@y))))
        return
    directions=[h for h in itertools.product((-1,0,1),repeat=3) if any(h)]
    directions.extend(dirs)
    directions.extend(R@np.array([3.,2.,1.]) for R in GROUP)
    directions.extend(np.random.default_rng(852).normal(size=(257,3)))
    err=0.
    for w in directions:
        y=unit(w)
        P=tables(y)
        for x,row in zip(X,P):
            err=max(err,np.max(abs(row-target(a,b,x@y))))
    print('Checked %d full physical tables, max cell error %.3g'%(len(directions)*7,err))
    check(err<1e-10)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--model',choices=['one','equal','both'],default='both')
    parser.add_argument('--axis',type=int,choices=list(range(1,8)),default=1)
    parser.add_argument('--bob',nargs=3,type=float)
    args=parser.parse_args()
    for name in (['one','equal'] if args.model=='both' else [args.model]):run(name,args)
    if args.bob is None:print('SEVEN-AXIS NUMERICAL CROSS-CHECK PASSED')
