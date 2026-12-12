#!/usr/bin/env python3
"""Global vector optima, uniqueness, stability and compact Bell data.
All proof decisions use integers or outward rational intervals.
"""
import json
import sys
from itertools import combinations, product
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent))
import geometry as geo
from geometry import N, BLOCKS, I, require, axes, gram, group, act
from square_one import raw
from equal import unpack, decode

BASE=Path(__file__).resolve().parent
ALL=range(N)
UNIT=(14,1,0)  # x, y, z
QMAX={'one':F(59,100),'extended':F(58,100),'compact':F(58,100),
      'square_one':F(79,100),'equal':F(62,100)}
X=axes()
K=[[gram(i,j) for j in ALL] for i in ALL]


def load(name):
    return json.loads((BASE/'certificates'/(name+'.json')).read_text())


def away(x):
    return x.lo>0 or x.hi<0


def geometry_check(G):
    # The three coordinates are rows of X. A pair of planar directions
    # with a nonzero product of components constrains each off-diagonal.
    require([geo.VEC[i] for i in UNIT]==[
        ((2,0),(0,0),(0,0)), ((0,0),(2,0),(0,0)), ((0,0),(0,0),(2,0))],
        'Cartesian rows')
    for j,k in combinations(range(3),2):
        require(any(away(x[j]*x[k]) and geo.VEC[i][3-j-k]==(0,0)
                    for i,x in enumerate(X)),'quadratic span')
    # Unnormalized raw rows in each orbit have a common squared norm.
    # Check that their dyadic sum is a scalar matrix in Z[phi].
    for block in BLOCKS:
        require({abs(g[block[0]])-1 for g in G}==set(block),'transitivity')
        require(len({geo.GRAM[i][i] for i in block})==1,'common length')
        cols=list(zip(*(geo.VEC[i] for i in block)))
        require(len({geo.dot(v,v) for v in cols})==1,'equal diagonal')
        require(all(geo.dot(u,v)==(0,0) for u,v in combinations(cols,2)),'off diagonal')
    # G X = X O. For each row exhibit a subgroup element fixing the
    # oriented row and a nonzero 2 x 2 minor of O - I.
    fixed=set()
    pairs=list(combinations(range(3),2))
    for g in G:
        indices={i for i in ALL if g[i]==i+1}
        if indices<=fixed:
            continue
        O=[[(1 if g[i]>0 else -1)*v for v in X[abs(g[i])-1]] for i in UNIT]
        for j in range(3):
            O[j][j]-=1
        if any(away(O[i][k]*O[j][l]-O[i][l]*O[j][k])
               for (i,j),(k,l) in product(pairs,repeat=2)):
            fixed.update(indices)
    require(fixed==set(ALL),'oriented stabilizer')
    print('All 31 oriented stabilizers, the three tight frames and quadratic span verified.')


def sym(V,G):
    for g in G:
        for i,j in product(ALL,repeat=2):
            s=1 if g[i]*g[j]>0 else -1
            require(V[i][j]==s*V[abs(g[i])-1][abs(g[j])-1],'equivariance')


def norms(v):
    z=[sum(a*b for a,b in zip(v,row)).enclose() for row in zip(*X)]
    r=sum(c*c for c in z).sqrt().enclose()
    require(r.lo>0,'nonzero spin column')
    return r,z


def schur(name,data,G):
    """H = V diag(1/beta) V^T and total spin score R."""
    H=[[I(0) for j in ALL] for i in ALL]
    R=I(0)
    if name in ('equal','square_one'):
        if name=='equal':
            V=unpack(data,G)[0]
        else:
            V=raw(data,G)[1]
            for j,row in enumerate(zip(*V)):
                V[j][j]=sum(map(abs,row))
        sym(V,G)
        for j,v in enumerate(zip(*V)):
            b=sum(v[i]*K[i][j] for i in ALL).enclose()
            require(b.lo>0,'positive square column multiplier')
            R+=b
            w=(1/b).enclose(65)
            for i,k in product(ALL,repeat=2):
                H[i][k]+=v[i]*v[k]*w
    else:
        for row in data['seeds']:
            v=row[:N]
            b,_=norms(v)
            R+=len(G)*b
            w=(1/b).enclose(65)
            images=list(zip(*(act(g,v) for g in G)))
            for i in ALL:
                for k in range(i+1):
                    d=sum(a*c for a,c in zip(images[i],images[k]))
                    H[i][k]+=d*w
                    H[k][i]=H[i][k]
    alpha=[sum(h*g for h,g in zip(row,c)).enclose(55) for row,c in zip(H,K)]
    require(min(t.lo for t in alpha)>0 and not away(sum(alpha)-R),'positive row multipliers')
    return H,R,alpha


def prove_gap(H,R,alpha,q):
    # The exact matrix annihilates X by symmetry. Its principal submatrix
    # away from three independent rows suffices. Interval LDL elimination.
    idx=[i for i in ALL if i not in UNIT]
    def entry(i,j):
        p=3*alpha[i]*alpha[j]*K[i][j]/R
        a=q*q*alpha[i] if i==j else I(0)
        return (a+(1-q*q)*p-H[i][j]).enclose(48)
    W=[[entry(i,j) for j in idx] for i in idx]
    d=len(idx)
    pivots=[]
    for i in range(d):
        pivot=W[i][i]
        require(pivot.lo>0,'interval pivot')
        pivots.append(pivot.lo)
        for j in range(i+1,d):
            scale=W[j][i]/pivot
            for k in range(i+1,j+1):
                W[j][k]=(W[j][k]-scale*W[k][i]).enclose(48)
    return min(pivots)


def robustness(name,data,G,R):
    # At a=b=4/5, replace u by v u. Direction errors are bounded in
    # Euclidean chord distance separately on the two menus.
    D=len(G)*sum(sum(row[N:2*N]) for row in data['seeds'])
    penalties=-sum(len(g)*p for g,p in zip(BLOCKS,data['single']))
    penalties-=len(G)*sum(row[-2] for row in data['seeds'])
    eta=F(4,5)
    required=(data['local']+eta*penalties)/eta**2-D
    vis=required/R
    same=((1-vis)/2).sqrt()
    one=2*same
    print('  visibility root',vis.bounds(16))
    print('  sufficient chord radii below',same.bounds(12),'both,',one.bounds(12),'one')
    vi,angle={'compact':('0.99992','0.37'),'extended':('0.99878','1.41')}[name]
    require(vis.hi<F(vi) and F(angle)*F(22,7)/180<same.lo,'noise and angles')
    return vis


def prove():
    G=group()
    geometry_check(G)
    for name,q in QMAX.items():
        data=load(name)
        H,R,alpha=schur(name,data,G)
        pivot=prove_gap(H,R,alpha,q)
        require(pivot>F(1,1000),'pivot floor')
        k=int(pivot*1000)
        print(name,'vector optimum',R.bounds(14),'s4 <',q,
              'least pivot at least',str(k//1000)+'.'+str(k%1000).zfill(3))
        if name in ('compact','extended'):
            robustness(name,data,G,R)
    print('DIRECTION CERTIFICATES PASSED')


if __name__=='__main__':
    prove()
