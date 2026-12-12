"""Exact nonnegativity tests on closed intervals and rectangles.

A tensor is indexed [y][x]. All entries have the same omitted positive
denominator, so subdivision and sign tests use integers alone.
"""
import subprocess
from functools import lru_cache
from math import comb, lcm
from harmonics import mul, plus, binomial, scale, ints
from geometry import require

@lru_cache(None)
def basis(n):
    den=lcm(*(comb(n,i) for i in range(n+1)))
    return [[comb(i,j)*(den//comb(n,j)) for j in range(i+1)]
            for i in range(n+1)]

def bern(p):
    return [sum(a*b for a,b in zip(row,p)) for row in basis(len(p)-1)]

def bisect(B):
    n=len(B)-1
    left=[]
    right=[]
    for j in range(n+1):
        left.append(B[0]<<(n-j))
        right.append(B[-1]<<(n-j))
        B=[x+y for x,y in zip(B,B[1:])]
    return left,right[::-1]

def interval(p):
    stack=[(bern(ints(p)[0]),0)]
    leaves=deepest=0
    while stack:
        b,d=stack.pop()
        if min(b)>=0:
            leaves+=1
            deepest=max(deepest,d)
            continue
        require(b[0]>=0 and b[-1]>=0 and d<70,'interval check failed')
        stack.extend((k,d+1) for k in bisect(b))
    return leaves,deepest

@lru_cache(None)
def cheb(k):
    """T_k(2y-1)."""
    if k==0: return [1]
    if k==1: return [-1,2]
    return plus(mul([-2,4],cheb(k-1)),scale(cheb(k-2),-1))

@lru_cache(None)
def latitude(i,d,D):
    """Coefficients of (1-x^2)^d (1+x^2)^(D-i-d) in powers of x^2."""
    return mul(binomial(-1,d),binomial(1,D-i-d))

def tensor(P,m):
    # t=2x/(1+x^2), sqrt(1-t^2)=(1-x^2)/(1+x^2), cos(alpha)=2y-1.
    # Multiply by (1+x^2)^D to obtain an ordinary polynomial.
    D=max(len(p)-1+k*m for k,p in enumerate(P))
    den=lcm(*(a.denominator for p in P for a in p))
    z=[[0]*(2*D+1) for _ in P]
    for k,p in enumerate(P):
        d=k*m
        row=[0]*(2*D+1)
        for i,a in enumerate(p):
            if not a: continue
            c=(a.numerator*(den//a.denominator))<<i
            for j,b in enumerate(latitude(i,d,D)):
                row[i+2*j]+=c*b
        for q,c in enumerate(cheb(k)):
            z[q]=[x+c*y for x,y in zip(z[q],row)]
    return list(zip(*(bern(col) for col in zip(*map(bern,z)))))

def variation(B):
    # Only a subdivision heuristic. A successful leaf uses all coefficients.
    return max(max(abs(a-b) for a,b in zip(row,row[1:])) for row in B)*(len(B[0])-1)

BOX_PROGRAM=None

def rectangle(P,m):
    B=tensor(P,m)
    if BOX_PROGRAM is not None:
        return accelerated(B,BOX_PROGRAM)
    stack=[(B,0,0)]
    leaves=dx=dy=0
    while stack:
        B,x,y=stack.pop()
        if all(min(r)>=0 for r in B):
            leaves+=1
            dx=max(dx,x)
            dy=max(dy,y)
            continue
        if min(B[0][0],B[-1][0],B[0][-1],B[-1][-1])<0 or x+y>=100:
            raise ArithmeticError(('rectangle check failed',x,y))
        T=list(zip(*B))
        if len(B)==1 or variation(B)>=variation(T):
            for half in zip(*(bisect(row) for row in B)):
                stack.append((half,x+1,y))
        else:
            for half in zip(*(bisect(row) for row in T)):
                stack.append((list(zip(*half)),x,y+1))
    return leaves,dx,dy

def signed_cap(H,m,cap,sign):
    a=[scale(p,sign) for p in H]
    a[0][0]+=cap
    return rectangle(a,m)

def accelerated(B,exe):
    # In the x-coordinate replace x by a*t/(1-t+a*t), a=7/10.
    # This reparametrizes the whole interval. Clearing a strictly positive
    # denominator multiplies column j by a^j, up to a common factor.
    n=len(B[0])-1
    factors=[7**i*10**(n-i) for i in range(n+1)]
    Z=[[x*c for x,c in zip(row,factors)] for row in B]
    high=max(abs(x) for row in Z for x in row)
    if not high:return (1,0,0)
    words=['%d %d'%(len(Z),n+1)]
    for row in Z:
        for x in row:
            words.append('%d %d'%divmod((x<<108)//high,1<<56))
    proc=subprocess.run([str(exe)],input='\n'.join(words)+'\n',text=True,
                        capture_output=True,check=False)
    if proc.returncode!=0:raise ArithmeticError('could not prove polynomial positivity')
    a,b,c=map(int,proc.stdout.split())
    if a<=0:raise ArithmeticError('no proof boxes')
    return a,b,c
