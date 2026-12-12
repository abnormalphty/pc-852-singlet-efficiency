"""All-direction lower certificate. Exact rational polynomials, low powers first.

No numerical quadrature. The real coefficients of the zonal correction are
defined by the harmonic identities in the note. We enclose them below.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, lcm
from geometry import I, require

def plus(*polys):
    c=[0]*max(map(len,polys))
    for p in polys:
        for i,x in enumerate(p):
            c[i]+=x
    return c

def scale(p,x):
    return [x*v for v in p]

def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:
                    c[i+j]+=x*y
    return c

def ints(a):
    d=lcm(*(x.denominator for x in a))
    return [x.numerator*(d//x.denominator) for x in a],d

@lru_cache(None)
def diff_leg(ell,d=0):
    """d-th ordinary derivative of the Legendre polynomial."""
    p=[0]*(ell-d+1)
    for j in range((ell-d)//2+1):
        i=ell-2*j
        p[i-d]=F((-1)**j*comb(ell,j)*comb(2*ell-2*j,ell)*factorial(i),
                   2**ell*factorial(i-d))
    return p

def primitive(p):
    return [0]+[F(a,i+1) for i,a in enumerate(p)]

def binomial(c,m):
    return [comb(m,j)*c**j for j in range(m+1)]

@lru_cache(None)
def radial(m):
    """(1-t^2)^m."""
    return [z for x in binomial(-1,m) for z in (x,0)][:-1]

def even_scale(p,r):
    require(all(x==0 for x in p[1::2]),'parity')
    return [x*r**(2*i) for i,x in enumerate(p[::2])]

def response(m,lam,S):
    """Multiply S by t - lambda w cos(alpha) in the cosine basis."""
    H=[]
    for k in range(len(S)+1):
        h=[0]
        if k<len(S):
            h=[0]+list(S[k])
        if k:
            h=plus(h,scale(S[k-1],-lam if k==1 else -lam/2))
        if k+1<len(S):
            h=plus(h,scale(mul(radial(m),S[k+1]),-lam/2))
        H.append(h)
    return H

def shifted_q(m,b):
    """Q(v) = ((1-b v)^m - (1-b)^m v)/(1-v)."""
    a=binomial(-b,m)
    a[1]-=(1-b)**m
    for j in range(1,len(a)):
        a[j]+=a[j-1]
    require(a[-1]==0 and a[0]==1 and 0<sum(a)<=1,'Q endpoints')
    return a[:-1]

def truncation(z,eps):
    n=1
    a=z
    while a>eps:
        n+=1
        a*=z
    return n

def moments(b,Q,count,digits):
    """Enclose E[v^i / ((1-bv) sqrt(Q(v)))] for 0 <= i < count.

    E[v^j] = binom(2j,j)/4^j. Use positive geometric and binomial
    expansions and a uniform remainder. All large products use integers.
    """
    low=sum(Q)
    eps=low*(1-b)/(2*10**digits)
    p=truncation(1-low,eps)
    q=truncation(b,eps)
    Z,D=ints(plus([1],scale(Q,-1)))
    # Scaled Horner recurrence for sum_{a<p} binom(2a,a) (Z/4D)^a.
    # On v in [0,1] every floor is downward, and the error propagated
    # from a later step is multiplied by at most 1-low. After the geometric
    # factor this contributes at most 10^(-digits) uniformly.
    prec=10**digits
    width=1+(len(Q)-1)*(p-1)
    unit=1+int(width*prec/(low*(1-b)))
    A=[unit]
    for j in range(p-2,-1,-1):
        A=[x*(2*j+1)//(D*(2*j+2)) for x in mul(A,Z)]
        A[0]+=unit
    R,T=b.numerator,b.denominator
    B=[R**j*T**(q-1-j) for j in range(q)]
    C=mul(A,B)
    n=len(C)+count-2
    denom=(unit*T**(q-1))<<(2*n)
    # Integer central binomials scaled by powers of 4.
    a=[1<<(2*n)]
    for j in range(1,n+1):
        a.append(a[-1]*(2*j-1)//(2*j))
    out=[]
    for i in range(count):
        num=sum(x*y for x,y in zip(C,a[i:]))
        z=num*prec//denom
        # One unit for this floor, one for Horner, one for both tails.
        out.append(I(F(z,prec),F(z+3,prec)))
    return out,(p,q)

def angular(k,m,lam):
    """w^(k-1) U_(k-1)(t/(lambda w)), w=(1-t^2)^(m/2)."""
    return plus(*([0]*(k-1-2*j)+scale(radial(m*j),
                    (-1)**j*comb(k-1-j,j)*(2/lam)**(k-1-2*j))
                  for j in range((k-1)//2+1)))

def integral_01(p,den):
    """Integral of an integer numerator over [0,1], divided by den."""
    s=lcm(*range(1,len(p)+1))
    return F(sum(x*(s//(i+1)) for i,x in enumerate(p) if x),s*den)

def branch(L,m,r,lam,S,digits=82):
    """Harmonic coefficients of E[h(Rx)g(Ry)] in odd Legendre degrees.

    Rational polynomials with one common denominator per row are used in
    the inner loop. This only speeds up exact rational arithmetic.
    """
    digits=max(digits,L+10)
    b=r*r
    Q=shifted_q(m,b)
    H=response(m,lam,S)
    K,orders=moments(b,Q,L//2+m+4,digits)
    Klo,dl=ints([x.lo for x in K])
    Khi,du=ints([x.hi for x in K])
    den=lcm(dl,du)
    Klo=scale(Klo,den//dl)
    Khi=scale(Khi,den//du)
    def integral(p,s):
        require(len(p)<=len(K),'moment array too short')
        lo=sum(x*(a if x>0 else b) for x,a,b in zip(p,Klo,Khi))
        hi=sum(x*(b if x>0 else a) for x,a,b in zip(p,Klo,Khi))
        return I(F(lo,s*den),F(hi,s*den))
    # h times (1-t^2)^(mk), and the k-dependent factors in g.
    hf=[]
    gf=[]
    tail=mul(mul(Q,[1,-b]),[1,-1])
    for k,h in enumerate(H):
        z,t=ints(h)
        hf.append((mul(z,radial(m*k)),t))
        if k:
            u,s=ints(angular(k,m,lam))
            v,w=ints(tail)
            gf.append((u,s,v,w))
    R,T=b.numerator,b.denominator
    def rescale(a):
        require(not any(a[1::2]),'parity failure')
        n=(len(a)-1)//2
        return [x*R**j*T**(n-j) for j,x in enumerate(a[::2])],T**n
    coeff=[]
    for ell in range(1,L+1,2):
        ans=I(0)
        for k,(h,t) in enumerate(hf):
            d=m*k
            if d>ell: break
            P=diff_leg(ell,d)
            z,s=ints(P)
            norm=F((2*ell+1)*factorial(ell-d),factorial(ell+d))
            f=integral_01(mul(z,h),s*t)
            if not f: continue
            if k==0:
                J=primitive(P)
                p,w=ints(mul(even_scale(J,r),[1,(m-1)*b]))
                g=I(sum(J))-(r/lam)*integral(p,w)
            else:
                a,i,v,j=gf[k-1]
                p,w=rescale(mul(z,a))
                g=(-r/k)*integral(mul(p,v),s*i*w*j)
            ans+=norm*f*g
        coeff.append(ans.enclose(digits))
    return coeff,H,orders

def zonal(total,digits=70):
    """Construct h_0 = sum_l (delta_(l1)-total_l) P_l / integral P_l."""
    n=len(total)
    poly=[I(0) for _ in range(n)]
    for i,c in enumerate(total):
        P=diff_leg(2*i+1)
        den=sum(primitive(P))
        require(den!=0,'zonal divisor')
        h=(int(i==0)-c)*(1/den)
        for j,y in enumerate(P[1::2]):
            poly[j]+=h*y
    return [x.enclose(digits) for x in poly]
