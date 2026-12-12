"""Two lossy devices. Exact even and odd angular moment cancellation."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, lcm
from geometry import I, require
from harmonics import (angular, diff_leg, ints, integral_01, moments, mul,
                      primitive, radial, response, scale, shifted_q, zonal)
from bernstein import interval, rectangle, signed_cap
from lower import decode

def common_row(row):
    a,b=ints([x.lo for x in row])
    c,d=ints([x.hi for x in row])
    t=lcm(b,d)
    return scale(a,t//b),scale(c,t//d),t

def dot_row(row,P,den=1,start=0):
    lo,hi,s=row
    require(len(P)+start<=len(lo),'incomplete scalar integral')
    u=sum(x*(lo[start+i] if x>0 else hi[start+i]) for i,x in enumerate(P))
    v=sum(x*(hi[start+i] if x>0 else lo[start+i]) for i,x in enumerate(P))
    return I(F(u,s*den),F(v,s*den))

@lru_cache(None)
def sign_row(m,r,lam,L,k):
    """Enclose integral t^p w^k mean(g cos(k alpha)) for p+k odd.
    Only powers p with p+mk<=L are needed. Other slots are unused.
    """
    size=L-m*k+1
    require(size>0,'empty angular row')
    out=[I(0)]*size
    if not r:
        if k==0:
            for p in range(1,size,2):
                out[p]=I(F(1,p+1))
        return common_row(out)
    b=r*r
    digits=L+30
    K=kernel(m,b,L)
    if k==0:
        for p in range(1,size,2):
            a=(p+1)//2
            z=K[a]+(m-1)*b*K[a+1]
            out[p]=((1-(r/lam)*r**(p+1)*z)/(p+1)).enclose(digits)
    else:
        # For parity e, write u^e A_k(ru) as a polynomial in v=u^2.
        e=(k-1)%2
        A=[0]*e+[x*r**i for i,x in enumerate(angular(k,m,lam))]
        require(not any(A[1::2]),'angular parity')
        Q=shifted_q(m,b)
        P,den=ints(mul(mul(mul(A[::2],Q),[1,-b]),[1,-1]))
        row=common_row(K)
        for p in range(e,size,2):
            out[p]=((-r**(p+1)/k)*dot_row(row,P,den,(p-e)//2)).enclose(digits)
    return common_row(out)

@lru_cache(None)
def kernel(m,b,L):
    return moments(b,shifted_q(m,b),L//2+m+5,L+35)[0]

DIRECT_PRODUCTS=False

def contracted(terms,degree,parity):
    """Apply each signed monomial functional to t^p times the second
    polynomial first. This avoids repeated polynomial products for the
    different Legendre derivatives. Both endpoints stay integral over
    the same positive denominator. A second evaluation order is available.
    """
    den=lcm(*(s*b for a,b,(_,_,s) in terms))
    left=[0]*(degree+1)
    right=left[:]
    for a,b,(lo,hi,s) in terms:
        factor=den//(s*b)
        for i,x in enumerate(a):
            if not x:continue
            l,h=(lo,hi) if x>0 else (hi,lo)
            v=factor*x
            for j in range(parity,degree+1,2):
                left[j]+=v*l[i+j]
                right[j]+=v*h[i+j]
    return left,right,den

def coefficients(P,U,m,r,lam,L,degree,parity):
    """Legendre coefficients of the twirled product P(x) [g U](y).
    P,U are lists of power polynomials in the w^k cos(k alpha) basis.
    """
    first=[]
    products=[]
    for k,f in enumerate(P):
        z,s=ints(f)
        first.append((mul(z,radial(m*k)),s))
        terms=[]
        for j,h in enumerate(U):
            if not any(h):continue
            a,b=ints(h)
            # cos(k alpha) cos(j alpha) is the half-sum of two cosines.
            # Account for w to the power 2*min(k,j) in the difference term.
            t=mul(a,radial(m*min(j,k)))
            terms.append((t,b,sign_row(m,r,lam,L,abs(k-j))))
            terms.append((a,b,sign_row(m,r,lam,L,k+j)))
        if DIRECT_PRODUCTS:
            products.append(terms)
        else:
            products.append(contracted(terms,degree-m*k,(parity-m*k)%2))
    out=[]
    for ell in range(parity,degree+1,2):
        ans=I(0)
        for k,(f,t) in enumerate(first):
            d=m*k
            if d>ell:break
            z,s=ints(diff_leg(ell,d))
            val=integral_01(mul(z,f),t*s)
            if val==0:continue
            if DIRECT_PRODUCTS:
                g=sum((dot_row(row,mul(z,a),b*s) for a,b,row in products[k]),I(0))/2
            else:
                g=dot_row(products[k],z,s)/2
            norm=F((2*ell+1)*factorial(ell-d),factorial(ell+d))
            ans+=norm*val*g
        out.append(ans.enclose(L+20))
    return out

def read_branch(entry,den,L,J,test=True):
    m,r,lam,S=decode(entry,den,L)
    E=[]
    for k,row in enumerate(entry['E']):
        require(row and len(row)-1+m*k<=J and all(type(x)==int for x in row),'E degree')
        require(not any(x for j,x in enumerate(row) if (j+k)%2),'E parity')
        E.append([F(x,den) for x in row])
    require(E,'empty click polynomial')
    cap=F(entry['cap'])
    require(cap>0,'invalid cap')
    H=response(m,lam,S)
    if test:
        boxes=[rectangle(S,m),signed_cap(H,m,cap,-1),signed_cap(H,m,cap,1),
               rectangle(E,m),signed_cap(E,m,F(1),-1)]
        print('  m',m,'total sign and cap boxes',sum(v[0] for v in boxes),flush=True)
    T=L+J
    spin=coefficients(H,E,m,r,lam,T,L,1)
    click=coefficients(E,H,m,r,lam,T,J,0)
    # The degree-zero click coefficient is the product of the two means.
    avg=sum(primitive(E[0]))
    require(0<avg<=1,'second detector average')
    first=click[0]/avg
    second=cap*avg
    return spin,click,cap,first,second

def collect(data,test=True,jobs=1):
    from batch import branches
    L,J,den=data['degree'],data['even_degree'],data['denominator']
    require(type(den)==int and L>=1 and L%2==1 and J>=2 and J%2==0 and den>0,'joint data header')
    u=[I(0)]*((L+1)//2)
    v=[I(0)]*(J//2+1)
    mass=F(0)
    first=I(0)
    second=F(0)
    tasks=((entry,den,L,J,test) for entry in data['branches'])
    for a,b,c,x,y in branches(read_branch,jobs,tasks):
        u=[s+t for s,t in zip(u,a)]
        v=[s+t for s,t in zip(v,b)]
        mass+=c
        first+=x
        second+=y
    # At equal settings, the sign-corrected product equals the click product.
    same=sum(u)-sum(v)
    require(same.lo<=0<=same.hi and same.hi-same.lo<F(1,10**35),'diagonal check')
    residual=[]
    for j,c in enumerate(v[1:],1):
        t=sum(primitive([0]+diff_leg(2*j)))
        require(t!=0,'even divisor')
        residual.append(-c*(1/t))
    needed=sum(max(abs(x.lo),abs(x.hi)) for x in residual)
    # The reserve h = 2 b t has only degree one. At equal directions its
    # signed kernel is b/2 + sum(beta_j q_j) = b/2 - sum(v[1:]).
    # Apply the nonconstant part now, then add b/2 once b is chosen.
    u[0]-=sum(v[1:])
    test0=sum(u)-v[0]
    require(test0.lo<=0<=test0.hi,'reserve diagonal identity')
    return u,needed,mass,first,second

def check(data,regional=False,jobs=1):
    print('Independent two-loss construction')
    u,needed,mass,first,second=collect(data,jobs=jobs)
    b=F(data['reserve'])
    c=F(data['zonal_cap'])
    require(b>0 and b>=needed and c>0,'even correction budget')
    u[0]+=b/2
    h=zonal(u)
    a=interval([x.lo for x in h])
    d=interval([c]+[u for x in h for u in (-x.hi,0)][:-1])
    # Alice unnormalized single rate A, Bob rate B, total cap T.
    zonal_mean=sum(x/(2*j+2) for j,x in enumerate(h))
    diagonal=sum(u)+zonal_mean-1
    require(diagonal.lo<=0<=diagonal.hi and diagonal.hi-diagonal.lo<F(1,10**35),
            'normalization audit after both corrections')
    A=first+b+zonal_mean
    B=second+b+c
    T=mass+2*b+c
    D=A+B
    require(1<=A.lo<=A.hi<=B and B>=1 and T<=D.lo**2/4,'normalization or shared silence')
    require((T-D+1).lo>=0,'negative double miss')
    if regional:
        import region
        require(region.U>=A.hi and region.D>=D.hi and region.GAMMA>=(T-D+1).hi,
                'regional construction rounded in the wrong direction')
        require(region.DELTA>0 and region.U>=1 and region.GAMMA>=0,
                'regional parameter signs')
    print('Joint D',D.bounds(20),'silence margin',(D*D/4-T).bounds(15))
    print('Joint gamma',(T-D+1).bounds(20))
    eta=2/D
    print('Even correction needed at most',I(needed).bounds(17),'reserve',b)
    print('Joint zonal sign and cap boxes',a,d)
    print('Unnormalized A',A.bounds(17),'B',I(B).bounds(17),'mass',I(T).bounds(17))
    print('All-directions direct equal model',eta.bounds(20))
    return eta
