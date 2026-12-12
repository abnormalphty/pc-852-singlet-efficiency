#!/usr/bin/env python3
"""Optional numerical cross-check of the three continuous models.

The exact argument does not use this script. It uses polynomial identities,
integer bounds and subdivision. Here we evaluate both responses on the
sphere, independently project all four functions by Gaussian quadrature,
then compare the resulting moments against the rigorous implementation.
The integrator never calls the latter's sign, harmonic or moment routines.
"""
from pathlib import Path
import sys
import math
from fractions import Fraction as F
import json
import numpy as np
from scipy.special import roots_legendre, eval_legendre
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import lower, joint, harmonics, geometry

def unscaled_legendre(row,d,den):
    """Convert a row p(t) to sum_j a_j P_j^(d)(t) in the rational field.

    Horner using t P_j^(d) = ((j-d+1)P_(j+1)^(d)+(j+d)P_(j-1)^(d))/(2j+1).
    Use one integer denominator for each multiplication by t. Its cost is
    small relative to catastrophic cancellation of the power basis at t=1.
    """
    size=len(row)
    C=math.prod(range(1,2*d,2))
    M=math.lcm(*range(2*d+1,2*(d+size),2))
    factors=[M//(2*(d+i)+1) for i in range(size)]
    z=[row[-1]]
    s=1
    for v in reversed(row[:-1]):
        s*=M
        w=[s*v]+[0]*len(z)
        for i,c in enumerate(z):
            if not c:continue
            p=c*factors[i]
            w[i+1]+=p*(i+1)
            if i:w[i-1]+=p*(2*d+i)
        z=w
    return [F(a,den*C*s) for a in z]

def normal_factors(P,m,den):
    out=[]
    for k,row in enumerate(P):
        d=m*k
        coef=unscaled_legendre(row,d,den)
        def scale2(i):
            return F((2*(i+d)+1)*(1+(k!=0))*math.factorial(i),math.factorial(i+2*d))
        # Convert after normalization to avoid tiny unscaled factors.
        out.append(np.array([math.copysign(math.sqrt(float(q*q/scale2(i))),q)
                            for i,q in enumerate(coef)]))
    return out

def associated(d,L,t):
    """Nonnegative highest-order convention, unit RMS including cosine."""
    out=np.zeros((L+1,len(t)))
    if d>L:return out
    norm=math.sqrt((1+(d!=0))*(2*d+1)*math.comb(2*d,d)/4**d)
    out[d]=norm*((1-t)*(1+t))**(d*.5)
    b=0.
    for j in range(d+1,L+1):
        a=math.sqrt((j*j-d*d)/(4*j*j-1))
        out[j]=(t*out[j-1]-b*out[j-2])/a
        b=a
    return out

def gauss(n):
    x,w=roots_legendre(n)
    return (x+1)*.5,w*.5

def integrate(entry,den,L,J,order):
    p=F(entry['k'])
    m=entry['m']
    r=float(2*p/(1+p*p))
    lam=r*(1-r*r)**(-.5*m)
    ca=normal_factors(entry['S'],m,den)
    cb=normal_factors(entry.get('E',[[den]]),m,den)
    w,dw=gauss(order)
    if r:
        # Split at the end of the moving negative arc. This change of
        # variable removes the inverse cosine's endpoint singularity.
        phi=np.pi*.5*w
        t=np.r_[r*np.sin(phi),r+(1-r)*w]
        wt=np.r_[r*np.pi*.5*np.cos(phi)*dw,(1-r)*dw]
    else:
        t=w
        wt=dw
    rad=((1-t)*(1+t))**(.5*m)
    cut=np.arccos(np.clip(t/(lam*rad),0.,1.)) if r else np.zeros_like(t)
    nk=max(len(ca)+1,len(cb))
    Y=[associated(m*k,max(L,J),t) for k in range(nk)]
    def lat(a):
        return np.stack([v@Y[k][m*k:m*k+len(v)] for k,v in enumerate(a)],axis=1)
    S,E=lat(ca),lat(cb)
    alpha,wa=gauss(4*nk+28)
    H=[np.zeros((nk,len(t))) for _ in range(4)]
    # Explicit angular quadrature on both arcs. No analytic Fourier
    # coefficients of a sign function or products of cosines are used.
    for l,rgt,sgn in ((0*cut,cut,-1.),(cut,np.pi+0*cut,1.)):
        a=l[:,None]+(rgt-l)[:,None]*alpha
        cos=np.cos(np.arange(nk)[:,None,None]*a[None,:,:])
        def expand(V):
            return np.einsum('itj,ti->tj',cos[:V.shape[1]],V)
        h=(t[:,None]-lam*rad[:,None]*np.cos(a))*expand(S)
        e=expand(E)
        weight=(rgt-l)[:,None]*wa/np.pi
        for vals,out in zip((h,sgn*e,e,np.abs(h)),H):
            out+=np.einsum('ktj,tj->kt',cos,weight*vals)
    def product(i,j,M,parity):
        ans=np.zeros(M+1)
        for k in range(nk):
            u=Y[k][:M+1]
            ans+=(u@(H[i][k]*wt))*(u@(H[j][k]*wt))
        return ans[parity::2]
    return (product(0,1,L,1),product(2,3,J,0),float(H[3][0]@wt),
            float(H[2][0]@wt)*float(F(entry['cap'])))


def center(x):
    return float((x.lo+x.hi)/2) if hasattr(x,'lo') else float(x)

def audit(name,order=240):
    data=json.loads((HERE/'certificates'/(name+'.json')).read_text())
    J=data.get('even_degree',0)
    L=data['degree']
    den=data['denominator']
    U=np.zeros((L+1)//2)
    V=np.zeros(1+J//2)
    area=total=0.
    uref=[geometry.I(0) for _ in U]
    vref=[geometry.I(0) for _ in V]
    worst=0.
    print('Auditing',name,'L',L,'J',J,'Gauss order',order,flush=True)
    for i,e in enumerate(data['branches'],1):
        a,c,x,y=integrate(e,den,L,J,order)
        if J:
            ar,cr,cap,xr,yr=joint.read_branch(e,den,L,J,test=False)
        else:
            ar,_,_=harmonics.branch(L,*lower.decode(e,den,L))
            cr=[sum(ar)]
            xr=cr[0]
            yr=F(e['cap'])
        err=max(max(abs(a-list(map(center,ar)))),max(abs(c-list(map(center,cr)))),
                abs(x-center(xr)),abs(y-center(yr)))
        print(' branch %d (m=%d) max absolute difference %.3g'%(i,e['m'],err),flush=True)
        worst=max(worst,err)
        uref=[s+t for s,t in zip(uref,ar)]
        vref=[s+t for s,t in zip(vref,cr)]
        U+=a
        V+=c
        area+=x
        total+=y
    # Integrate both correction branches directly over the hemisphere.
    # Their defining real coefficients are queried only at this stage.
    t,d=gauss(order)
    odd=np.arange(1,L+1,2)
    even=np.arange(0,J+1,2)
    P=eval_legendre(odd[:,None],t[None,:])
    R=eval_legendre(even[:,None],t[None,:])
    if J:
        b=F(data['reserve'])
        beta=[-z*(1/sum(harmonics.primitive([0]+harmonics.diff_leg(int(j)))))
              for j,z in zip(even[1:],vref[1:])]
        e=(1+np.array(list(map(center,beta)))@R[1:]/float(b))/2
        h=2*float(b)*t
        U+=(2*odd+1)*(P@(d*h))*(P@(d*e))
        V+=(2*even+1)*(R@(d*h))*(R@(d*e))
        area+=float(h@d)
        total+=float(2*b)*(e@d)
        uref[0]+=b/2-sum(vref[1:])
    D=[sum(harmonics.primitive(harmonics.diff_leg(int(j)))) for j in odd]
    q=[center((int(i==0)-s)*(1/r)) for i,(s,r) in enumerate(zip(uref,D))]
    h=np.array(q)@P
    U+=(2*odd+1)*(P@(d*h))*(P@d)
    V[0]+=h@d
    area+=h@d
    total+=float(F(data['zonal_cap']))
    if J:
        eta=2/(area+total)
        x=y=eta
    else:
        eta=1/total
        x=eta*area
        y=1.
    C=1. if J else area
    print(' direct singles %.15f %.15f, endpoint %.15f'%(area,total,eta))
    U[0]-=1.
    V[0]-=1.
    worst=max(worst,max(abs(U)),max(abs(V)),abs(C-1.))
    print(' maximum spin residual %.3g, coincidence residual %.3g'%
          (max(abs(U)),max(abs(V))))
    # Reconstruct all nine cells with the physical Bob sign, for 257 angles.
    err=0.
    for u in np.linspace(-1.,1.,257):
        spin=(U@eval_legendre(odd,u)+u)*(eta**2 if J else eta)
        click=(V@eval_legendre(even,u)+1)*(eta**2 if J else eta)
        for a in (-1,1):
            for b in (-1,1):
                err=max(err,abs((click-a*b*spin)/4-x*y*(1-a*b*u)/4))
        err=max(err,abs((x-click)/2-x*(1-y)/2),abs((y-click)/2-y*(1-x)/2),
                abs(1-x-y+click-(1-x)*(1-y)))
    print(' nine-cell maximum error %.3g'%err,flush=True)
    if not max(err,worst)<5e-11:raise ArithmeticError('quadrature disagreement')

if __name__=='__main__':
    for which in (sys.argv[1:] or ['example','three','lower','joint']):
        if which not in ('example','three','lower','joint'):raise ValueError(which)
        audit(which)
    print('NUMERICAL CROSS-CHECK PASSED')

