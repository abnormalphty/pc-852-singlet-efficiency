"""Offline checker for a continuous local hidden-variable model."""
import json
from pathlib import Path
from fractions import Fraction as F
from geometry import I, require
import harmonics as hm
from bernstein import interval,rectangle,signed_cap

def decode(entry,den,L):
    x=F(entry['k'])
    m=entry['m']
    require(type(m)==int and 1<=m<=L and m%2 and (0<x<1 or (x==0 and m==1)),'invalid boundary')
    r,s=2*x/(1+x*x),(1-x*x)/(1+x*x)
    S=[]
    for k,row in enumerate(entry['S']):
        require(row and len(row)-1+m*k<=L-m and all(type(x)==int for x in row),'degree or type')
        require(all(x==0 for j,x in enumerate(row) if (j+k)%2),'not an even multiplier')
        S.append([F(x,den) for x in row])
    require(S,'missing multiplier')
    return m,r,r/s**m,S

def process_branch(i,entry,den,L):
    m,r,lam,S=decode(entry,den,L)
    require(r>0,"use the separate zonal correction")
    cap=F(entry['cap'])
    a=rectangle(S,m)
    c,H,pq=hm.branch(L,m,r,lam,S)
    b=signed_cap(H,m,cap,-1)
    d=signed_cap(H,m,cap,1)
    print('Branch',i,'m',m,'truncations',pq,'boxes (S, C-h, C+h)',a,b,d,flush=True)
    return cap,c

def check(data,jobs=1):
    from batch import branches
    L=data['degree']
    den=data['denominator']
    require(type(L)==int and L>0 and L%2 and type(den)==int and den>0,'bad scale')
    total=[I(0)]*((L+1)//2)
    caps=[F(data['zonal_cap'])]
    tasks=((i,entry,den,L) for i,entry in enumerate(data['branches'],1))
    for cap,c in branches(process_branch,jobs,tasks):
        caps.append(cap)
        total=[u+v for u,v in zip(total,c)]
    require(min(caps)>0,'positive caps required')
    h=hm.zonal(total)
    if L in (9,19):
        print('Odd degree | ordinary Legendre coefficient | zonal power coefficient')
        for i,(u,v) in enumerate(zip(total,h)):
            print(2*i+1,u.bounds(12),v.bounds(12))
    a=interval([x.lo for x in h])
    b=interval([caps[0]]+[u for x in h for u in (-x.hi,0)][:-1])
    print('Zonal lower (h/t) and upper (C-h)',a,b)
    C=sum(caps)
    require(C>=1,'impossible total cap')
    diag=sum(total)+sum(x/(2*j+2) for j,x in enumerate(h))-1
    require(diag.lo<=0<=diag.hi and diag.hi-diag.lo<F(1,10**35),
            'one-perfect diagonal integral')
    print('Total C =',C)
    print('All-directions one-sided model',1/C,I(1/C).bounds(20))
    print('All-directions equal model',2/(1+C),I(2/(1+C)).bounds(20))
    return 1/C,2/(1+C)

if __name__=='__main__':
    check(json.loads((Path(__file__).resolve().parent/'certificates/lower.json').read_text()))
