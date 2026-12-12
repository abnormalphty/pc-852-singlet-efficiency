#!/usr/bin/env python3
"""Check the constants and Abel normalization in the effective-limit proof.

Return the size parameters of a sufficient rational net for a requested
error. The net and its LP are intentionally *not* allocated by this tool.
"""
from fractions import Fraction as F
from math import comb
from argparse import ArgumentParser

R=F(45001,45000)
S=F(1,100)

def check(x,name):
    if not x:raise ArithmeticError(name)

def abel_check(L):
    # For any odd Legendre P_l, the inverse in Appendix J must equal
    # P_l / integral_0^1 P_l. Check using independent rational recurrences.
    prev=[F(1)]
    cur=[F(0),F(1)]
    for ell in range(1,L+1):
        if ell%2:
            J=cur[1::2]
            # A(v)=v*P'_l(sqrt(1-v)).
            A=[sum((2*i+1)*J[i]*comb(i,k)*(-1)**k
                   for i in range(k,len(J))) for k in range(len(J))]
            # Integrate v^k (t^2-v)^(-1/2), coefficient B(k+1,1/2).
            h=[]
            beta=F(2)
            for k,a in enumerate(A):
                h.append((k+1)*a*beta)
                beta*=F(2*k+2,2*k+3)
            d=sum(a/(2*i+2) for i,a in enumerate(J))
            check([x*d for x in h]==J,'Abel inverse degree '+str(ell))
        cur,prev=([(x*(2*ell+1)-ell*y)/(ell+1)
                  for x,y in zip([F(0)]+cur,prev+[F(0),F(0)])],cur)
    print('Exact Abel inversion on odd Legendre polynomials through degree',L)

def constants():
    # Sections F, G.
    check(sum(F(comb(32000,j),45000**j) for j in range(4))>2,'binomial')
    sq2=F(1414,1000)
    check(sq2**2<2 and F(2)/(2*sq2-8*S/16)<F(81,100),'net CHSH')
    dist=2*F(17,16)+1+F(1,4)
    num=int((2*dist+1)**2)
    check(dist==F(27,8) and num==60 and num*dist**2/4<171,'union')
    check(2*F(17,16)**2<3,'rotation mean')
    # Sections H, I. The cap derivatives are bounded by integrating
    # (1-v)^2 times sqrt(v) or 1. Negative part controls the second L1 norm.
    check(24*(F(2,3)-F(4,5)+F(2,7))<4,'first derivative kernel')
    check(2*F(96,4*3)==16,'second derivative kernel')
    check(3+2*171==345 and 345-171==3+171==174,'centering')
    check(345+F(1,2)<346 and 4*174+S/2<697 and
          16*174+S**2/2<2785,'residual derivatives')
    check(F(131,10)**2>171 and 3*(F(131,10)+2*F(17,16)+S/2)<50,
          'Gaussian product bound')
    check(171*S<50 and 6*50*64==19200,'repair masses')
    # 30 z^2(1-z)^2 <= 30/16, |60 z(1-z)(1-2z)| <= 15.
    check(4*F(30,16)<=8 and 4**2*15+8<=248,'smooth step')
    check(8*346*S+697<800 and 248*346*S**2+16*697*S+2785<3000,
          'cap product derivatives')
    # Appendix J. Use pi/4 < 1 and sqrt(10) < 3.17.
    check(2*(1+3*248)<2000,'linear transfer')
    check(F(317,100)**2>10 and F(317,100)*(1800+1600)<11000,'split integral')
    # Appendix K. All radical comparisons face outward.
    sq5=F(2237,1000)
    check(sq5**2>5 and R<sq2 and
          11000*sq5/(1-R/sq2)<85000<2/(R-1)==90000,'tail vs prefix')
    check(S/(1-R/2)<F(21,1000) and F(1,10)/(1-R/sq2)<F(35,100),'series')
    check(2000*100*F(21,1000)==4200 and 11000*F(35,100)==3850,'cap scales')
    check(85000+4200<90000 and 90000+3850+4200<100000,'positive correction')
    check(100000+19200*F(21,1000)<101000,'mass')
    check((171*S+4*50*64)*F(21,1000)<300,'double misses')
    check(2*F(1,10)*1500==300 and 101000*2==202000,'normalization')
    print('Effective-net constants passed with rational arithmetic.')
    abel_check(203)

def parameters(epsilon):
    eps=F(epsilon)
    if not 0<eps<1:raise ValueError('use a tolerance between 0 and 1')
    k=1
    while F(202000,45000*(2**k-1))>eps/2:k+=1
    m=1
    while F(1,2**m)>eps/2:m+=1
    c=F(202000,45000*(2**k-1))
    check(F(1,2**m)+c<=eps,'requested tolerance')
    return k,32000*k-1,m,c

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('tolerance',nargs='?',default='0.001')
    args=parser.parse_args()
    constants()
    k,n,m,c=parameters(args.tolerance)
    print('Requested absolute error',F(args.tolerance))
    print('Sufficient k =',k,'and n =',n)
    print('Stereographic denominator M = 3200 * 2^'+str(n))
    print('At most (2*M + 1)^2 axes on each arm.')
    print('For',m,'exact bisections with finite bracket [l, h], use [l/(1+c), h].')
    print('c =',c,'and width at most',F(1,2**m)+c)
    print('This estimates the size only. No astronomical net or LP was built.')

if __name__=='__main__':main()
