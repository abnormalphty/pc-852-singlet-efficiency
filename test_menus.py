#!/usr/bin/env python3
"""Compare the two-setting criterion with explicit exact LP solutions."""
from pathlib import Path
import sys
import random
from fractions import Fraction as F

sys.path.insert(0,str(Path(__file__).resolve().parent))
from finite_lp import Menu, check
from two import Model


def main():
    rng=random.Random(852)
    ok=violations=0
    for k in range(60):
        n=2+k%2
        c=tuple(tuple(F(rng.randint(-6,6),6) for _ in range(n)) for i in range(2))
        r,s=(max(abs(x+z*y)/2 for x,y in zip(*c)) for z in [1,-1])
        a=F(rng.randint(1,9),9)
        b=F(rng.randint(1,9),9)
        menu=Menu(c)
        one=1/(r+s) if r+s>=1 else F(1)
        equal=min(F(1),2/(1+r+s))
        for a,b in [(a,b),(one,F(1)),(F(1),F(1)),(equal,equal)]:
            pred=a*b*(1+r+s)<=a+b
            law,dual=menu.solve(a,b)
            check((law is not None)==pred and (dual is None)==pred,"LP and formula disagree")
            if pred:
                m=Model(a,b,r,s)
                for x,y in zip(*c):
                    m.audit(x,y)
                ok+=1
            else:
                violations+=1
    print(ok,'local laws,',violations,'separations. All matched Appendix L.')


if __name__=='__main__':
    main()
