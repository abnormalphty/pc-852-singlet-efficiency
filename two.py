#!/usr/bin/env python3
"""Exact two-Alice construction in Appendix L, with Bob's physical spin reversed.
The two inputs to the constructor are suprema over Bob's menu of
abs(c1+c2)/2 and abs(c1-c2)/2, respectively. All data here are rational.
"""
from fractions import Fraction as F
from itertools import product


def check(ok, what):
    if not ok:
        raise ArithmeticError(what)


class Model:
    def __init__(self, a, b, plus, minus):
        self.a, self.b, self.r, self.s = map(F, (a, b, plus, minus))
        a, b = self.a, self.b
        if not (0 < a <= 1 and 0 < b <= 1 and 0 <= self.r <= 1 and 0 <= self.s <= 1):
            raise ValueError("Efficiency or envelope out of range")
        if a*b*(1+self.r+self.s) > a+b:
            raise ValueError("Two-setting Bell bound exceeded")
        # Independent final thinning covers a < 1/2.
        a = max(a, F(1, 2))
        self.keep = self.a/a
        self.p = p = a*b
        self.t = 2*p-b
        self.e = e = b-p
        both = a-e
        lp = max(F(0), p*self.r-e)
        lm = both-lp
        check(lp >= 0 and lm >= max(0, p*self.s-e), "capacity")
        # The four nonempty word types are ++, +-, +0 and 0+.
        # A simultaneous random sign and an independent keep coin are implicit.
        self.weights = (lp, lm, e, e, (1-a)*(1-b))
        check(sum(self.weights) == 1 and min(self.weights) >= 0, "probabilities")

    def bob(self, c1, c2):
        """Unnormalized masses (click, signed click) per hidden word."""
        c1, c2 = F(c1), F(c2)
        if max(abs(c1), abs(c2)) > 1 or abs(c1+c2)>2*self.r or abs(c1-c2)>2*self.s:
            raise ValueError("Column outside advertised envelope")
        p, t, e = self.p, self.t, self.e
        lp, lm, *_ = self.weights
        d, f = p*(c1+c2)/2, p*(c1-c2)/2
        # Reserve signed masses first, trim to t, then add unbiased clicks.
        u = min(abs(d), lp, t)
        v = min(abs(f), lm, t-u)
        xp = min(lp, t-v)
        xm = t-xp
        u *= 1 if d >= 0 else -1
        v *= 1 if f >= 0 else -1
        r, s = d-u, f-v
        check(abs(r)+abs(s) <= e, "singleton capacity")
        result = ((xp, u), (xm, v), (e, r+s), (e, r-s), (F(0), F(0)))
        check(all(abs(m) <= x <= w for w,(x,m) in zip(self.weights, result)), "responses")
        return result

    def audit(self, c1, c2):
        """Reconstruct every individual cell in physical label order."""
        columns = self.bob(c1, c2)
        words = ((1,1), (1,-1), (1,0), (0,1), (0,0))
        a, b = self.a, self.b
        for i,c in enumerate((F(c1),F(c2))):
            table = dict.fromkeys(product((-1,0,1), repeat=2), F(0))
            for word, mass, (x, m) in zip(words, self.weights, columns):
                for sign in (-1, 1):
                    for left, prob in ((sign*word[i],self.keep), (0,1-self.keep)):
                        for right, amount in ((0,mass-x),(-sign,(x+m)/2),(sign,(x-m)/2)):
                            table[left,right] += amount*prob/2
            for (u,v), q in table.items():
                target = (a*b*(1-u*v*c)/4 if u and v else a*(1-b)/2 if u
                          else (1-a)*b/2 if v else (1-a)*(1-b))
                check(q == target, "nine-cell reconstruction")


def demo():
    # Two orthogonal Alice axes and the two Bob directions
    # (3,4,0)/5 and (3,-4,0)/5 have R=S=7/10.
    for a,b in [(F(5,7),F(1)), (F(5,6),F(5,6))]:
        model = Model(a,b,F(7,10),F(7,10))
        for c in (F(4,5),F(-4,5)):
            model.audit(F(3,5),c)
        check(a*b*F(12,5) == a+b, "boundary")
        print("Exact rational boundary", a, b, "weights", *model.weights)
    # Exercise asymmetric, saturated, vanishing and thinned cases.
    count = 0
    for r,s in product((F(i,3) for i in range(4)), repeat=2):
        cols = [(F(i,3),F(j,3)) for i,j in product(range(-3,4),repeat=2)
                if abs(i+j)<=6*r and abs(i-j)<=6*s]
        for a,b in product((F(i,4) for i in range(1,5)), repeat=2):
            if a*b*(1+r+s)>a+b:
                continue
            model = Model(a,b,r,s)
            for x,y in cols:
                model.audit(x,y)
                count += 2
    print("Two-input rational nine-cell checks", count)
    print("TWO-INPUT CHECKS PASSED")


if __name__ == '__main__':
    demo()
