#!/usr/bin/env python3
"""Small, exact finite-menu reference solver for Appendix F.

The inputs C[i][j] are dot products in the reversed-Bob convention.
A feasible answer carries a law. An infeasible answer carries a
separating vector. Both are checked in the original coordinates.

This implementation deliberately enumerates deterministic strategies.
It is for testing the finite decision step on small examples only.
"""
from fractions import Fraction as F
from itertools import product


def dot(x, y):
    return sum(a*b for a,b in zip(x,y) if a and b)


def column(x, y):
    """Simultaneous sign reversal is implicit."""
    return ((1,) + tuple(map(abs,x+y)) +
            tuple(abs(i*j) for i in x for j in y) +
            tuple(i*j for i in x for j in y))


def feature(c, a, b):
    return ((F(1),) + (a,)*len(c) + (b,)*len(c[0]) +
            (a*b,)*(len(c)*len(c[0])) +
            tuple(a*b*u for row in c for u in row))


def strategies(m, n, perfect):
    for x in product((0,1,-1), repeat=m):
        for y in product((1,-1) if perfect else (0,1,-1), repeat=n):
            # One representative per simultaneous sign pair.
            if next((i for i in x+y if i), 1) == 1:
                yield x,y


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def phase_one(cols, target):
    """Minimize the sum of artificial variables by exact Bland pivots.

    Row signs are absorbed by the initial signed unit columns.
    inv = B^(-1), rhs = B^(-1) target, c_i = 1 exactly on artificials.
    """
    d, count = len(target), len(cols)
    signs = [1 if v >= 0 else -1 for v in target]
    eye = [tuple(F(signs[i] if i == j else 0) for j in range(d))
           for i in range(d)]
    allcols = cols + eye
    inv = eye[:]
    rhs = [abs(v) for v in target]
    basis = list(range(count,count+d))
    while True:
        bad = [i for i,j in enumerate(basis) if j>=count]
        cost = sum(rhs[i] for i in bad)
        if not cost:
            masses = {j:rhs[i] for i,j in enumerate(basis) if rhs[i]}
            check(all(j<count and w>0 for j,w in masses.items()), "primal signs")
            check(all(sum(w*cols[j][l] for j,w in masses.items())==v
                      for l,v in enumerate(target)), "primal identities")
            return masses, None
        dual = tuple(sum(inv[i][j] for i in bad) for j in range(d))
        entering = next((i for i,col in enumerate(allcols)
                         if dot(dual,col)>int(i>=count)), None)
        if entering is None:
            check(dot(dual,target)==cost>0 and all(dot(dual,c)<=0 for c in cols),
                  "separation in original coordinates")
            return None, dual
        z = [dot(row,allcols[entering]) for row in inv]
        _,_,r = min((rhs[i]/v,basis[i],i) for i,v in enumerate(z) if v>0)
        inv[r] = tuple(x/z[r] for x in inv[r])
        rhs[r] /= z[r]
        for i,v in enumerate(z):
            if i==r or not v:
                continue
            rhs[i] -= v*rhs[r]
            inv[i] = tuple(a-v*b for a,b in zip(inv[i],inv[r]))
        basis[r] = entering
        check(min(rhs)>=0, "simplex feasibility")


def all_cells(law, c, a, b):
    for i,row in enumerate(c):
        for j,q in enumerate(row):
            table = dict.fromkeys(product((-1,0,1), repeat=2), F(0))
            for (x,y),w in law.items():
                for sign in (-1,1):
                    table[x[i]*sign,-y[j]*sign] += w/2
            for (u,v),w in table.items():
                expected = (a*b*(1-u*v*q)/4 if u and v else a*(1-b)/2 if u
                            else (1-a)*b/2 if v else (1-a)*(1-b))
                check(w == expected, "probability of an individual cell")


class Menu:
    """Hold one set of strategies for all bisection queries."""
    def __init__(self, c, perfect=False):
        self.c = tuple(tuple(map(F,row)) for row in c)
        if not self.c or not self.c[0] or any(len(row)!=len(self.c[0]) or
                max(map(abs,row))>1 for row in self.c):
            raise ValueError("Invalid correlation matrix")
        self.perfect = perfect
        self.words = list(strategies(len(c),len(c[0]),perfect))
        self.cols = [column(x,y) for x,y in self.words]

    def solve(self, a, b):
        a,b = F(a),F(b)
        if not (0<=a<=1 and 0<=b<=1 and (b==1 or not self.perfect)):
            raise ValueError("Invalid efficiencies")
        target = feature(self.c,a,b)
        masses, dual = phase_one(self.cols,target)
        if dual is not None:
            if self.perfect:
                # The dual was checked on words with perfect Bob.
                # Any model at b=1 is supported on this face.
                check(b==1, "perfect face")
            return None,dual
        law = {self.words[i]:w for i,w in masses.items()}
        all_cells(law,self.c,a,b)
        return law,None

    def bracket(self, steps):
        lo,hi = F(0),F(1)
        for _ in range(steps):
            t = (lo+hi)/2
            if self.solve(t, 1 if self.perfect else t)[0] is not None:
                lo=t
            else:
                hi=t
        return lo,hi


def points(M):
    """Iterator over the rational stereographic grid, before deduplication."""
    for i,j in product(range(-M,M+1), repeat=2):
        a = i*i+j*j
        b = M*M+a
        yield F(2*i*M,b), F(2*j*M,b), F(M*M-a,b)


def axes(M):
    seen = set()
    for p in points(M):
        q = tuple(-x for x in p)
        if p in seen or q in seen:
            continue
        seen.add(p)
        yield p


def demo():
    # Theorem in Appendix L gives both answers in closed form.
    c = ((F(3,5),F(3,5)),(F(4,5),F(-4,5)))
    for perfect,t in ((True,F(5,7)), (False,F(5,6))):
        menu = Menu(c,perfect)
        law,_ = menu.solve(t,1 if perfect else t)
        check(law is not None, "feasible boundary")
        h=t+F(1,10**20)
        _,dual = menu.solve(h,1 if perfect else h)
        check(dual is not None, "infeasible just above boundary")
        l,u=menu.bracket(12)
        check(l<=t<=u and u-l==F(1,4096), "bisection")
        print("Perfect Bob" if perfect else "Equal efficiencies")
        print(" endpoint", t, "positive word pairs", len(law))
        print(" exact separator at endpoint + 10^-20", ','.join(map(str,dual)))
        print(" finite bisection",l,u)
    # A common menu from the first nontrivial toy grid, restricted to 3 axes.
    p = tuple(axes(1))
    check(all(dot(x,x)==1 for x in p), "sphere")
    x = p[:3]
    menu = Menu([[dot(i,j) for j in x] for i in x],True)
    check(menu.solve(F(3,5),1)[0] is not None, "common menu")
    print("Three-axis common-menu test passed.")
    print("FINITE LP CHECKS PASSED")


if __name__ == '__main__':
    demo()
