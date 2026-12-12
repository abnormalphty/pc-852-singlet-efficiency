"""Exact icosahedral line system, group orbits and rational interval arithmetic."""
from fractions import Fraction as F
from math import isqrt
from itertools import product

def require(test, message):
    if not test:
        raise ArithmeticError(message)

class I:
    """Small closed rational intervals. Each operation encloses its real counterpart."""
    def __init__(self, a, b=None):
        self.lo = F(a)
        self.hi = F(a if b is None else b)
        require(self.lo <= self.hi, 'empty interval')

    @staticmethod
    def co(y):
        return y if isinstance(y, I) else I(y)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, y):
        y = I.co(y)
        return I(self.lo+y.lo, self.hi+y.hi)
    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        y = I.co(y)
        z = [a*b for a in (self.lo,self.hi) for b in (y.lo,y.hi)]
        return I(min(z),max(z))
    __rmul__ = __mul__

    def __truediv__(self, y):
        y = I.co(y)
        require(y.lo > 0, 'division requires a positive interval')
        return self * I(1/y.hi,1/y.lo)

    def __rtruediv__(self, y):
        return I.co(y)/self

    def sqrt(self):
        require(self.lo >= 0, 'negative square root')
        scale = 10**70
        def lower(v):
            return isqrt(v.numerator*scale**2//v.denominator)
        return I(F(lower(self.lo),scale), F(1+lower(self.hi),scale))

    def enclose(self, digits=60):
        s = 10**digits
        return I(F(self.lo*s//1,s),F(-(-self.hi*s//1),s))

    def bounds(self, digits=18):
        scale = 10**digits
        def show(a):
            return ('-' if a<0 else '') + str(abs(a)//scale)+'.'+str(abs(a)%scale).zfill(digits)
        return '['+show(self.lo*scale//1)+', '+show(-(-self.hi*scale//1))+']'

# A scalar pair represents a + b*phi, phi^2 = 1 + phi.
def raw_vectors():
    z,o,t,p,d = (0,0),(1,0),(2,0),(0,1),(-1,1)
    def pm(s,x):
        return s*x[0],s*x[1]
    def four(a,b,c):
        return [(a,pm(i,b),pm(j,c)) for i,j in product((-1,1),repeat=2)]
    def two(a,b,c):
        return [(a,b,pm(i,c)) for i in (-1,1)] if c!=z else [(a,pm(i,b),z) for i in (-1,1)]
    return ([(z,z,t),(z,t,z)] + four(d,p,o) + four(o,d,p) + four(p,o,d)
            + [(t,z,z)] + two(z,o,p)+two(o,p,z)+two(p,z,o)
            + two(z,p,d)+two(d,z,p)+four(o,o,o)+two(p,d,z))

def dot(u,v):
    return (sum(a*c+b*d for (a,b),(c,d) in zip(u,v)),
            sum(a*d+b*c+b*d for (a,b),(c,d) in zip(u,v)))

VEC = raw_vectors()
N = len(VEC)
GRAM = [[dot(x,y) for y in VEC] for x in VEC]
BLOCKS = (range(15),range(15,21),range(21,31))
PHI = (I(5).sqrt()+1)/2

def axes():
    out=[]
    for i,p in enumerate(VEC):
        a,b=GRAM[i][i]
        length=(a+b*PHI).sqrt()
        out.append([((v+w*PHI)/length).enclose() for v,w in p])
    return out

def gram(i,j):
    a,b=GRAM[i][j]
    c,d=GRAM[i][i]
    e,f=GRAM[j][j]
    return ((a+b*PHI)/((c+d*PHI)*(e+f*PHI)).sqrt()).enclose()

# Entry ±j at position i means (P a)_i = ±a_(j-1).
GENERATORS = [
 (7,14,-15,-10,6,13,-11,-1,-3,9,-12,-8,2,5,-4,17,20,-21,19,-18,16,29,31,-26,24,-30,-25,23,28,-27,22),
 (-15,1,7,-10,8,-9,11,-14,12,-13,3,-6,4,-5,-2,21,-20,-17,-16,18,-19,25,-24,30,-31,26,-29,27,-28,-23,-22)]
def act(g,a):
    return tuple(a[i-1] if i>0 else -a[-i-1] for i in g)

def group():
    unit=tuple(range(1,N+1))
    for g in GENERATORS:
        require(sorted(map(abs,g))==list(unit),'generator is not a signed permutation')
        for block in BLOCKS:
            require(all(abs(g[i])-1 in block for i in block),'orbit split')
        for i,j in product(range(N),repeat=2):
            s=1 if g[i]*g[j]>0 else -1
            p=GRAM[abs(g[i])-1][abs(g[j])-1]
            require(GRAM[i][j]==(s*p[0],s*p[1]),'Gram symmetry failed')
    elems=[unit]
    seen={unit}
    for g in elems:
        for h in GENERATORS:
            k=act(g,h)
            if k not in seen:
                seen.add(k)
                elems.append(k)
    require(len(elems)==60,'group order')
    for block in BLOCKS:
        require({abs(g[block.start])-1 for g in elems}==set(block),'transitivity')
    return elems

def pair_orbits(G):
    """Ordered pairs closed under transposition. None in the sign slot means
    the stabilizer reverses the product sign, forcing zero signed moment."""
    seen=set()
    out=[]
    for i,j in product(range(N),repeat=2):
        if (i,j) in seen:
            continue
        signed={}
        forced=False
        for g in G:
            a,b=abs(g[i])-1,abs(g[j])-1
            s=1 if g[i]*g[j]>0 else -1
            for key in ((a,b),(b,a)):
                if key in signed and signed[key]!=s:
                    forced=True
                signed[key]=s
        require(not seen.intersection(signed),'overlapping pair classes')
        seen.update(signed)
        if forced:
            require(GRAM[i][j]==(0,0),'sign reversal on nonorthogonal pair')
        out.append((i,j,list(signed),None if forced else signed))
    require(len(seen)==N*N and len(out)==19,'incomplete pair partition')
    return out
