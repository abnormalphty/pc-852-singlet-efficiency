"""A sharp threshold for seven Alice axes and continuous Bob settings.

No optimizer or floating-point operation is used. We verify a matching Bell
test, a distribution of Alice words, the full vertex list of a circumscribed
polytope, and basic feasible response probabilities at every vertex.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from math import lcm, gcd, isqrt
from itertools import permutations, product, combinations
from geometry import I, require
from equal import inverse

class K:
    """Exact a+b sqrt(3)."""
    __slots__=('a','b')
    def __init__(self,a=0,b=0):
        self.a=F(a)
        self.b=F(b)
    def __bool__(self):
        return bool(self.a or self.b)
    def __eq__(self,y):
        y=k(y)
        return self.a==y.a and self.b==y.b
    def __neg__(self):
        return K(-self.a,-self.b)
    def __add__(self,y):
        y=k(y)
        return K(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __sub__(self,y):
        return self+(-y)
    def __rsub__(self,y):
        return k(y)+(-self)
    def __mul__(self,y):
        if not isinstance(y,K):return K(self.a*y,self.b*y)
        return K(self.a*y.a+3*self.b*y.b,self.b*y.a+self.a*y.b)
    __rmul__=__mul__
    def __truediv__(self,y):
        y=k(y)
        d=y.a**2-3*y.b**2
        return self*K(y.a/d,-y.b/d)
    def sign(self):
        if not self.b:return (self.a>0)-(self.a<0)
        if self.a*self.b>=0:return 1 if self.b>0 else -1
        return (1 if self.a>0 else -1)*(1 if self.a**2>3*self.b**2 else -1)
    def approx(self):
        return self.a+self.b*ROOT
    def __repr__(self):
        return '(%s,%s)'%(self.a,self.b)

def k(t):
    return t if isinstance(t,K) else K(t)
ROOT=I(3).sqrt()
SQ=K(0,1)
RAW=((0,0,1),(0,1,0),(1,0,0),(1,-1,-1),(1,-1,1),(1,1,-1),(1,1,1))
X=[[k(a)/(1 if i<3 else SQ) for a in v] for i,v in enumerate(RAW)]
def canon(v):
    s=next((t for t in v if t),1)
    return tuple(x*s for x in v)

@lru_cache(None)
def symmetries():
    # All signed coordinate permutations, including central inversion.
    out=[]
    for p in permutations(range(3)):
        for h in product((-1,1),repeat=3):
            g=[]
            for x in RAW:
                y=tuple(h[i]*x[p[i]] for i in range(3))
                j=RAW.index(canon(y))
                g.append((j+1)*(1 if y==RAW[j] else -1))
            out.append(g)
    require(len(out)==48,'cube group')
    return out

def all_orbits():
    unseen=set(product((-1,0,1),repeat=7))
    out={}
    while unseen:
        a=min(unseen)
        orb={tuple(a[abs(j)-1]*(1 if j>0 else -1) for j in g) for g in symmetries()}
        require(orb<=unseen,'word orbit partition')
        key=min(canon(t) for t in orb)
        out[key]=sorted({canon(t) for t in orb})
        unseen.difference_update(orb)
    require(len(out)==90 and sum(map(len,out.values()))==1094,'incomplete words')
    return out
def response(s,col):
    spin=sum(a*b for a,b in zip(s,col))
    count=sum(abs(a)*b for a,b in zip(s,col[7:14]))+col[14]
    return max(0,abs(spin)+count)

def column(a,orb,C):
    return [F(1),F(sum(map(abs,a[:3]))),F(sum(map(abs,a[3:])))] + [
        F(sum(response(s,c) for s in orb),len(orb)) for c in C]
def decode(a):
    return tuple({'0':0,'+':1,'-':-1}[v] for v in a)

def vector(v):
    return [sum(u*t for u,t in zip(j,v[:7])) for j in zip(*X)]
def chamber(v):
    from functools import cmp_to_key
    z=[a if a.sign()>=0 else -a for a in v]
    return sorted(z,key=cmp_to_key(lambda a,b:(b-a).sign()))
def dot(x,y):
    return sum(u*v for u,v in zip(x,y))

# Sparse linear expressions over K. Indices 0,1,2 represent 1,t,t^2.
# Index 2+i denotes t^2 N_i, where N_i is a column norm (one-based).
# For a geometric quantity, the common t^2 is implicit.
def linear(c,forms):
    r={}
    for x,z in zip(c,forms):
        if x:
            for i,q in z.items():
                if q:r[i]=r.get(i,0)+q*x
    return {a:k(b) for a,b in r.items() if b}
def value(a,vals):
    return sum((k(x).approx()*vals[i] for i,x in a.items()),I(0)).enclose(56)
def zero(form,rel):
    # The only permitted symbolic simplification beyond field arithmetic
    # and explicit norm identities is a multiple of the threshold equation.
    if not form:return True
    ratio=k(form.get(0,0))/rel[0]
    return not linear([1,-ratio],[form,rel])

def square_in_field(t):
    def root(u):
        if u<0:return None
        v=F(isqrt(u.numerator),isqrt(u.denominator))
        return v if v*v==u else None
    h=root(t.a*t.a-3*t.b*t.b)
    if h is None:return None
    for d in (h,-h):
        a=root((t.a+d)/2)
        b=root((t.a-d)/6)
        if a is None or b is None:continue
        v=K(a,b if t.b>=0 else -b)
        if v*v==t:return v if v.sign()>=0 else -v
    return None

def certify_bell(data):
    C=data['seeds']
    require(len(C)==12 and all(len(c)==15 and all(type(x)==int for x in c) for c in C),
            'cube seed dimensions')
    orbs=all_orbits()
    raw=[decode(a) for a in data['words']]
    W=[sorted({canon(tuple(a[abs(j)-1]*(1 if j>0 else -1) for j in g))
               for g in symmetries()}) for a in raw]
    require(len(raw)==14 and len({t[0] for t in W})==14,'cube support')
    for w in W:require(w==orbs[w[0]],'bad Alice orbit')
    # y0+y1*k1+y2*k2+sum w_i H_i = 0 on the selected rows.
    # Fix y0=-1 and solve the other 14 coefficients.
    A=[column(a,w,C) for a,w in zip(raw,W)]
    z=[F(-1)]+[sum(r) for r in inverse([v[1:] for v in A])]
    scale=lcm(*(v.denominator for v in z))
    z=[int(v*scale) for v in z]
    L,h1,h2=-z[0],z[1],z[2]
    w=z[3:]
    require(L>0 and min(w)>0,'Bell multiplier signs')
    require(all(dot(z,row)==0 for row in A),'cube saturation')
    slacks=[-dot(z,column(a,b,C)) for a,b in orbs.items()]
    require(min(slacks)==0,'cube local maximum')
    require(slacks.count(0)==14 and (L,h1,h2)==(10180,-6536,-6896) and
            w==[6232,2520,2392,2028,2236,1169,936,1428,2204,1412,372,632],
            'seven-axis coefficients in the table')
    M=[chamber(vector(c)) for c in C]
    norms=[]
    normforms=[]
    for i,u in enumerate(M,1):
        square=dot(u,u)
        exact=square_in_field(square)
        n=square.approx().sqrt()
        require(n.lo>0,'nonzero Bob direction')
        norms.append(n)
        normforms.append({2:exact} if exact is not None else {2+i:K(1)})
    # Every strategy gives 1,k1,k2 and 12 H_i's. The singlet at the
    # direction parallel to column i requires H_i >= Q_i*t^2 + q_i*t.
    targets=[{0:K(1)},{1:K(3)},{1:K(4)}]
    for c,nf in zip(C,normforms):
        targets.append(linear([1,1],[nf,{2:K(sum(c[7:14])),1:K(c[14])}]))
    relation=linear(z,targets)
    b=-(3*h1+4*h2+sum(c[14]*v for c,v in zip(C,w)))
    Q=sum((q+sum(c[7:14]))*v for c,v,q in zip(C,w,norms))
    require(b==93468 and Q.lo>=F('130094.75014039735217') and
            Q.hi<=F('130094.75014039735218'),'seven-axis root constants')
    require(Q.lo>0 and b>0,'positive root')
    t=((b+(b*b+4*Q*L).sqrt())/(2*Q)).enclose(56)
    require(0<t.lo<t.hi<1,'cube threshold')
    # Recover masses of the fourteen Alice orbits by the last fourteen rows.
    mass_matrix=inverse(list(zip(*(v[1:] for v in A))))
    forms=[linear(r,targets[1:]) for r in mass_matrix]
    for row,goal in zip(zip(*A),targets):
        require(zero(linear(list(row)+[-1],forms+[goal]),relation),'mass equation')
    vals=[I(1),t,t*t]+[t*t*q for q in norms]
    mass=[value(f,vals) for f in forms]
    require(all(a.lo>F('0.00183912') for a in mass),'cube probabilities')
    # Expand into sign-identified words, ordered lexicographically.
    pairs=sorted((s,r) for r,T in enumerate(W) for s in T)
    words=[s for s,r in pairs]
    indices=[r for s,r in pairs]
    counts=list(map(len,W))
    require(len(words)==173,'cube word count')
    print('Seven axes, classical bound',L,'singles',h1,h2,'multipliers',*w)
    print('Seven axes, Q',Q.bounds(14),'b',b,'saturating orbits',slacks.count(0))
    print('Seven axes, threshold',t.bounds(20),'least orbit mass',min(mass,key=lambda a:a.lo).bounds(16))
    return (M,normforms,relation,vals,forms,mass,words,indices,counts)


def cross(a,b):
    return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]

def chamber_planes(M,nf,extra):
    # The chamber x>=y>=z>=0 is bounded above by the contact along x.
    walls=[(-1,1,0),(0,-1,1),(0,0,-1)]
    C=[(list(map(k,s)),{}) for s in walls]+list(zip(M,nf))+[([K(1)]*3,{2:SQ})]
    require(any(a.sign()>0 and not b and not c for a,b,c in M),'boundedness')
    for row in extra:
        require(len(row)==4 and all(type(x)==int for x in row),'rational plane')
        x,y,z,r=row
        require(r>0 and x*x+y*y+z*z==r*r,'plane must be tangent')
        C.append(([k(x),k(y),k(z)],{2:k(r)}))
    return C

def intersection(C,f):
    # n_i . y = d_i, with n_i in K^3. The right sides are linear
    # combinations of the formal norms, including the constant 1.
    n=[C[i][0] for i in f]
    d=[C[i][1] for i in f]
    cols=[cross(n[(i+1)%3],n[(i+2)%3]) for i in range(3)]
    det=dot(n[0],cols[0])
    require(det,'dependent active planes')
    return [linear([v/det for v in r],d) for r in zip(*cols)]

# A fixed integer scale for interval scalar products speeds up the many
# incidence and nonnegativity tests. Never round toward the interior.
SCALE=10**40
def bounds(a):
    return (a.lo*SCALE//1,-(-a.hi*SCALE//1))
def enclose_product(a,b):
    q=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])
    return min(q),max(q)
def positive_vertices(C,records,vals):
    # At this stage the expressions represent y (without the common t^2).
    roots=[I(1)]*3+vals[3:]
    half=[([bounds(x.approx()) for x in n],bounds(value(d,roots))) for n,d in C]
    found=set()
    edges=Counter()
    Y=[]
    for f in [(0,1,2)]+[tuple(row[0]) for row in records]:
        require(len(f)==3 and 0<=f[0]<f[1]<f[2]<len(C) and f not in found,'vertex indices')
        y=intersection(C,f)
        yi=[bounds(value(t,roots)) for t in y]
        for i,(n,off) in enumerate(half):
            if i in f:continue
            highest=sum(enclose_product(a,b)[1] for a,b in zip(n,yi))
            require(highest<off[0]*SCALE,'inactive plane not strictly slack')
        found.add(f)
        edges.update(combinations(f,2))
        Y.append(y)
    # Each listed vertex is simple. The second endpoint of each incident
    # edge is listed too. The vertex graph of a polytope is connected.
    require(all(q==2 for q in edges.values()),'incomplete edge graph')
    print('Chamber planes',len(C),'vertices incl. origin',len(Y),'edges',len(edges))
    return Y[1:]

def independent_rows(matrix):
    n=len(matrix[0])
    basis={}
    selected=[]
    for i,a in enumerate(matrix):
        row=list(map(F,a))
        for j,r in basis.items():
            if row[j]:
                v=row[j]
                row=[x-v*y for x,y in zip(row,r)]
        lead=next((j for j,x in enumerate(row) if x),None)
        if lead is not None:
            basis[lead]=[x/row[lead] for x in row]
            selected.append(i)
        if len(selected)==n:break
    require(len(selected)==n and n>0,'dependent Bob transfers')
    return selected

def moments(a,b):
    return tuple(t*b for t in a)+tuple(abs(t*b) for t in a)+(abs(b),)
def interval_sum(row,values):
    lo=sum(q*(x if q>0 else y) for q,(x,y) in zip(row,values))
    hi=sum(q*(y if q>0 else x) for q,(x,y) in zip(row,values))
    return lo//1,-(-hi//1)
def solve_vertex(Y,record,context):
    # A transfer moves weight from a reference outcome to another outcome
    # of the same Alice word. Its 15 entries are integers.
    M,nf,rel,vals,forms,mass,words,indices,counts=context
    _,s,transfers=record
    ref=decode(s)
    require(len(ref)==len(words) and len(set(transfers))==len(transfers),'reference responses')
    require(all(type(v)==int and 0<=v<3*len(ref) for v in transfers),'response transfer index')
    base=[moments(a,b) for a,b in zip(words,ref)]
    cols=[]
    for code in transfers:
        i,j=divmod(code,3)
        b=(0,1,-1)[j]
        cols.append([h-g for g,h in zip(base[i],moments(words[i],b))])
    system=list(zip(*cols))
    require(len(system)==15,'Bob moment system')
    # Target entries at this vertex. The first seven are signed spins,
    # the next seven are double clicks and the last is Bob's single.
    goal=[linear(a,Y) for a in X]+[{2:K(1)}]*7+[{1:K(1)}]
    baserows=[[0]*len(mass) for _ in range(15)]
    for i,g in zip(indices,base):
        for j,v in enumerate(g):baserows[j][i]+=v
    mat=[[F(a,b) for a,b in zip(r,counts)] for r in baserows]
    r=len(cols)
    chosen=independent_rows(system) if r<15 else list(range(15))
    inv=inverse([system[j] for j in chosen])
    if r<15:
        # Check all redundant equalities symbolically. This is essential at
        # tangent contacts. Merely enclosing zero would be insufficient.
        symbolic=[linear([1]+[-x for x in row],[v]+forms) for v,row in zip(goal,mat)]
        for j in range(15):
            if j in chosen:continue
            combo=[dot(system[j],col) for col in zip(*inv)]
            residual=linear([1]+[-x for x in combo],[symbolic[j]]+[symbolic[i] for i in chosen])
            require(zero(residual,rel),'inconsistent redundant equation')
    givens=[bounds(value(q,vals)) for q in goal]
    masses=[bounds(m) for m in mass]
    vals0=[]
    for j in chosen:
        lo,hi=interval_sum(mat[j],masses)
        vals0.append((givens[j][0]-hi,givens[j][1]-lo))
    remaining=[masses[i][0]//counts[i] for i in indices]
    lower=min(remaining)
    for index,row in zip(transfers,inv):
        lo,hi=interval_sum(row,vals0)
        remaining[index//3]-=hi
        lower=min(lo,lower)
    lower=min(lower,min(remaining))
    require(lower>0,'invalid basic response probabilities')
    return r,lower

def check(data):
    context=certify_bell(data)
    M,nf,rel,vals,*_=context
    C=chamber_planes(M,nf,data['normals'])
    # Geometric values use unmultiplied roots. Their precise intervals
    # are evaluated without a division by the squared efficiency.
    norms=[dot(v,v).approx().sqrt() for v in M]
    Y=positive_vertices(C,data['vertices'],[I(1)]*3+norms)
    ranks=Counter()
    least=SCALE
    for y,rec in zip(Y,data['vertices']):
        r,m=solve_vertex(y,rec,context)
        least=min(m,least)
        ranks[r]+=1
    print('Nonzero vertex transfer ranks',sorted(ranks.items()))
    require(len(C)==170 and ranks=={12:3,13:8,14:59,15:265},'equal chamber counts')
    print('Smallest positive joint response weight exceeds',F(least-1,SCALE))
    require(vals[1].lo>=F('0.81452950599499411931') and
            vals[1].hi<=F('0.81452950599499411932'),'cube root enclosure')
    return vals[1]


def one_perfect(data):
    """Same seven axes on Alice, unit efficiency at Bob in all directions."""
    # Work in mass 1/t, so the spins on the seven axes have target X y.
    # Here form indices 2,3 stand for 1 and sqrt(2), respectively.
    d=I(2).sqrt()
    values=[I(1)]*3+[d]
    g1={2:2*SQ-3}
    g2={2:-2*SQ,3:K(3)}
    g3={2:2+2*SQ/3,3:K(-2)}
    raw=[decode(s) for s in data['words']]
    orbits=all_orbits()
    W=[sorted({canon(tuple(a[abs(j)-1]*(1 if j>0 else -1) for j in g))
               for g in symmetries()}) for a in raw]
    require(len(raw)==8 and all(len(a)==7 for a in raw),'one-sided cube support')
    require(len(set(r[0] for r in W))==8 and all(orbits[r[0]]==r for r in W),'one-sided orbit')
    rows=[[int(sum(map(abs,a[:3]))==i) for a in raw] for i in (1,2,3)]
    rows.append([sum(map(abs,a[3:])) for a in raw])
    goals=[g1,g2,g3,{2:K(4)}]
    for i,r in zip((0,1,4,6),(F(2,25),F(7,25),F(11,25),F(13,50))):
        rows.append([int(j==i) for j in range(8)])
        goals.append({2:K(r)})
    forms=[linear(a,goals) for a in inverse(rows)]
    mass=[value(v,values) for v in forms]
    require(min(x.lo for x in mass)>0,'cube one-sided positivity')
    base=[sum(map(abs,a[:3])) for a in raw]
    Cform={2:2*SQ/3-1,3:K(1)}
    for row,goal in [([1]*8,Cform),(base,{2:K(3)}),(rows[3],{2:K(4)})]:
        require(not linear(row+[-1],forms+[goal]),'cube singles or mass')
    # For each word on the three coordinate axes, directly check the
    # pair-column and triple-column Bell test used in the note.
    pairs=[tuple(0 if j==i else sign[j] for j in range(3))
           for i in range(3) for sign in product((-1,1),repeat=3)]
    triples=list(product((-1,1),repeat=3))
    for a in product((-1,0,1),repeat=3):
        score=F(sum(abs(dot(a,s)) for s in pairs),len(pairs))
        score+=F(2,3)*F(sum(abs(dot(a,s)) for s in triples),len(triples))
        score-=F(sum(map(abs,a)),3)
        require(score==int(any(a)),'three-axis local test')
    C=value(Cform,values)
    t=1/C
    require(t.lo>=F('0.63738352502566372893') and t.hi<=F('0.63738352502566372894'),'one-sided cube root')
    pairs=sorted((s,i) for i,o in enumerate(W) for s in o)
    counts=list(map(len,W))
    require(len(pairs)==85,'one-sided word count')
    # A unit axis, a face diagonal and a body diagonal, plus chamber walls
    # and rational tangents. The plane-generation routine adds the latter
    # body diagonal automatically.
    planes=chamber_planes([[K(1),K(0),K(0)],[K(1),K(1),K(0)]],
                          [{2:K(1)},{3:K(1)}],data['normals'])
    print('Seven axes, one perfect detector, threshold',t.bounds(20))
    pts=positive_vertices(planes,data['vertices'],values)
    tally=Counter()
    least=SCALE
    for Y,(_,s,flips) in zip(pts,data['vertices']):
        ref=decode(s)
        require(len(ref)==len(pairs) and all(ref),'Bob must click')
        require(len(flips)==len(set(flips)) and all(0<=j<len(pairs) for j in flips),'flip index')
        base=[[0]*len(W) for _ in range(7)]
        for e,(a,j) in zip(ref,pairs):
            for i,z in enumerate(a):base[i][j]+=e*z
        residual=[]
        for v,r in zip(X,base):
            residual.append(linear([1]+[F(-x,m) for x,m in zip(r,counts)],
                                   [linear(v,Y)]+forms))
        matrix=[[-2*ref[j]*pairs[j][0][i] for j in flips] for i in range(7)]
        piv=independent_rows(matrix)
        inv=inverse([matrix[i] for i in piv])
        rhs=[residual[i] for i in piv]
        moves=[linear(a,rhs) for a in inv]
        for r,u in zip(matrix,residual):
            require(not linear(r+[-1],moves+[u]),'one-sided Bob equation')
        remaining=[bounds(mass[i])[0]//counts[i] for _,i in pairs]
        for j,u in zip(flips,moves):
            lo,hi=bounds(value(u,values))
            least=min(least,lo)
            remaining[j]-=hi
        least=min(least,min(remaining))
        tally[len(moves)]+=1
    require(least>0,'invalid one-sided response')
    print('Nonzero vertex flip ranks',sorted(tally.items()))
    require(len(planes)==37 and tally=={5:4,6:9,7:56},'perfect chamber counts')
    print('Least positive unnormalized response weight exceeds',F(least-1,SCALE))
    return t

