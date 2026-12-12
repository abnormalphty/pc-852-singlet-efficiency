"""Equal efficiencies with extra Bob labels. Certify the Bell threshold."""
from geometry import N, BLOCKS, VEC, require, I, axes, act, dot
from equal import decode
from fractions import Fraction as F

def inputs(data,G,short=False):
    p=[x for block,x in zip(BLOCKS,data['single']) for _ in block]
    V=data['seeds']
    require(len(p)==N and len(V)==(5 if short else 128) and all(len(v)==2*N+2 for v in V),
            'extended dimensions')
    require(0<data['start']<2**60 and len(V)<2**20,'extended input size')
    total=sum(map(abs,p))
    for row in V:
        q,o=row[-2:]
        size=sum(map(abs,row[:-2]))+abs(o)+abs(q-o)
        require(4*size<2**31,'signed 32-bit field guard')
        total+=len(G)*size
    require(4*total<2**63,'signed 64-bit sum guard')
    return [[data['start'],len(V)],p]+V

def menu(V,G):
    # For the last three seeds, the raw spin sums for each of the
    # equal-length blocks must all be parallel to a common axis.
    def mul(x,y):
        a,b=x
        c,d=y
        return (a*c+b*d, a*d+b*c+b*d)
    def parallel(x,y):
        return mul(dot(x,x),dot(y,y))==mul(dot(x,y),dot(x,y))
    counts=[]
    common=[]
    for row in V:
        v,d=row[:N],row[N:2*N]
        columns=set()
        for g in G:
            r=act(g,v)
            columns.add((min(r,tuple(-x for x in r)),tuple(d[abs(i)-1] for i in g)))
        counts.append(len(columns))
        if len(columns)>15:continue
        sums=[]
        for block in BLOCKS:
            sums.append([tuple(sum(v[i]*VEC[i][k][s] for i in block) for s in range(2))
                         for k in range(3)])
        targets=[i+1 for i,u in enumerate(VEC) if all(parallel(t,u) for t in sums)]
        require(len(targets)==1,'compact test axis match')
        common.extend(targets)
    require(counts==[30,30,15,10,6] and len(common)==3,'compact menu sizes')
    print('Compact column orbit sizes',counts,'last three on axes',common)

def verify(data,G,out,short=False):
    name='compact' if short else 'extended'
    require(out[0]==name and out[4]=='witness','missing extended witness')
    top=int(out[1])
    a=decode(out[5])
    _,p,*V=inputs(data,G,short)
    val=sum(abs(x)*y for x,y in zip(a,p))
    words=[act(g,a) for g in G]  # inverses run through the same group
    X=axes()
    Q=I(0)
    b=-sum(p)
    for row in V:
        v,d=row[:N],row[N:2*N]
        q=row[-2]
        z=[sum(x*y for x,y in zip(v,u)) for u in zip(*X)]
        length=sum(t*t for t in z).sqrt()
        require(length.lo>0,'extension direction undefined')
        Q+=len(G)*(length+sum(d))
        b-=len(G)*q
        for s in words:
            spin=sum(x*y for x,y in zip(v,s))
            click=sum(x*abs(y) for x,y in zip(d,s))
            val+=max(0,abs(spin)+click+q)
    require(val==top and top>data['start'],'extended witness failed')
    require(top==data['local'],'extended local maximum')
    require(b>0 and Q.lo>0,'extended positive root')
    r=(b+(b*b+4*Q*top).sqrt())/(2*Q)
    print(name.title(),'Q =',Q.bounds(16),'b =',b,'L =',top)
    print('Equal',name,'threshold',r.bounds(20))
    excess=16*Q/25-F(4*b,5)-top
    print('Violation at equal efficiency 4/5',excess.bounds(9))
    if short:
        menu(V,G)
        require((-sum(p),b+sum(p),top)==(86400,88020,113968),'compact constants')
        require(Q.lo>=F('396139.165401247001706') and Q.hi<=F('396139.165401247001707'),
                'compact score')
        require(r.lo>=F('0.79994543558811774299') and r.hi<=F('0.79994543558811774300')
                and excess.lo>F('25.065856798'),'compact violation')
        return r
    require(r.lo>=F('0.79921989995486468113') and r.hi<=F('0.79921989995486468114'),
            'extended threshold')
    require(-sum(p)==20468361072 and b+sum(p)==20545003620 and top==23687403600,
            'two-arm test constants')
    require(Q.lo>=F('88400601766.7407181430149639') and
            Q.hi<=F('88400601766.7407181430149640'),'two-arm slope')
    from region import TESTS
    q,pa,pb,bound=TESTS[1]
    require(0<q<=Q.lo and (pa,pb,bound)==(-sum(p),b+sum(p),top),
            'regional extended Bell constants')
    require(excess.lo>78000000,'4/5 check')
    return r
