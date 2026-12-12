"""Exact one-perfect threshold when both parties use the same 31 axes."""
from fractions import Fraction as F
from itertools import product
from geometry import require, gram, N, BLOCKS, GRAM, I, act
from equal import inverse, decode

def directed(G):
    # Only simultaneous rotations here. No interchange of the parties.
    seen=set()
    classes={}
    for i,j in product(range(N),repeat=2):
        if (i,j) in seen:continue
        positions={}
        both=False
        for g in G:
            site=(abs(g[i])-1,abs(g[j])-1)
            s=1 if g[i]*g[j]>0 else -1
            if positions.setdefault(site,s)!=s:both=True
        require(not seen.intersection(positions),'directed class overlap')
        seen.update(positions)
        if both:
            require(GRAM[i][j]==(0,0),'zero-forcing stabilizer')
        elif i!=j:
            classes[i,j]=positions
    require(len(seen)==N*N and len(classes)==20,'directed off-diagonal classes')
    return classes

def raw(data,G):
    orbits=directed(G)
    M=[[0]*N for _ in range(N)]
    used=set()
    for i,j,c in data['nonzero']:
        key=(i-1,j-1)
        require(key in orbits and key not in used,'directed representative')
        used.add(key)
        for (a,b),s in orbits[key].items():M[a][b]=s*c
    p=[c for t,c in zip(BLOCKS,data['single']) for _ in t]
    require(len(p)==N and all(type(a)==int for r in M+[p] for a in r),'integer entries')
    return orbits,M,p,data['local']

def inputs(data,G):
    _,M,p,L=raw(data,G)
    # Adding d_j A_j B_j - d_j |A_j| does not change the target with
    # perfect Bob. It makes agreement the best reply on each clicked row.
    for j,row in enumerate(zip(*M)):
        d=sum(map(abs,row))
        require(d>0 and M[j][j]==0,'diagonal completion')
        M[j][j]=d
        p[j]-=d
    require(L==9702 and 4*sum(abs(x) for r in M+[p] for x in r)<2**63,
            'one-perfect square range')
    return [[L]]+M+[p]

def model(data,G):
    classes,M,p,L=raw(data,G)
    Q=sum((len(u)*M[i][j]*gram(i,j) for (i,j),u in classes.items()),I(sum(p)))
    require(Q.lo>=F('15361.011519470800972634') and Q.hi<=F('15361.011519470800972635'),
            'one-perfect square slope')
    eta=(L/Q).enclose()
    require(eta.lo>=F('0.63159903159386743257') and eta.hi<=F('0.63159903159386743258'),
            'one-perfect square threshold')
    # Raw scalar products are a+b phi. Each block pair has a common norm.
    sums=[tuple(sum(M[i][j]*GRAM[i][j][c] for i in A for j in B)
                for c in (0,1)) for A in BLOCKS for B in BLOCKS]
    require(sums==[(1560,9240),(6420,1980),(2820,7800),
                   (10500,2580),(0,5700),(270,2850),
                   (240,6720),(-2280,2280),(3540,2040)] and sum(p)==-9558,
            'raw sums for explicit radical formula')
    print('One-perfect square slope',Q.bounds(18),'threshold',eta.bounds(20))
    words=[(decode(s),decode(t)) for s,t in data['mixture']]
    cols=[]
    for a,b in words:
        require(all(b) and all(x*y>=0 for x,y in zip(a,b)),'perfect Bob or diagonal')
        score=sum(abs(x)*y for x,y in zip(a,p))
        score+=sum(a[i]*b[j]*M[i][j] for i in range(N) for j in range(N))
        require(score==L,'one-perfect pair not saturating')
        col=[sum(abs(a[i]) for i in u) for u in BLOCKS]
        col.extend(sum(s*a[i]*b[j] for (i,j),s in c.items()) for c in classes.values())
        cols.append(col)
    target=[len(u)*eta for u in BLOCKS]
    target.extend(len(c)*eta*gram(i,j) for (i,j),c in classes.items())
    require(len(target)==len(words)==23,'one-perfect matrix size')
    inv=inverse(list(zip(*cols)))
    probs=[sum(q*v for q,v in zip(row,target)).enclose(52) for row in inv]
    require(min(x.lo for x in probs)>F('0.00240066'),'one-perfect weight sign')
    # Normalization is an exact consequence of saturation and Q*eta=L.
    require(sum(probs).lo<=1<=sum(probs).hi,'sum enclosure')
    print('One-perfect square 23 positive weights, least',
          min(probs,key=lambda x:x.lo).bounds(17))
    # Reconstruct the individual correlations without orbit grouping.
    singles=[];pairs=[]
    for a,b in words:
        U=[act(g,a) for g in G]
        V=[act(g,b) for g in G]
        singles.append([sum(map(abs,z)) for z in zip(*U)])
        pairs.append([sum(x*y for x,y in zip(c,d)) for c in zip(*U) for d in zip(*V)])
    def test(row,t):
        delta=sum(c*v for c,v in zip(row,probs))/len(G)-t
        require(delta.lo<=0<=delta.hi and delta.hi-delta.lo<F(1,10**40),'directed audit')
    for row in zip(*singles):test(row,eta)
    for k,row in enumerate(zip(*pairs)):test(row,eta*gram(*divmod(k,N)))
    print('One-perfect square cross-check: all singles and 961 ordered pairs.')
    return eta
