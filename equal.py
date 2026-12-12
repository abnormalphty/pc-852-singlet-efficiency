"""Exact finite-menu threshold. No solver or numerical linear algebra is used."""
from fractions import Fraction as F
from geometry import N, BLOCKS, gram, I, require, pair_orbits

def unpack(data, group):
    parts = pair_orbits(group)
    M = [[0]*N for _ in range(N)]
    D = [[0]*N for _ in range(N)]
    require(len(data['classes']) == len(parts), 'class count')
    for (i,j,positions,signs), (a,b,m,d) in zip(parts,data['classes']):
        require((a,b)==(i+1,j+1),'orbit representative')
        require(signs or m==0,'forced zero')
        for k,l in positions:
            M[k][l] = m*signs[k,l] if signs else 0
            D[k][l] = d
    u = [h for block,h in zip(BLOCKS,data['single']) for _ in block]
    require(len(u)==N,'one-body terms')
    return M,D,u,data['local'],parts

def inverse(matrix):
    n = len(matrix)
    require(n>0 and all(len(row)==n for row in matrix),'non-square matrix')
    A = [[F(v) for v in row]+[F(i==j) for j in range(n)]
         for i,row in enumerate(matrix)]
    for j in range(n):
        p = next((p for p in range(j,n) if A[p][j]),None)
        require(p is not None,'singular matrix')
        A[j], A[p] = A[p], A[j]
        t=A[j][j]
        A[j]=[v/t for v in A[j]]
        for i in range(n):
            if i!=j and A[i][j]:
                f=A[i][j]
                A[i]=[v-f*w for v,w in zip(A[i],A[j])]
    return [r[n:] for r in A]

def decode(s):
    require(len(s)==N,'word length')
    return [{'0':0,'+':1,'-':-1}[c] for c in s]

def finite_model(data, group):
    M,D,u,L,parts=unpack(data,group)
    # The oriented second output here is minus the physical output.
    Q=sum(len(pos)*(M[i][j]*gram(i,j)+D[i][j]) for i,j,pos,_ in parts)
    b=-sum(u)
    require(b>0 and L>0 and Q.lo>0,'positive root assumptions')
    from region import TESTS
    q,pa,pb,bound=TESTS[2]
    require(0<q<=Q.lo and (pa,pb,bound)==(b,b,L),'regional square Bell constants')
    require(b==192868411610446 and L==201837537501376 and
            Q.lo>=F('794628308553488.77358631119866') and
            Q.hi<=F('794628308553488.77358631119867'),'square coefficients')
    eta=((b+(b*b+Q*L).sqrt())/Q).enclose()
    require(0<eta.lo and eta.hi<1,'physical endpoint')
    print('Equal menu, Q =',Q.bounds(14),'b =',b,'L =',L)
    print('Equal threshold',eta.bounds(20))
    # 39 coordinates. Use normalization, 3 singles, 19 coincidence
    # coordinates and 12 off-diagonal spin coordinates. The other four
    # follow from diagonal signs and the Bell equality.
    signed = [(i,j,c,s) for i,j,c,s in parts if s and i!=j]
    require(len(signed)==13 and M[signed[0][0]][signed[0][1]]!=0,
            'the omitted moment must have nonzero coefficient')
    selection=signed[1:]
    cols=[]
    for aa,bb in data['mixture']:
        a,h=decode(aa),decode(bb)
        require(all(x*y>=0 for x,y in zip(a,h)),'a diagonal mismatch')
        score=sum((abs(a[i])+abs(h[i]))*u[i] for i in range(N))
        score+=sum(M[i][j]*a[i]*h[j]+D[i][j]*abs(a[i]*h[j])
                   for i in range(N) for j in range(N))
        require(score==L,'a strategy does not saturate')
        col=[1]+[sum(abs(a[i])+abs(h[i]) for i in t) for t in BLOCKS]
        col.extend(sum(abs(a[k]*h[l]) for k,l in c) for _,_,c,_ in parts)
        col.extend(sum(s[k,l]*a[k]*h[l] for k,l in c) for _,_,c,s in selection)
        cols.append(col)
    R=inverse(list(zip(*cols)))
    # All true targets lie in the intervals below. The exact weights are
    # defined by the inverse applied to the true (algebraic) targets.
    target=[I(1)]+[2*len(x)*eta for x in BLOCKS]
    target.extend(len(c)*eta*eta for _,_,c,_ in parts)
    target.extend(len(c)*eta*eta*gram(i,j) for i,j,c,_ in selection)
    require(len(target)==len(R)==35,'dimension mismatch')
    p=[sum(c*v for c,v in zip(row,target)).enclose(53) for row in R]
    require(all(v.lo>0 for v in p),'a weight was not certified positive')
    require(sum(p).lo<=1<=sum(p).hi,'normalization enclosure')
    print('Exact inverse: 35 x 35, every mixture weight positive.')
    print('Smallest mixture weight',min(p,key=lambda v:v.lo).bounds(17))
    # Redundant audit at every ordered pair in all 31 x 31 cells.
    # An independent global sign is implicit and eliminates odd marginals.
    total=[[0]*(2*N*N+N) for _ in p]
    for r,(aa,bb) in enumerate(data['mixture']):
        a,h=decode(aa),decode(bb)
        for g in group:
            x=[a[abs(i)-1]*(1 if i>0 else -1) for i in g]
            y=[h[abs(i)-1]*(1 if i>0 else -1) for i in g]
            for i in range(N):
                total[r][i]+=abs(x[i])+abs(y[i])
                for j in range(N):
                    k=N+i*N+j
                    total[r][k]+=x[i]*y[j]+y[i]*x[j]
                    total[r][k+N*N]+=abs(x[i]*y[j])+abs(y[i]*x[j])
    # Compare interval enclosures as a cross-check only. Exact agreement
    # follows from the nonsingular system plus the four identities above.
    def check(index,target):
        mult=[row[index] for row in total]
        z=sum(c*v for c,v in zip(mult,p))/(2*len(group))-target
        require(z.lo<=0<=z.hi and z.hi-z.lo<F(1,10**40),'orbit audit')
    for i in range(N):
        check(i,eta)
        for j in range(N):
            k=N+i*N+j
            check(k,eta*eta*gram(i,j))
            check(k+N*N,eta*eta)
    print('Cross-check: 961 ordered setting pairs, both moments and singles.')
    return eta
