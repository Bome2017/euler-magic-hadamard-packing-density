"""A fixed local certificate supporting two independent Hadamard halves."""
from itertools import combinations
from geometry import edge,det

def block():
    return [[(-1)**((i&j).bit_count()) for j in range(8)] for i in [0,4,1,5,2,6,3,7]]

def check(X):
    assert X==block()
    assert all(X[i][j]*X[i+1][j]*X[i][j+1]*X[i+1][j+1]==1
               for i in range(0,8,2) for j in range(0,8,2))
    E=list(combinations(range(8),2))
    vals=[edge(X,*e) for e in E]
    pairs=[(i,j) for i,j in combinations(range(28),2)
           if not set(E[i])&set(E[j]) and det(vals[i],vals[j])]
    assert all(any(not set(h)&set(E[i]+E[j]) for i,j in pairs) for h in E)
    for i,j in pairs:
        zero={i,j}
        while True:
            before=len(zero)
            for a,b in pairs:
                if a in zero and b in zero:
                    zero.update(t for t,e in enumerate(E) if not set(e)&set(E[a]+E[b]))
            if len(zero)==before:break
        if len(zero)==28:
            print('PASS generalized doubling block, 16 positive tiles, all deletions, propagation from',E[i],E[j])
            return
    raise ArithmeticError('propagation failure')

def arrange(B,C):
    """Labels for arbitrary Hadamard halves, with the certified first block."""
    m=len(B)
    assert m>=8 and len(C)==m and m%4==0
    def half(Z):
        assert all(len(r)==m and set(r)<={-1,1} for r in Z)
        assert all(sum(i*j for i,j in zip(x,y))==0 for x,y in combinations(Z,2))
        Q=[[x*y for x,y in zip(r,Z[0])] for r in Z]
        for s in (1,-1):
            W=Q[:3]+[[s*x for x in Q[3]]]+Q[4:]
            cols=list(zip(*W[:4]))
            order=list(zip(*block()[::2]))
            if all(v in cols for v in order[:4]):
                idx=[cols.index(v) for v in order[:4]]
                idx+=sorted(set(range(m))-set(idx))
                return [[r[j] for j in idx] for r in W]
        raise ArithmeticError('no local Walsh columns')
    L,R=half(B),half(C)
    X=[]
    for u,v in zip(L,R):
        for s in (1,-1):
            w=[s*x for x in v]
            X.append(u[:4]+w[:4]+u[4:]+w[4:])
    assert [r[:8] for r in X[:8]]==block()
    return X

def finite_window(X):
    """Direct rational test of the squared-entry formula at the endpoint."""
    from fractions import Fraction
    e=Fraction(1,200)
    n=len(X)
    t=e/((n*n-1)*(1+e))
    Z=[[None]*n for _ in range(n)]
    for i in range(0,n,2):
        a=n*(1+e)*(i+1)
        for j in range(0,n,2):
            b=(-1)**(j//2)*X[j][j+1]*X[j+1][j]*(2*((j//2)^1)+1)
            assert X[i][j]*X[i+1][j]*X[i][j+1]*X[i+1][j+1]==1
            for u in [i,i+1]:
                for v in [j,j+1]:
                    z=X[u][v]
                    Z[u][v]=(1+(-1)**u*t*a*z*X[u^1][v])*(1+(-1)**v*t*b*z*X[u][v^1])
    for k in [0,1]:assert sum(Z[i][i^k] for i in range(n))==n
    vals=sorted(v for row in Z for v in row)
    assert max(abs(x-1) for x in vals)<e
    assert min(y-x for x,y in zip(vals,vals[1:]))*(n*n-1)>2*e*(1-e)/(1+e)
    print('PASS generalized double order',n,'exact real squared entries at 1/200, paired sums and prescribed gap')

if __name__=='__main__':
    print(*(v for r in block() for v in r))
