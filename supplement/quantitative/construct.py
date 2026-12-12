"""Exact construction. Weights and slopes are doubled to use integers."""
import sys
from itertools import combinations
from pathlib import Path
from geometry import edge, plans, read, certify
from small import H

def label(m,k,x):
    """Find k distinct odd magnitudes among the first m with signed sum x."""
    assert 0<=k<=m and (k-x)%2==0
    if k<=3:
        from itertools import product
        for l in combinations(range(1,2*m,2),k):
            for s in product((1,-1),repeat=k):
                z=[i*j for i,j in zip(l,s)]
                if sum(z)==x:return z
        raise ValueError((m,k,x))
    if k==m:
        goal=(m*m+x)//2
        keep={0:[]}
        for i in range(1,2*m,2):
            for t,r in list(keep.items()):
                if t+i<=goal:keep[t+i]=r+[i]
        return [i if i in keep[goal] else -i for i in range(1,2*m,2)]
    a=(2*m-1)*(1 if x>=0 else -1)
    return [a]+label(m-1,k-1,x-a)

def aux(X):
    n=len(X)
    if n==12:
        from itertools import product
        def partitions(a):
            if not a:yield []
            for j in range(1,len(a)):
                for z in partitions(a[1:j]+a[j+1:]):yield [(a[0],a[j])]+z
        for a in product(*[range(i,i+2) for i in range(0,n,2)]):
            for mat in partitions(a):
                for signs in product((-1,1),repeat=3):
                    if sum(s*sum(edge(X,i,j)) for s,(i,j) in zip(signs,mat))==0:
                        return [(i,j,s) for s,(i,j) in zip(signs,mat)]
        raise ArithmeticError('order 12 auxiliary matching')
    path=[]
    v=0
    for i in range(8,n,4):
        w=sum(edge(X,i,i+2))
        s=-1 if w*v>0 else 1
        v+=s*w
        assert abs(v)<=2
        path.append((i,i+2,s))
    return path+plans(X)[-v]

def labels(m,k,R):
    S=k%2
    # T is the greatest integer of the right parity not above -(6mS+2R)/3.
    T=S+2*((-6*m*S-2*R-3*S)//6)
    twice_delta=-(6*m*S+2*R+3*T)
    assert 0<=twice_delta<6
    a=2*m-1
    C=[a]+label(m-1,k-1,S-a)
    if k==3:
        assert R>=0
        rem=T+a
        assert rem<=-2 and 1-rem<=2*m-5
        D=[-a,1,rem-1]
    else:
        D=[-a]+label(m-1,k-1,T+a)
    for z,t in ((C,S),(D,T)):
        assert sum(z)==t and len(set(map(abs,z)))==k and max(map(abs,z))==a
    return C,D,twice_delta

def tile(X,i,j):
    return X[i][j]*X[i+1][j]*X[i][j+1]*X[i+1][j+1]

def build(X):
    n=len(X)
    m=n//2
    assert m>=6 and m%2==0 and all(len(row)==n and set(row)<={1,-1} for row in X)
    assert all(sum(x*y for x,y in zip(r,s))==0 for i,r in enumerate(X) for s in X[:i])
    bad=[i for i in range(0,n,2) if tile(X,i,i)<0]
    good=[i for i in range(0,n,2) if i not in bad]
    k=len(bad)
    assert k>=3
    P=aux(X)
    assert sorted(v//2 for i,j,_ in P for v in (i,j))==list(range(m))
    assert sum(s*sum(edge(X,i,j)) for i,j,s in P)==0
    R=sum(s*edge(X,i,j)[0] for i,j,s in P)
    if (k==3 and R<0) or (k>=4 and (-6*m*(k%2)-2*R-3*(k%2))%6>3):
        P=[(i,j,-s) for i,j,s in P]
        R=-R
    C,D,delta=labels(m,k,R)
    if k==3:
        i,j=next((i,j) for i in bad for j in good if tile(X,i,j)<0)
        bad.remove(i);bad.insert(0,i)
        good.remove(j);good.insert(0,j)
    else:assert delta<=3
    A,B={},{}
    for i,r,s in zip(bad,C,D):
        A[i]=X[i][i]*X[i+1][i]*(6*m*r+(delta if r==2*m-1 else 0))
        B[i]=X[i][i]*X[i][i+1]*3*s
    odds=set(range(1,2*m,2))
    for i,r,s in zip(good,sorted(odds-set(map(abs,C))),sorted(odds-set(map(abs,D)),reverse=True)):
        A[i]=6*m*r
        B[i]=3*s
        if k==3 and i==good[0] and X[bad[0]][i]*X[bad[0]][i+1]*A[bad[0]]*X[bad[0]][i]*X[bad[0]+1][i]>0:
            B[i]*=-1
    L=[[0]*n for _ in X]
    M=[[0]*n for _ in X]
    for i in A:
        L[i][i+1],L[i+1][i]=A[i],-A[i]
        M[i][i+1],M[i+1][i]=B[i],-B[i]
    for i,j,s in P:L[i][j],L[j][i]=2*s,-2*s
    W=[[sum(L[i][k]*X[k][j]+X[i][k]*M[j][k] for k in range(n)) for j in range(n)] for i in range(n)]
    slopes=sorted(X[i][j]*W[i][j] for i in range(n) for j in range(n))
    assert min(b-a for a,b in zip(slopes,slopes[1:]))>=2
    assert max(map(abs,slopes))<=3*n*n-4
    for b in (0,1):assert sum(X[i][i^b]*W[i][i^b] for i in range(n))==0
    assert all(sum(X[i][k]*W[j][k]+W[i][k]*X[j][k] for k in range(n))==0
               for i in range(n) for j in range(n))
    return L,M,P

def realize(path,old,new):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'simultaneous'))
    import realize as base
    with open(path) as f:
        n=int(f.readline())
        X=[list(map(int,r.split())) for r in f if r.strip()]
        assert len(X)==n
    with open(old) as f:Y=base.realize(X,f)
    block=[r[:8] for r in Y[:8]]
    with open(old) as f,open(new) as g:
        T=next(read(t) for r,t in zip(f,g,strict=True) if read(r)==block)
    certify(T)
    for row in Y:row[1],row[2]=row[2],row[1]
    order=[r[:8] for r in Y[:8]]
    return [Y[order.index(r)] for r in T]+Y[8:]

if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    L,M,P=build(H)
    print('PASS order 12 auxiliary matching',P,'and exact tangent')
    if len(sys.argv)>1:
        X=realize(*sys.argv[1:4])
        L,M,P=build(X)
        print('PASS end-to-end order',len(X),'tangent, both diagonals, min gap and radius')
        if len(sys.argv)>4:
            import json
            with open(sys.argv[4],'w') as f:json.dump(dict(N=X,twice_left=L,twice_right=M,auxiliary=P),f)
