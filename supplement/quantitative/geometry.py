"""Check changed blocks against the complete baseline stream, and compute ranks."""
import sys
from pathlib import Path
from itertools import combinations,product
from runpy import run_path

def edge(X,i,j):
    return tuple((X[i][i^b]*X[j][i^b]-X[j][j^b]*X[i][j^b])//2 for b in (0,1))

def det(u,v):return u[0]*v[1]-u[1]*v[0]

def plans(X):
    choices={}
    for a,b,c,d in product((0,1),(2,3),(4,5),(6,7)):
        for u,v,w in ((b,c,d),(c,b,d),(d,b,c)):
            for r,s in product((1,-1),repeat=2):
                t=r*sum(edge(X,a,u))+s*sum(edge(X,v,w))
                choices[t]=[(a,u,r),(v,w,s)]
    return choices

def certify(X):
    bad={i for i in range(0,8,2) if edge(X,i,i+1)[0]}
    assert len(bad)>=3
    if len(bad)==3:
        assert any(X[i][j]*X[i+1][j]*X[i][j+1]*X[i+1][j+1]<0
                   for i in bad for j in set(range(0,8,2))-bad)
    assert set(range(-2,3))<=plans(X).keys()
    edges=list(combinations(range(8),2))
    E=[edge(X,*e) for e in edges]
    pairs=[(i,j) for i,j in combinations(range(28),2) if not set(edges[i])&set(edges[j]) and det(E[i],E[j])]
    assert all(any(a not in edges[i]+edges[j] for i,j in pairs) for a in range(8))
    # Column k of the equations is the k-th entry of the unknown two-form Z.
    pivots={}
    for i,j in pairs:
        for k in range(28):
            if set(edges[k])&set(edges[i]+edges[j]): continue
            row={i:det(E[j],E[k]),j:det(E[k],E[i]),k:det(E[i],E[j])}
            row={t:x%101 for t,x in row.items() if x}
            while row:
                t=min(row)
                if t not in pivots:
                    inv=pow(row[t],-1,101)
                    pivots[t]={b:x*inv%101 for b,x in row.items()}
                    break
                x=row[t]
                for b,v in pivots[t].items():
                    y=(row.get(b,0)-x*v)%101
                    if y:row[b]=y
                    else:row.pop(b,None)
            if len(pivots)==26:return
    raise ArithmeticError('insufficient rank')

def read(line):
    u=list(map(int,line.split()))
    assert len(u)==64 and set(u)=={-1,1}
    return [u[i:i+8] for i in range(0,64,8)]

def main():
    if not __debug__: raise ValueError('enable assertions')
    source=Path(__file__).resolve().parents[1]/'simultaneous'/'verify.py'
    with open(sys.argv[1]) as f:
        saved=sys.stdin
        sys.stdin=f
        try: test=run_path(str(source))
        finally: sys.stdin=saved
    if len(sys.argv)>3:
        import doubled
        with open(sys.argv[3]) as f:X=read(f.read())
        doubled.check(X)
        test['verify'](X)
        print('PASS generalized doubling elliptic replay')
        from small import H
        doubled.finite_window(doubled.arrange(H,H[1:]+H[:1]))
    with open(sys.argv[1]) as old,open(sys.argv[2]) as new:
        n=0
        for l,r in zip(old,new,strict=True):
            X,Y=read(l),read(r)
            for row in X: row[1],row[2]=row[2],row[1]
            assert sorted(X)==sorted(Y)
            certify(Y)
            test['verify'](Y)
            n+=1
        assert n==len(test['seen'])
    print('PASS',n,'reordered blocks: rank 26 mod 101, deletion, auxiliary signs, marked tiles and elliptic replay')
if __name__=='__main__':main()
