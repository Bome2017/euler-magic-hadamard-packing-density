"""Independent coverage and arithmetic replay for the stream from cover.cpp.
Use Python 3.10+ with assertions enabled. No optional packages."""
import sys
from collections import Counter
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'checkers'))
from frames import frame, reduced, p, dot, tr, mul, eye
if not __debug__:
    raise RuntimeError("assertions disabled")
T = reduced(frame(16))
assert T == reduced(frame(20))
axes = range(8)
small = range(4)
def canonical(x):
    return tuple(a*x[0] for a in x)
def delta(x):
    return tuple((i-j)//2 for i,j in zip(x[::2],x[1::2]))
def nonzero(rows):
    # Fraction-free row operations.
    a=list(rows)
    for j in small:
        k=next((k for k in range(j,4) if a[k][j]),None)
        if k is None: return False
        a[k],a[j]=a[j],a[k]
        for k in range(j+1,4):
            a[k]=[a[j][j]*x-a[k][j]*y for x,y in zip(a[k],a[j])]
    return True

# Independently count all bases by the multiplicities of the 40 lines in
# {-1,0,1}^4 minus zero modulo negation. A basis cannot repeat a line.
rows=list(product((1,-1),repeat=7))
rows=[(1,)+r for r in rows]
code={r:i for i,r in enumerate(rows)}
lines=Counter()
for row in rows:
    v=delta(row)
    if any(v): lines[min(v,tuple(-x for x in v))]+=1
assert len(lines)==40
total=sum(prod(lines[r] for r in base) for base in combinations(lines,4) if nonzero(base))

# Signed column maps preserving the four doubled Hadamard rows up to signs.
even=[x for x in product((1,-1),repeat=4) if x[0]==1 and prod(x)==1]
top={tuple(u for v in x for u in (v,v)) for x in even}
maps=[]
for perm in permutations(small):
    for flips in product((0,1),repeat=4):
        order=[2*perm[j//2]+((j+flips[j//2])%2) for j in axes]
        for signs in top:
            m=[code[canonical([signs[i]*x[j] for i,j in enumerate(order)])] for x in rows]
            assert len(set(m))==128 and {rows[m[code[x]]] for x in top}==top
            maps.append(m)

def orbit(X):
    base={canonical(row) for row in X}
    assert len(base)==8 and top<=base
    extras=base-top
    assert nonzero([delta(x) for x in extras])
    a,b,c,d=map(code.get,extras)
    images={tuple(sorted((m[a],m[b],m[c],m[d]))) for m in maps}
    return min(images),len(images)

def full_rank(A):
    # Rows as sparse polynomials, leading monomials as pivots.
    pivots={}
    for row in A:
        while row:
            i=min(row)
            if i not in pivots:
                inv=pow(row[i],-1,p)
                pivots[i]={j:v*inv%p for j,v in row.items()}
                break
            scale=row[i]
            for j,v in pivots[i].items():
                r=(row.get(j,0)-scale*v)%p
                if r: row[j]=r
                else: row.pop(j,None)
    return len(pivots)

def cross(x,y):
    return tuple((x[i-2]*y[i-1]-x[i-1]*y[i-2])%p for i in range(3))
def mix(a,x,b,y):
    return tuple((a*u+b*v)%p for u,v in zip(x,y))
def norm(x):
    t=pow(next(a for a in x if a%p),-1,p)
    return tuple(v*t%p for v in x)

def verify(X):
    Y=[mul(U,X) for U in T]
    def data(flip):
        # First column of observations keeps the actual sign of the cell.
        obs=[[M[i][i^flip] for M in [X]+Y] for i in axes]
        G=mul(tr(obs),obs)
        assert G[0][0]==8
        R=[[X[j][i^flip]*X[i][i^flip] for i in axes] for j in axes]
        F=[[R[j][i]-R[i][j] for j in axes] for i in axes]
        l=[v%p for v in G[0][1:]]
        assert l==[sum(F[i][j]*U[i][j] for i,j in combinations(axes,2))%p for U in T]
        return F,l,[[v%p for v in row[1:]] for row in G[1:]]
    F,d,D=data(0)
    G,a,A=data(1)
    # For each four-set check all three partitions. Collect all two-deletions covered.
    covered=set()
    for h in combinations(axes,4):
        i=h[0]
        for j in h[1:]:
            k,l=set(h)-{i,j}
            if F[i][j]*G[k][l]!=G[i][j]*F[k][l]:
                covered.update(combinations(sorted(set(axes)-set(h)),2))
                break
    assert len(covered)==28
    def mv(B,x): return [dot(r,x)%p for r in B]
    def q(B,x): return dot(x,mv(B,x))%p
    def f(x): return (q(D,x)*dot(a,x)-q(A,x)*dot(d,x))%p
    def grad(x):
        return mix(1,mix(2*dot(a,x),mv(D,x),q(D,x),a),
                   -1,mix(2*dot(d,x),mv(A,x),q(A,x),d))
    w=cross(d,a)
    assert w[2] and q(D,w)
    e=eye(3)
    mon=[(i,j) for i in range(3) for j in range(i,3)]
    g={(i,j):grad(e[i]) if i==j else mix(1,grad(mix(1,e[i],1,e[j])),
          -1,mix(1,grad(e[i]),1,grad(e[j]))) for i,j in mon}
    quartics=[{tuple(sorted(h+t)):g[h][i] for h in mon if g[h][i]}
              for t in mon for i in range(3)]
    assert full_rank(quartics)==15
    def star(x,y):
        if x==y:
            y=next(v for v in (cross(grad(x),z) for z in e) if any(cross(v,x)))
            assert dot(grad(x),y)%p==0
            u,v=f(y),-dot(grad(y),x)
        else:
            u,v=dot(grad(y),x),-dot(grad(x),y)
        z=norm(mix(u,x,v,y))
        assert f(z)==0
        return z
    O=norm(w)
    assert f(O)==0
    pts=[O,star(O,O)]
    for k in range(2,13):
        pts.append(star(star(pts[k//2],pts[(k+1)//2]),O))
    assert len(set(pts))==13

seen=set()
count=0
for line in sys.stdin:
    entries=list(map(int,line.split()))
    assert len(entries)==64 and set(entries)=={-1,1}
    X=[entries[j:j+8] for j in range(0,64,8)]
    name,size=orbit(X)
    assert name not in seen
    seen.add(name)
    count+=size
    verify(X)
assert count==total and total>0
print('PASS distinct orbits',len(seen),'sum of sizes',count,'independent basis count',total)
print('PASS all 28 deletions per block, strict pivot and chart, cubic derivative rank 15, 13 distinct points')
