"""Order 12. The paired representative and frame are from the pinned skew certificate."""
from itertools import combinations
from math import isqrt
from random import Random
from geometry import edge
H=[[1 if x=='+' else -1 for x in line] for line in """
++++++++++++
-++++++-----
--+++---+-++
---+++-+-++-
----+++-++-+
--+--++++-+-
--++--++-+-+
-++-+--+++--
-+-+--+-+++-
-++--+---+++
-+--+-++--++
-+-+-+-++--+
""".split()]
I=[[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]
J=[[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]]
V=range(12)
E=list(combinations(V,2))
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def mul(A,B):return [[dot(u,v) for v in zip(*B)] for u in A]
def tr(A):return list(zip(*A))
def diag(t):return [[t*int(i==j) for j in V] for i in V]
def refl(v):return [[dot(v,v)*(i==j)-2*v[i]*v[j] for j in V] for i in V]
def rot(P,K):return mul(mul(P,K),tr(P))
def cross(u,v):return [u[i-2]*v[i-1]-u[i-1]*v[i-2] for i in range(3)]
T=[[[R[i%4][j%4]*(i//4==j//4) for j in V] for i in V] for R in (I,J,mul(I,J))]

def propagate():
    values=[edge(H,i,j) for i,j in E]
    def independent(i,j):
        u,v=values[i],values[j]
        return not set(E[i])&set(E[j]) and u[0]*v[1]!=u[1]*v[0]
    assert independent(0,22)
    zero={0,22}
    while True:
        before=len(zero)
        for i,j in combinations(sorted(zero),2):
            if independent(i,j):
                zero.update(k for k,e in enumerate(E) if not set(e)&set(E[i]+E[j]))
        if len(zero)==before:break
    assert len(zero)==66
    print("PASS order 12 disjoint triple propagation on 66 edges")

def rank_test():
    # Every product lifts to a positive scalar times a real special orthogonal matrix.
    rng=Random(712330)
    pivots={}
    for it in range(96):
        P=diag(1)
        for step in range(6):
            v=[rng.randrange(101) for _ in V]
            while not dot(v,v)%101:v=[rng.randrange(101) for _ in V]
            P=[[a%101 for a in row] for row in mul(refl(v),P)]
        U=[rot(P,K) for K in T]
        d,a=([sum(edge(H,i,j)[b]*K[i][j] for i,j in E) for K in U] for b in (0,1))
        w=cross(d,a)
        r=[dot(w,[K[i][j] for K in U])%101 for i,j in E]
        for k in range(len(r)):
            if not r[k]:continue
            if k not in pivots:
                pivots[k]=[a*pow(r[k],-1,101)%101 for a in r]
                break
            r=[(x-r[k]*y)%101 for x,y in zip(r,pivots[k])]
    assert len(pivots)==64
    print('PASS order 12 tangent span 64 mod 101')

def arithmetic():
    p=1000000007
    assert all(p%d for d in range(2,isqrt(p)+1))
    P=mul(refl([3,5,8,-13,11,7,1,-4,14,-9,15,17]),refl([2,-1,6,3,8,-15,5,9,21,1,-11,12]))
    h=dot(P[0],P[0])
    assert mul(P,tr(P))==diag(h) and mul(H,tr(H))==diag(12)
    U=[rot(P,K) for K in T]
    for j,K in enumerate(U):
        assert mul(K,K)==diag(-h*h) and all(K[i][l]==-K[l][i] for i in V for l in V)
        for L in U[:j]:assert mul(K,L)==[[-x for x in row] for row in mul(L,K)]
    mats=[H]+[mul(K,H) for K in U]
    def data(b):
        obs=[[M[i][i^b] for M in mats] for i in V]
        D=mul(tr(obs),obs)
        assert D[0][0]==12
        return D[0][1:],[[D[i][j]-12*h*h*(i==j) for j in (1,2,3)] for i in (1,2,3)]
    d,D=data(0)
    a,A=data(1)
    def mv(Q,x):return [dot(r,x) for r in Q]
    def q(Q,x):return dot(mv(Q,x),x)
    def f(x):return (q(D,x)*dot(a,x)-q(A,x)*dot(d,x))%p
    def grad(x):
        return [ (2*dot(a,x)*u+q(D,x)*s-2*dot(d,x)*v-q(A,x)*t)%p
                 for u,s,v,t in zip(mv(D,x),a,mv(A,x),d)]
    def norm(x):
        h=pow(next(i for i in x if i%p),-1,p)
        return tuple(t*h%p for t in x)
    O=norm(cross(d,a))
    assert q(D,O)%p and f(O)==0
    # Check the 15 degree-four monomials are in the Jacobian ideal.
    basis=[[int(i==j) for i in range(3)] for j in range(3)]
    m2=[(i,j) for i in range(3) for j in range(i,3)]
    pivots={}
    for k in range(3):
        for m in m2:
            row={}
            for i,j in m2:
                z=grad(basis[i])[k]
                if i!=j:z=grad([x+y for x,y in zip(basis[i],basis[j])])[k]-z-grad(basis[j])[k]
                if z%p:row[tuple(sorted((i,j)+m))]=z%p
            while row:
                i=min(row)
                if i not in pivots:
                    pivots[i]={j:(v*pow(row[i],-1,p))%p for j,v in row.items()}
                    break
                t=row[i]
                for j,v in pivots[i].items():
                    z=(row.get(j,0)-t*v)%p
                    if z:row[j]=z
                    else:row.pop(j,None)
    assert len(pivots)==15
    def star(x,y):
        if x==y:
            y=next(v for v in (cross(grad(x),e) for e in basis) if any(z%p for z in cross(x,v)))
            s,t=f(y),-dot(grad(y),x)
        else:s,t=dot(grad(y),x),-dot(grad(x),y)
        u=norm([s*i+t*j for i,j in zip(x,y)])
        assert f(u)==0
        return u
    R=star(O,O)
    pts=[O,R]
    for i in range(2,13):pts.append(star(star(pts[-1],R),O))
    assert len(set(pts))==13
    print('PASS order 12 smooth cubic, chart, 13 distinct points')
if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    arithmetic()
    propagate()
    rank_test()
