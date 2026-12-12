"""Rebuild untruncated generators and lift the mixed block in integer arithmetic."""
from itertools import combinations
from math import isqrt
from pathlib import Path

p=1000000009
h=5510
A,B=3747**2-31400**2,2*3747*31400
L=p*h

def need(condition,msg):
    if not condition: raise ArithmeticError(msg)

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def tr(M):
    return list(zip(*M))

def mul(X,Y):
    c=tr(Y)
    return [[dot(row,v) for v in c] for row in X]

def eye(n,x=1):
    return [[x*int(i==j) for j in range(n)] for i in range(n)]

def block(*parts):
    R=eye(sum(map(len,parts)),0)
    i=0
    for part in parts:
        for j,row in enumerate(part): R[i+j][i:i+len(part)]=row
        i+=len(part)
    return R

def kron(x,y):
    return [[a*b for a in r for b in s] for r in x for s in y]

def negate(X):
    return [[-x for x in r] for r in X]

def relations(T,factor):
    n=len(T[0])
    for U in T:
        need(mul(U,U)==eye(n,-factor),'square')
        need(negate(U)==list(map(list,tr(U))),'skew')
    for U,V in combinations(T,2):
        need(mul(U,V)==negate(mul(V,U)),'anticommutation')

def generator_blocks():
    J=[[0,1],[-1,0]]
    I=eye(2)
    # Conventions JJJ, JIZ, JIX on the first two copies.
    octs=[kron(J,kron(J,J)),kron(J,kron(I,[[1,0],[0,-1]])),
          kron(J,kron(I,[[0,1],[1,0]]))]
    i=[[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]
    j=[[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]]
    quats=[i,j,mul(i,j)]
    for triple in (octs,quats): relations(triple,1)
    v=mul(octs[0],mul(octs[1],octs[2]))
    need(mul(v,v)==eye(8) and sum(v[i][i] for i in range(8))==0,'mixed chirality')
    need(mul(quats[0],mul(quats[1],quats[2]))==eye(4,-1),'quaternion chirality')
    return octs,quats

def numerator():
    # Recreate the four-dimensional orthogonal factor via two Householder reflections.
    def ref(v):
        return [[int(i==j)*dot(v,v)-2*x*y for j,y in enumerate(v)] for i,x in enumerate(v)]
    O4=mul(ref([1,3,5,9]),ref([2,-4,11,7]))
    need(all(t%4==0 for r in O4 for t in r),'integral O')
    O=[[t//4 for t in r] for r in O4]
    need(mul(O,tr(O))==eye(4,h*h),'O scale')
    need(A*A+B*B==p*p and all(p%t for t in range(2,isqrt(p)+1)),'p')
    col=[0,1,2,4,8,10,12,11,3,5,6,7,9,13,14,15]
    perm=[eye(16)[j] for j in col]
    rot=[r+s for r,s in zip(eye(4,A),eye(4,B))]+[r+s for r,s in zip(eye(4,B),eye(4,-A))]
    M=mul(block(mul(block(eye(4,h),O),rot),eye(8,L)),perm)
    need(mul(M,tr(M))==eye(16,L*L),'numerator')
    return M

def frame(n):
    need(n>=16 and n%4==0,'order')
    o,q=generator_blocks()
    G=[block(x,x,*([y]*((n-16)//4))) for x,y in zip(o,q)]
    relations(G,1)
    M=block(numerator(),eye(n-16,L))
    T=[mul(mul(M,U),tr(M)) for U in G]
    relations(T,L**4)
    need(all(U[i][j]%p==0 for U in T for i in range(n) for j in range(n) if i>=8 or j>=8),'support')
    return T

def reduced(T):
    return [[[v%p for v in row[:8]] for row in M[:8]] for M in T]

if __name__=='__main__':
    cells=reduced(frame(16))
    need(reduced(frame(20))==cells,'mixed extension')
    Path('blocks.dat').write_text(''.join(' '.join(map(str,row))+'\n' for M in cells for row in M))
    print('PASS exact signed generators, two volume signs on the first 8-block, Hamilton 4-block')
    print('PASS integral Gram scale, skewness, support, identical local reduction at 16 and 20')
