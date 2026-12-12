"""Construct a representative from a sign Hadamard and the checked local stream.
Usage: python3 -B realize.py MATRIX BLOCKS > paired-representative.txt"""
import sys
from itertools import product,permutations
from math import prod

def need(ok):
    if not ok: raise ArithmeticError("representative check")
def canonical(v):
    return tuple(v[0]*x for x in v)
def extract(H):
    n=len(H)
    need(n>=16 and n%4==0 and all(len(r)==n and set(r)<={1,-1} for r in H))
    need(all(sum(x*y for x,y in zip(r,s))==0 for i,r in enumerate(H) for s in H[:i]))
    group={u:[] for u in product((1,-1),repeat=3)}
    for j in range(n):
        group[tuple(H[0][j]*r[j] for r in H[1:4])].append(j)
    parity=prod(max(group,key=lambda u:len(group[u])))
    cols=[j for u in group if prod(u)==parity for j in group[u][:2]]
    need(len(cols)==8)
    signs=[H[0][j] for j in cols]
    rows=[0,1,2,3]
    pivots={}
    for i in range(4,n):
        a=[H[i][j]*x for j,x in zip(cols,signs)]
        v=[x-y for x,y in zip(a[::2],a[1::2])]
        for k in range(4):
            if not v[k]: continue
            if k not in pivots:
                rows.append(i)
                pivots[k]=v
                break
            u=pivots[k]
            v=[u[k]*x-v[k]*y for x,y in zip(v,u)]
        if len(rows)==8: break
    need(len(rows)==8)
    return rows,cols,signs

def realize(H,blocks):
    n=len(H)
    rows,cols,signs=extract(H)
    orders={}
    for line in blocks:
        entries=list(map(int,line.split()))
        need(len(entries)==64)
        X=[entries[j:j+8] for j in range(0,64,8)]
        orders[frozenset(map(canonical,X))]=X
    for p in permutations(range(4)):
        for flips in product((0,1),repeat=4):
            order=[2*p[j//2]+((j+flips[j//2])%2) for j in range(8)]
            for z in product((1,-1),repeat=4):
                if z[0]!=1 or prod(z)!=1: continue
                C=[cols[t] for t in order]
                cs=[signs[t]*z[j//2] for j,t in enumerate(order)]
                def restrict(i): return [H[i][j]*s for j,s in zip(C,cs)]
                source={canonical(restrict(i)):i for i in rows}
                X=orders.get(frozenset(source))
                if X is None: continue
                R=[source[canonical(x)] for x in X]
                rs=[x[0]*restrict(i)[0] for x,i in zip(X,R)]
                R+=sorted(set(range(n))-set(R))
                C+=sorted(set(range(n))-set(C))
                need(sorted(R)==sorted(C)==list(range(n)))
                rs+=[1]*(n-8)
                cs+=[1]*(n-8)
                Y=[[u*H[i][j]*v for j,v in zip(C,cs)] for i,u in zip(R,rs)]
                need([r[:8] for r in Y[:8]]==X)
                return Y
    raise ArithmeticError('no certified orbit')
if __name__=='__main__':
    with open(sys.argv[1]) as f:
        n=int(f.readline())
        H=[list(map(int,r.split())) for r in f if r.strip()]
    need(len(H)==n)
    with open(sys.argv[2]) as f: Y=realize(H,f)
    print(n)
    for row in Y: print(*row)
