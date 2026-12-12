import sys,random,time
sys.path.insert(0,sys.argv[3] if len(sys.argv)>3 else '../../hadamard-euler-nonskew/quantitative')
import doubled
def syl(k):
    H=[[1]]
    for _ in range(k): H=[r+r for r in H]+[r+[-x for x in r] for r in H]
    return H
def paley(q):
    QR={(x*x)%q for x in range(1,q)}
    chi=lambda a:0 if a%q==0 else (1 if a%q in QR else -1)
    S=[[chi(j-i) for j in range(q)] for i in range(q)]
    H=[[1]+[1]*q]+[[-1]+[S[i][j]+(1 if i==j else 0) for j in range(q)] for i in range(q)]
    return H
def scramble(H,rng):
    m=len(H);P=list(range(m));Q=list(range(m));rng.shuffle(P);rng.shuffle(Q)
    rs=[rng.choice((1,-1)) for _ in range(m)];cs=[rng.choice((1,-1)) for _ in range(m)]
    return [[rs[i]*cs[j]*H[P[i]][Q[j]] for j in range(m)] for i in range(m)]
rng=random.Random(int(sys.argv[1]))
srcs={8:lambda:syl(3),12:lambda:paley(11),16:lambda:syl(4),20:lambda:paley(19),24:lambda:paley(23),32:lambda:paley(31)}
for m in [8,12,16,20,24,32]:
    for trial in range(int(sys.argv[2])):
        B=scramble(srcs[m](),rng);C=scramble(srcs[m](),rng)
        t=time.time()
        try:
            X=doubled.arrange(B,C)
        except ArithmeticError as e:
            print('m',m,'arrange failed',e);continue
        n=len(X)
        assert all(sum(a*b for a,b in zip(X[i],X[j]))==0 for i in range(n) for j in range(i))
        doubled.finite_window(X)
        print('  m',m,'n',n,'%.1fs'%(time.time()-t),flush=True)
