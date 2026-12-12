def reach(M):
    R={(0,0)}
    for v in range(1,2*M,2):
        R|={(c+1,s+e*v) for c,s in R for e in (1,-1)}
    return R
bad=[]
for M in range(2,23):
    R=reach(M)
    if M>=2:
        for x in range(2,4*M-3,2):
            if (2,x) not in R: bad.append(('l2',M,x))
    if M>=4:
        for x in range(1,6*M-8,2):
            if (3,x) not in R: bad.append(('l3',M,x))
    for l in range(4,M+1):
        r=l*(2*M-l)-6
        for x in range(-r,r+1):
            if (x-l)%2==0 and (l,x) not in R: bad.append(('l',l,M,x))
print('failures',bad[:20],len(bad))
