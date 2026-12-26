import lib
def system(N,s,M,target,dec=True):
    Ps=[lib.monomial(e) for e in range(M+1)]
    rows=lib.target_rows(N,s,Ps,target)
    if dec: rows+=lib.dec_rows(N,s,M)
    return rows
# mixte : Kmax = max K avec dim(M=K-1) >= K
for target in ['z3pi3','catalan']:
  for s in [2,3]:
    for N in [8,12,16,20]:
        nc=s*(N+1); K=1; best=0
        while K<=nc:
            d=nc-lib.rank(system(N,s,K-1,target),nc)
            if d>=K: best=K
            if d==0: break
            K+=1
        print(target,'s',s,'N',N,'Kmax mixte',best,'floor s(N+1)/(2s+1)=',(s*(N+1))//(2*s+1))
# zeta(3) seul, s=2, N=24
N=24;s=2;nc=s*(N+1);K=1
while True:
    if lib.rank(system(N,s,2*K-2,'z3'),nc)==nc: break
    K+=1
print('z3 seul Kmax N=24 s=2 :',K-1)
for s in [3,4]:
    K=1
    while True:
        if lib.rank(system(N,s,2*K-2,'z3'),s*(N+1))==s*(N+1): break
        K+=1
    print('z3 seul Kmax N=24 s=',s,K-1)
