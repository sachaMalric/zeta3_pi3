# Théorème 3.3 : rang du système (z3pi3) vs prédictions ; max M avec solution non nulle ; zone grise.
import lib, sys
def system(N,s,M,target='z3pi3',dec=True):
    Ps=[lib.monomial(e) for e in range(M+1)]
    rows=lib.target_rows(N,s,Ps,target)
    if dec: rows+=lib.dec_rows(N,s,M)
    return rows
bad=[]; maxM={}
for s in [2,3,4,5]:
    for N in range(1,31):
        n=lib.counts(N); no=n[1]+n[3]; mm=min(2*n[0],2*n[2],no); mp_=max(2*n[0],2*n[2],no)
        nc=s*(N+1); last=None
        for M in range(0,mp_+1):
            rows=system(N,s,M); rk=lib.rank(rows,nc); dim=nc-rk; neq=len(rows)
            assert neq==2*s*(M+1)
            if M+1<=mm and rk!=neq: bad.append(('indep',s,N,M,rk,neq))
            if M+1>=mp_ and dim!=0: bad.append(('nul',s,N,M,dim))
            if dim>0: last=M
            if mm<M+1<mp_: print('gris',s,N,M,'dim',dim,'naif',nc-neq)
        maxM[(s,N)]=last
        if last is not None and last> N/2: bad.append(('M>N/2',s,N,last))
print('anomalies',bad)
print('max M (s=2):',[(N,maxM[(2,N)]) for N in range(1,31)])
print('max M egal pour tous s ?', all(maxM[(s,N)]==maxM[(2,N)] for s in [3,4,5] for N in range(1,31)))
