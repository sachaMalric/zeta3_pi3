# Rôle de l'hypothèse de décroissance : Kmax (Hankel, M=2K-2) avec et sans décroissance.
import lib
def system(N,s,M,target,dec):
    rows=lib.target_rows(N,s,[lib.monomial(e) for e in range(M+1)],target)
    if dec: rows+=lib.dec_rows(N,s,M)
    return rows
for target in ['z3pi3','catalan']:
  for s in [2,3,4]:
    for N in [12,16,24]:
        res=[]
        for dec in [True,False]:
            nc=s*(N+1);K=1
            while lib.rank(system(N,s,2*K-2,target,dec),nc)<nc: K+=1
            res.append(K-1)
        print(target,'s',s,'N',N,'Kmax avec dec',res[0],'sans dec',res[1])
