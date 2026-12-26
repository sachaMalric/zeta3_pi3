# Th 3.3 : petits N (cas limites) + zone de transition, comparaison avec une formule candidate
import sys; sys.path.insert(0,'/home/user/zeta3_pi3')
from obstruction_general import dim_general, predicted, counts
def cand(N,s,M):
    n,no=counts(N); m=M+1; ne=n[0]+n[2]
    rk=min(2*n[0],m)+min(2*n[2],m)+2*min(no,m)+(s-2)*(min(ne,m)+min(no,m))
    return s*(N+1)-rk
bad=0;badc=0;tot=0
for s in (2,3,4):
  for N in range(1,20):
    for M in range(0,N+2):
      d=dim_general(N,s,M); pr=predicted(N,s,M); c=cand(N,s,M); tot+=1
      if pr is not None and pr!=d: bad+=1; print("ECART th", s,N,M,d,pr)
      if c!=d: badc+=1; print("cand!=", s,N,M,"dim",d,"cand",c, counts(N))
      if d==0: break
print("tot",tot,"ecarts th",bad,"ecarts cand",badc)
