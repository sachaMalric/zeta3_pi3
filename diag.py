"""Diagnostic : d'où vient le gain de Hankel ? Compare log den(P) à K*log(D_entrées) et log|P| à K*log|forme|."""
from forms import *
from hankel import poly_det, entries as entB, build_test, parity_e
import hankel_apery as HA
import mpmath as mp, math
mp.mp.dps=3000
def lcmden_list(vals):
    L=1
    for v in vals: L=L*v.denominator//math.gcd(L,v.denominator)
    return L
def stats(A,B,theta,K):
    P=poly_det(A,B); den=lcmden_list(P); cont=0
    for c in P: cont=math.gcd(cont,int(c*den))
    val=sum(mp.mpf(c.numerator)/c.denominator*theta**d for d,c in enumerate(P))
    Dent=lcmden_list([x for row in A+B for x in row])
    return math.log(den)-math.log(cont), K*math.log(Dent), float(mp.log(abs(val)))
n=20
for K in [4,8,12]:
    a=4; Z=min((a*(n+1)-3-4*(K-1))//2,n)
    ent=HA.entries(n,a,Z,K)
    A=[[ent[i+j].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    B=[[ent[i+j].get('zeta(3)',Fr(0)) for j in range(K)] for i in range(K)]
    ld,lD,lv=stats(A,B,mp.zeta(3),K)
    print(f"Apéry   n={n} K={K}: log den(P)={ld:8.1f}  K*log D(entrées)={lD:8.1f}  économie={lD-ld:8.1f}  log|P(θ*)|={lv:8.1f}")
for K in [4,8,12]:
    e=parity_e('z3/pi3',n); a=4; Z=(a*(n+1)-2-e-4*(K-1))//2
    ent=entB(n,a,e,Z,K); A,B=build_test('z3/pi3',ent,K)
    ld,lD,lv=stats(A,B,mp.zeta(3)/mp.pi**3,K)
    print(f"z3/pi3  n={n} K={K}: log den(P)={ld:8.1f}  K*log D(entrées)={lD:8.1f}  économie={lD-ld:8.1f}  log|P(θ*)|={lv:8.1f}")
