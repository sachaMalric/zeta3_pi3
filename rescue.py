"""Le déterminant de Hankel peut-il sauver une famille de base qui échoue ?
On affaiblit volontairement Apéry/Ball (moins de zéros Z = alpha*n) et on compare Q de base (K=1) et Phi/n^2 (K grand)."""
from forms import *
from hankel import poly_det
import hankel_apery as HA
import mpmath as mp, math, sys
mp.mp.dps=3000
z3=mp.zeta(3)
def phi(n,Z,K):
    ent=HA.entries(n,4,Z,K)
    A=[[ent[i+j].get('1',Fr(0)) for j in range(K)] for i in range(K)]
    B=[[ent[i+j].get('zeta(3)',Fr(0)) for j in range(K)] for i in range(K)]
    P=poly_det(A,B); den=1
    for c in P: den=den*c.denominator//math.gcd(den,c.denominator)
    cont=0
    for c in P: cont=math.gcd(cont,int(c*den))
    val=sum(mp.mpf(c.numerator)/c.denominator*z3**d for d,c in enumerate(P))
    return math.log(den)-math.log(cont)+float(mp.log(abs(val)))
n=int(sys.argv[1])
for alpha in [0.0,0.25,0.5,0.75,1.0]:
    Z=int(alpha*n)
    Kmax=(4*(n+1)-3-2*Z)//4+1
    K=min(Kmax,n)
    q=phi(n,Z,1)/n
    h=phi(n,Z,K)/n**2
    print(f"n={n} Z={Z:2d} (alpha={alpha})  Q_base={q:+.3f}/n   Hankel K={K}: Phi/n^2={h:+.3f}",flush=True)
