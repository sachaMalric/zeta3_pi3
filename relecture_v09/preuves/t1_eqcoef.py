# Vérification numérique indépendante de (2.2) : somme directe vs formule.
import mpmath as mp, random
from fractions import Fraction as Fr
from math import comb, factorial
mp.mp.dps=30
random.seed(1)
N,s=5,3
c={(p,r):Fr(random.randint(-5,5),random.randint(1,4)) for p in range(N+1) for r in range(1,s+1)}
P=[Fr(random.randint(-3,3)) for _ in range(4)]
def FPbr(p,j):
    return sum(c[p,r]*sum(comb(d,r-j)*P[d]*Fr(-p)**(d-(r-j)) for d in range(r-j,len(P))) for r in range(j,s+1))
# Pi[FP]'(m) = sum_{p,j} [FP]_{p,j} * (-j) (m+p)^{-j-1}
coef={(p,j):FPbr(p,j) for p in range(N+1) for j in range(1,s+1)}
def term(m):
    return sum(mp.mpf(coef[p,j].numerator)/coef[p,j].denominator*(-j)*mp.mpf(m+p)**(-j-1) for (p,j) in coef)
# somme directe par blocs de 4 (convergence absolue en m^-2)
direct=mp.nsum(lambda q: sum((1j)**(4*int(q)+a)*term(4*int(q)+a) for a in range(1,5)) ,[0,mp.inf])
# formule
I=mp.mpc(0,1)
form=0
for k in range(2,s+2):
    S=sum((-I)**p*mp.mpf(coef[p,k-1].numerator)/coef[p,k-1].denominator for p in range(N+1))
    form+= -(k-1)*S*mp.polylog(k,I)
# rho : -(k-1) sum_p [..](-i)^p * (-sum_{u<=p} i^u u^-k)
rho=0
for k in range(2,s+2):
    for p in range(N+1):
        x=mp.mpf(coef[p,k-1].numerator)/coef[p,k-1].denominator
        rho+= -(k-1)*x*(-I)**p*(-sum(I**u*mp.mpf(u)**(-k) for u in range(1,p+1)))
print(direct); print(form+rho); print(abs(direct-form-rho))
print('Li3(i) check', mp.polylog(3,I), -3*mp.zeta(3)/32+I*mp.pi**3/32)
# somme directe via Lerch : sum_{m>=1} i^m (m+p)^{-k} = i*Phi(i,k,p+1)
direct2=0
for (p,j),x in coef.items():
    direct2+= mp.mpf(x.numerator)/x.denominator*(-j)*I*mp.lerchphi(I,j+1,p+1)
print('Lerch', direct2, abs(direct2-form-rho))
