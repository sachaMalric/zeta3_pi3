# référence : Ball/Apéry (poids 1, pôles entiers) avec la même mesure Q
from forms import *
import mpmath as mp, math
mp.mp.dps=1500
def lcmden(d):
    L=1
    for v in d.values(): L=L*v.denominator//math.gcd(L,v.denominator)
    return L
for n in [10,20,40,60]:
    A=ball_rivoal_pf(n,4,1)
    f=reduce_pi(weighted_sum(A,[1,1,1,1]))
    D=lcmden(f); G=0
    for v in f.values(): G=math.gcd(G,(v*D).numerator)
    L=abs(numeric(f,1500))
    print(n, "Q=",round((math.log(D)-math.log(G)+float(mp.log(L)))/n,3))
