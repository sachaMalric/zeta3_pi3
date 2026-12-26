# Lemme 5.5 et constantes c(f') de la prop. 5.7
from math import log, gcd
from sympy import primerange, factorint
def lcm_log(f, J):
    # log ppcm{f v + 1 : 0 <= v < J} par valuations maximales (exact)
    vmax = {}
    for v in range(J):
        for p, k in factorint(f*v+1).items():
            if vmax.get(p, 0) < k: vmax[p] = k
    return vmax, sum(k*log(p) for p, k in vmax.items())
def kp_formule(p, J):
    k = 0
    while True:
        q = p**(k+1); c = 1 if q % 4 == 1 else 3
        if c*q <= 4*J-3: k += 1
        else: return k
for J in [1, 2, 3, 7, 25, 100, 333]:
    vmax, _ = lcm_log(4, J)
    ok = all(vmax.get(p, 0) == kp_formule(p, J) for p in primerange(3, 4*J))
    print('(1) J=%d formule k_p exacte : %s' % (J, ok))
for J in [1000, 5000, 20000]:
    _, L = lcm_log(4, J); print('(2) J=%d log L_J/J = %.4f (8/3=%.4f)' % (J, L/J, 8/3))
def c(f): return f/sum(1 for u in range(1, f) if gcd(u, f) == 1)*sum(1/u for u in range(1, f) if gcd(u, f) == 1)
print('c(f) :', {f: round(c(f), 4) for f in [4, 8, 12, 16, 20, 24, 28, 36, 60]})
for f in [8, 12]:
    _, L = lcm_log(f, 20000); print('   f=%d J=20000 log/J=%.4f' % (f, L/20000))
# (3)
for J in [1000, 5000]:
    vals = set()
    for n in range(1, 4*J+1):
        if n % 2 == 1 or n % 4 == 0: vals.add(n)   # 4a, a dans Z u Z+1/4 u Z+3/4, 0<a<=J
    vmax = {}
    for n in vals:
        for p, k in factorint(n).items():
            vmax[p] = max(vmax.get(p, 0), k)
    print('(3) J=%d log ppcm(4a)/J = %.4f' % (J, sum(k*log(p) for p, k in vmax.items())/J))
