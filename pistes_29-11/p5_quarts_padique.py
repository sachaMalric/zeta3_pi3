"""
Piste Q5 : dénominateurs sur le réseau des quarts. Y a-t-il des compensations entre nœuds (type lemme de Zudilin) ?

Famille : déterminant de Hankel de Fauzan (mesure positive de poids 3), script fq.py (copie de zeta3_pistes/fq.py),
nœuds a_j = j - s (s = 0 : entiers, cible zeta(3) ; s = 3/4 : nœuds 1/4, 5/4, ..., cible zeta(3,1/4) = 28 zeta(3) + pi^3).
P(X) = det(A + X B) dans Q[X] est calculé EXACTEMENT. On note D = ppcm des dénominateurs des coefficients et g le pgcd des
numérateurs après mise au dénominateur commun ; la normalisation arithmétique vaut log D - log g.
On décompose log D et log g premier par premier, en classes :
  « petits » p <= K (présents pour les deux réseaux),
  p = 1 mod 4 dans (K, 4K]  et  p = 3 mod 4 dans (K, 4K/3]  (n'apparaissent dans ppcm{4v+1} que sur les quarts),
  p = 3 mod 4 dans (4K/3, 4K] (absents de ppcm{4v+1 : v < K} par le lemme 6.1(1)), autres.
Tout est exact (factorisation par divisions successives). Observation sur un nombre fini de paramètres, pas une preuve.
"""
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fq import run
from flint import fmpq, fmpz
from sympy import primerange

def valuations(n, primes):
    v = {}
    n = abs(n)
    for p in primes:
        if n == 1:
            break
        k = 0
        while n % p == 0:
            n //= p; k += 1
        if k:
            v[p] = k
    return v, n

def classe(p, K):
    if p <= K:
        return 'p<=K'
    if p % 4 == 1 and p <= 4 * K:
        return 'p=1(4),K<p<=4K'
    if p % 4 == 3 and 3 * p <= 4 * K:
        return 'p=3(4),K<p<=4K/3'
    if p % 4 == 3 and p <= 4 * K:
        return 'p=3(4),4K/3<p<=4K'
    return 'autres'

for (K, N, r) in [(16, 2, 3), (24, 4, 4), (28, 4, 4)]:
    for ss in ('0', '3/4'):
        P, h = run(K, N, r, fmpq(ss))
        cs = P.coeffs()
        D = 1
        for c in cs:
            D = math.lcm(D, int(c.q))
        ints = [int(c.p) * (D // int(c.q)) for c in cs]
        g = 0
        for v in ints:
            g = math.gcd(g, abs(v))
        primes = list(primerange(2, 200 * K))
        vD, restD = valuations(D, primes)
        vg, restg = valuations(g, primes)
        tab = {}
        for p in set(vD) | set(vg):
            c = classe(p, K)
            a, b = tab.get(c, (0.0, 0.0))
            tab[c] = (a + vD.get(p, 0) * math.log(p), b + vg.get(p, 0) * math.log(p))
        print(f"s={ss:3s} K={K} N={N} r={r} h={h}: (log D - log g)/h^2 = {(math.log(D) - math.log(g)) / h**2:+.3f}"
              f"   [reste non factorisé : D {restD > 1}, g {restg > 1}]")
        for c in ['p<=K', 'p=1(4),K<p<=4K', 'p=3(4),K<p<=4K/3', 'p=3(4),4K/3<p<=4K', 'autres']:
            a, b = tab.get(c, (0.0, 0.0))
            print(f"      {c:20s}  log D/h^2 = {a / h**2:7.3f}   log g/h^2 = {b / h**2:7.3f}   net = {(a - b) / h**2:+7.3f}")
        sys.stdout.flush()
