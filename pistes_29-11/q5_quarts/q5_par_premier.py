"""Q5 : où est perdu le contenu sur les quarts ? Valuations p-adiques, premier par premier, du dénominateur D et du
contenu g du polynôme exact P(X) = det(A + X B) (schéma de Hankel de Fauzan, ../fq.py), nœuds entiers (s=0) contre
nœuds j - 3/4 (s=3/4). Exact (calcul sur Q, factorisation par divisions). Observation sur un nombre fini de cas."""
import sys, os, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from fq import run
from flint import fmpq
from sympy import primerange

def vp(n, p):
    n = abs(n); k = 0
    while n % p == 0:
        n //= p; k += 1
    return k

for (K, N, r) in [(24, 4, 4), (28, 4, 4)]:
    res = {}
    for ss in ('0', '3/4'):
        P, h = run(K, N, r, fmpq(ss))
        cs = P.coeffs(); D = 1
        for c in cs: D = math.lcm(D, int(c.q))
        ints = [int(c.p) * (D // int(c.q)) for c in cs]; g = 0
        for v in ints: g = math.gcd(g, abs(v))
        res[ss] = (D, g, h)
    h = res['0'][2]
    print(f"K={K} N={N} r={r} h={h} : contributions (log p)*v_p / h^2")
    print("   p  |  entiers : v(D)  v(g)  net   |  quarts : v(D)  v(g)  net   | écart net")
    tot = {'0': 0.0, '3/4': 0.0}
    for p in primerange(2, K + 1):
        row = []
        for ss in ('0', '3/4'):
            D, g, _ = res[ss]
            a, b = vp(D, p), vp(g, p)
            row.append((a, b, (a - b) * math.log(p) / h**2))
            tot[ss] += (a - b) * math.log(p) / h**2
        print(f"  {p:3d} |  {row[0][0]:5d} {row[0][1]:5d} {row[0][2]:+6.3f}  |  {row[1][0]:5d} {row[1][1]:5d} {row[1][2]:+6.3f}  | {row[1][2]-row[0][2]:+6.3f}")
    print(f"  total p <= K : entiers {tot['0']:+.3f}, quarts {tot['3/4']:+.3f}\n", flush=True)
