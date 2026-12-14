"""Q5 : croissance de la valuation 2-adique nette (v_2(D) - v_2(g)) du polynôme exact P(X) (../fq.py), en fonction de h,
nœuds entiers contre nœuds j - 3/4. Comparée au modèle des différences de nœuds :
  entiers : a_j^2 - a_k^2 = (j-k)(j+k)          v_2 = v_2(j-k) + v_2(j+k)  (>= 2 si j-k pair, 0 sinon)
  quarts  : a_j^2 - a_k^2 = (j-k)(2j+2k-3)/2    v_2 = v_2(j-k) - 1          (identité exacte)
Le modèle prédit un écart par paire de nœuds ; on compare l'écart mesuré à la somme sur les paires de l'écart du modèle."""
import sys, os, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from fq import run
from flint import fmpq

def v2(n):
    n = abs(n); k = 0
    while n and n % 2 == 0:
        n //= 2; k += 1
    return k

def net2(K, N, r, ss):
    P, h = run(K, N, r, fmpq(ss))
    cs = P.coeffs(); D = 1
    for c in cs: D = math.lcm(D, int(c.q))
    ints = [int(c.p) * (D // int(c.q)) for c in cs]; g = 0
    for v in ints: g = math.gcd(g, abs(v))
    return v2(D) - v2(g), h

print(" K  N r  h | net v2 entiers | net v2 quarts | écart/h^2 (x log 2) | modèle : écart par paires pôles-pôles /h^2")
for (K, N, r) in [(12, 2, 3), (16, 2, 3), (20, 4, 4), (24, 4, 4), (28, 4, 4), (32, 4, 4)]:
    e, h = net2(K, N, r, '0'); q, _ = net2(K, N, r, '3/4')
    poles = range(N + 1, K + 1)
    model = sum((v2(j - k) - 1) - (v2(j - k) + v2(j + k)) for j in poles for k in poles if j < k)
    print(f"{K:2d} {N:2d} {r} {h:2d} | {e:14d} | {q:13d} | {(q - e) * math.log(2) / h**2:+.3f}"
          f"              | {-model * math.log(2) / h**2:+.3f}", flush=True)
