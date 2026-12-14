"""Q3 : d'où viennent les dénominateurs e^{3,9N} du design lacunaire tordu (s = 2, r = 2) ?
Décomposition exacte de log(D/g) (forme primitive) par tranches de premiers, comparée à 3 log d_N (= 3N asymptotiquement).
v_p(D) = 3 pour un premier p dans ]N/2, N] signifie que le terme 1/p^3 des sommes partielles H_3 survit."""
import math
from sympy import primerange
from moteur import forms
from scan1 import design_tordu

def vp(n, p):
    n = abs(n); k = 0
    while n % p == 0: n //= p; k += 1
    return k

for n in (61, 121):
    roots, poles, N, L = design_tordu(n, 2, 2)
    C, re, im, par = forms(roots, poles, 2, True)
    vec = [C / 32, re / 3, im]
    D = 1
    for v in vec: D = math.lcm(D, int(v.q))
    ints = [int(v.p) * (D // int(v.q)) for v in vec]; g = 0
    for v in ints: g = math.gcd(g, abs(v))
    slices = [(2, 2), (3, int(N ** 0.5)), (int(N ** 0.5) + 1, N // 2), (N // 2 + 1, N), (N + 1, 10 * N)]
    print(f"N={N} L={L}: log(D/g)/N = {(math.log(D) - math.log(g)) / N:+.3f}   (3 log d_N / N = {3 * sum(math.log(p) * int(math.log(N) / math.log(p)) for p in primerange(2, N + 1)) / N:.3f})")
    for a, b in slices:
        ps = list(primerange(a, b + 1))
        net = sum((vp(D, p) - vp(g, p)) * math.log(p) for p in ps) / N
        full = sum(1 for p in ps if vp(D, p) == 3) if a > N // 2 else None
        print(f"   p dans [{a}, {b}] : net/N = {net:+.3f}" + (f"   ({full}/{len(ps)} premiers avec v_p(D) = 3)" if full is not None else ""))
