"""Q3, minoration des dénominateurs : vérification du critère (Lemme Q3.2 de bilan_q3.md).
Pour un design tordu lacunaire (pôles pairs 0..N, zéros entiers), et p premier dans ]N/2, N] :
  v_p(dénominateur de la forme primitive) = s+1   <=>   p ne divise pas T_p := sum_{q pôle, q >= p} eps_q c_{q,s}  (ordre maximal s).
On calcule T_p mod p et v_p(D/g) exactement, et on compte les p ne divisant pas T_p."""
import math
from sympy import primerange
from moteur import forms, partial_fractions
from scan1 import design_tordu

def vp(n, p):
    n = abs(n); k = 0
    while n and n % p == 0: n //= p; k += 1
    return k

for (n, s, r) in [(61, 2, 2), (121, 2, 2), (181, 2, 2), (61, 3, 2), (91, 3, 3)]:
    roots, poles, N, L = design_tordu(n, s, r)
    pf = partial_fractions(roots, poles, s)
    C, re, im, par = forms(roots, poles, s, True)
    vec = [C / 32, re / 3, im]; D = 1
    for v in vec: D = math.lcm(D, int(v.q))
    ints = [int(v.p) * (D // int(v.q)) for v in vec]; g = 0
    for v in ints: g = math.gcd(g, abs(v))
    ps = list(primerange(N // 2 + 1, N + 1)); ok = acc = bad = 0
    for p in ps:
        T = sum((1 if q % 4 == 0 else -1) * pf[q][s - 1] for q in poles if q >= p)
        assert vp(int(T.q), p) == 0            # T_p est p-entier (Lemme Q3.2 (a))
        nondiv = vp(int(T.p), p) == 0
        full = (vp(D, p) - vp(g, p)) == s + 1
        ok += (nondiv == full); acc += nondiv
    print(f"s={s} r={r} N={N}: {len(ps)} premiers dans ]N/2,N] ; valuation maximale s+1 ; critère exact dans {ok}/{len(ps)} cas ; p ne divise pas T_p : {acc}/{len(ps)}", flush=True)
