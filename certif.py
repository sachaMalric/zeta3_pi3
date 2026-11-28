"""
Encadrements RIGOUREUX (arithmétique d'intervalles de mpmath, arrondis dirigés) pour les marges citées dans la note.
 - π : constante d'intervalle de mpmath (iv.pi).
 - ζ(3) : série alternée d'Apéry ζ(3) = (5/2) Σ_{n≥1} (−1)^{n+1} / (n³ C(2n,n)) ; les termes décroissent strictement,
   donc ζ(3) est compris entre deux sommes partielles consécutives (critère des séries alternées).
 - P(ξ) pour un polynôme à coefficients ENTIERS : évaluation de Horner en arithmétique d'intervalles.
Résultat : un intervalle certifié pour log|P(ξ)| (si 0 n'est pas dans l'intervalle de P(ξ)).
"""
import mpmath as mp
from math import comb

def zeta3_iv(dps):
    iv = mp.iv; iv.dps = dps
    eps = mp.mpf(10) ** (-(dps + 5))
    s = iv.mpf(0); n = 1; sign = 1
    while True:
        t = iv.mpf(1) / (iv.mpf(n) ** 3 * comb(2 * n, n))
        s_next = s + sign * t
        if t.b < eps:          # |terme| < 10^-(dps+5)
            lo = min(s.a, s_next.a); hi = max(s.b, s_next.b)
            return iv.mpf([lo, hi]) * iv.mpf(5) / 2
        s = s_next; sign = -sign; n += 1

def horner_iv(ints, x):
    acc = mp.iv.mpf(0)
    for c in reversed(ints):
        acc = acc * x + c
    return acc

def log_abs_iv(v):
    """encadrement certifié de log|v| pour un intervalle v ne contenant pas 0"""
    if v.a <= 0 <= v.b:
        return None
    lo, hi = (v.a, v.b) if v.a > 0 else (-v.b, -v.a)
    return (mp.log(lo), mp.log(hi))     # log croissant ; mp.log sur des flottants : on élargit d'un ulp ci-dessous

def certified_log(ints, which, dps):
    """ints : coefficients entiers de P (degré croissant) ; which = 'rho' (ζ(3)/π³) ou 'z3' (ζ(3))."""
    iv = mp.iv; iv.dps = dps
    z = zeta3_iv(dps)
    x = z / iv.pi ** 3 if which == 'rho' else z
    v = horner_iv(ints, x)
    r = log_abs_iv(v)
    if r is None:
        return None
    mp.mp.dps = dps
    return (r[0] - mp.mpf(10) ** (-dps // 2), r[1] + mp.mpf(10) ** (-dps // 2))

if __name__ == "__main__":
    print("ζ(3) ∈", zeta3_iv(40))
    print("contrôle :", mp.zeta(3))
