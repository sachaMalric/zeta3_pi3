"""
Encadrements RIGOUREUX (arithmétique d'intervalles de mpmath, arrondis dirigés) pour les marges citées dans la note.
 - π : constante d'intervalle de mpmath (iv.pi).
 - ζ(3) : série alternée d'Apéry ζ(3) = (5/2) Σ_{n≥1} (−1)^{n+1} / (n³ C(2n,n)) ; les termes décroissent strictement,
   donc ζ(3) est compris entre deux sommes partielles consécutives (critère des séries alternées).
 - P(ξ) pour un polynôme à coefficients ENTIERS : évaluation de Horner en arithmétique d'intervalles.
Résultat : un intervalle certifié pour log|P(ξ)| (si 0 n'est pas dans l'intervalle de P(ξ)), le logarithme étant
calculé lui aussi en arithmétique d'intervalles (mp.iv.log). La division par h² et l'affichage décimal sont faits sur
les extrémités exactes, avec arrondi vers l'extérieur (fonction outward) : le signe affiché est donc démontré.
(Correction du 28/11/2026 : la version précédente prenait le logarithme en flottant ordinaire à 15 chiffres.)
"""
import math
from fractions import Fraction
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
    """Encadrement certifié de log|v| : calculé DANS le contexte d'intervalles (mp.iv.log, arrondis dirigés).
    Renvoie None si l'intervalle v contient 0."""
    if v.a <= 0 <= v.b:
        return None
    w = -v if v.b < 0 else v
    return mp.iv.log(w)

def certified_log(ints, which, dps):
    """ints : coefficients entiers de P (degré croissant) ; which = 'rho' (ζ(3)/π³) ou 'z3' (ζ(3)).
    Renvoie un intervalle mp.iv contenant log|P(ξ)| (aucune conversion en flottant ordinaire en cours de route)."""
    iv = mp.iv; iv.dps = dps
    z = zeta3_iv(dps)
    x = z / iv.pi ** 3 if which == 'rho' else z
    v = horner_iv(ints, x)
    return log_abs_iv(v)

def _exact(x):
    """valeur exacte (Fraction) d'un flottant binaire mpmath, extrémité d'un intervalle"""
    sign, man, exp, _ = mp.mpf(x)._mpf_           # attention : man_exp de mpmath perd le signe
    if man == 0 and exp != 0:
        raise ValueError("extrémité non finie")
    v = Fraction(man) * Fraction(2) ** exp
    return -v if sign else v

def outward(I, digits=4):
    """Bornes décimales arrondies VERS L'EXTÉRIEUR d'un intervalle mp.iv : [lo, hi] ⊂ [lo_dec, hi_dec].
    Le calcul est exact (fractions), donc l'intervalle décimal affiché contient l'intervalle certifié."""
    q = 10 ** digits
    lo = math.floor(_exact(I.a) * q); hi = math.ceil(_exact(I.b) * q)
    f = lambda n: ("-" if n < 0 else "+") + f"{abs(n) // q}.{abs(n) % q:0{digits}d}"
    return f(lo), f(hi), (lo > 0), (hi < 0)

def _autotest():
    for x in (-1.5, 1.5, -0.375, 0.0):
        assert _exact(mp.mpf(x)) == Fraction(x)
    I = mp.iv.mpf([-1.41605, -1.41601])
    assert outward(I)[:2] == ("-1.4161", "-1.4160") and outward(I)[3]

_autotest()

if __name__ == "__main__":
    print("ζ(3) ∈", zeta3_iv(40))
    print("contrôle :", mp.zeta(3))
