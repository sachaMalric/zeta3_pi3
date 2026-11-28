"""
Valuations p-adiques des formes de la famille B (05_famille_B_pas4.py, K = 1).
Question (README, Partie 1, étape 3) : le dénominateur effectif est-il bien plus petit que d_{4n}^3 ≈ e^{12n} ?

Pour chaque n : f_z = A + B ζ(3) et f_p = A' − (B/3) π³ (coefficients rationnels, normalisation de build()).
D = ppcm des dénominateurs des deux formes, G = pgcd des numérateurs de D·f : (D/G)·f est primitive entière.
On compare, premier par premier, v_p(D/G) à l'exposant « naïf » 3·⌊log_p(4n)⌋ (celui de d_{4n}^3),
et on agrège par tranches de p/(4n). Un gain « à la Zudilin » se verrait comme v_p(D/G) < 3 sur une tranche entière.
Usage : python padique_B.py 8,16,24,32

CONCLUSION (28/11, soir) — à lire avant les chiffres :
  * Le découpage « dénominateur / taille analytique » dépend de la normalisation de la forme : multiplier f par une
    constante c déplace log c de l'un à l'autre. Seul Φ = log(D/G) + log max|f| est intrinsèque. Le contrôle
    controle_apery() le montre : avec la même normalisation (numérateur unitaire), Apéry a aussi log(D/G)/n ≈ 8 > 3.
  * Comme D/G est calculé EXACTEMENT, tout gain arithmétique « à la Zudilin » (premiers qui divisent tous les
    coefficients) est DÉJÀ inclus dans Φ. Mesurer les valuations ne peut donc pas changer le verdict Q ≈ +14/n.
  * Ce que montre la répartition : pas de tranche de premiers avec v_p(D/G) systématiquement < 3 en dehors de
    ]n, 2n] (v_p = 2, gain ≈ 1,2/n), alors qu'il faudrait gagner ≈ 14/n.
"""
import sys, math
import sympy
from fractions import Fraction as Fr
from importlib import import_module
from forms import weighted_sum, reduce_pi
B = import_module("05_famille_B_pas4")

def vp(x, p):
    v = 0
    while x % p == 0:
        x //= p; v += 1
    return v

def analyse(n, a=4, e=1):
    Z = (a * (n + 1) - 2 - e) // 2
    P = B.build(n, a, Z, e)
    fr = reduce_pi(weighted_sum(P, B.RE)); fi = reduce_pi(weighted_sum(P, B.IM))
    if 'zeta(3)' not in fr:
        fr, fi = fi, fr
    if not (set(fr) <= {'1', 'zeta(3)'} and set(fi) <= {'1', 'pi^3'}):
        return None
    vals = list(fr.values()) + list(fi.values())
    D = 1
    for v in vals:
        D = D * v.denominator // math.gcd(D, v.denominator)
    G = 0
    for v in vals:
        G = math.gcd(G, (v * D).numerator)
    return Z, D, G

if __name__ == "__main__":
    ns = [int(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else [8, 16, 24, 32]
    bins = [(0, 0.25), (0.25, 1/3), (1/3, 0.5), (0.5, 1.0), (1.0, 10.0)]
    for n in ns:
        r = None
        for e in (1, 0):
            r = analyse(n, 4, e)
            if r: break
        if not r:
            print(f"n={n}: structure KO"); continue
        Z, D, G = r
        X = 4 * n
        lD, lG = math.log(D), math.log(G)
        naive = 3 * sum(math.log(p) * int(math.floor(math.log(X) / math.log(p) + 1e-12)) for p in sympy.primerange(2, X + 1))
        print(f"n={n} (Z={Z}, e={e}) : log D/n={lD/n:.2f}  log G/n={lG/n:.2f}  log(D/G)/n={(lD-lG)/n:.2f}  "
              f"log d_(4n)^3/n={naive/n:.2f}")
        fD = sympy.factorint(D); fG = sympy.factorint(G) if G > 1 else {}
        primes = sorted(set(fD) | set(fG) | set(sympy.primerange(2, X + 1)))
        big = [p for p in primes if p > X]
        print(f"    premiers > 4n dans D : {[p for p in fD if p > X][:10]}  (attendu : aucun)")
        for lo, hi in bins:
            ps = [p for p in primes if lo * X < p <= hi * X and p > math.isqrt(X)]
            if not ps: continue
            eff = sum((fD.get(p, 0) - fG.get(p, 0)) * math.log(p) for p in ps)
            nai = sum(3 * int(math.floor(math.log(X) / math.log(p) + 1e-12)) * math.log(p) for p in ps)
            hist = {}
            for p in ps:
                k = fD.get(p, 0) - fG.get(p, 0); hist[k] = hist.get(k, 0) + 1
            print(f"    p/(4n) in ]{lo:.2f},{hi:.2f}] ({len(ps)} premiers > sqrt(4n)) : contribution {eff/n:6.2f}/n  vs naïf {nai/n:6.2f}/n   "
                  f"répartition v_p(D/G) : {dict(sorted(hist.items()))}")
        small = [p for p in primes if p <= math.isqrt(X)]
        eff = sum((fD.get(p, 0) - fG.get(p, 0)) * math.log(p) for p in small)
        nai = sum(3 * int(math.floor(math.log(X) / math.log(p) + 1e-12)) * math.log(p) for p in small)
        print(f"    petits premiers p <= sqrt(4n) : contribution {eff/n:6.2f}/n  vs naïf {nai/n:6.2f}/n   "
              f"détail {[(p, fD.get(p,0)-fG.get(p,0)) for p in small]}")

# ---------- contrôle : même découpage pour Apéry/Ball (poids 1, pôles 0..n, même type de normalisation) ----------
def analyse_apery(n):
    from forms import general_pf
    poles = {j: 4 for j in range(n + 1)}
    roots = list(range(1, n + 1)) + [-n - q for q in range(1, n + 1)]
    f = reduce_pi(weighted_sum(general_pf(roots, poles, 1, [(n, 2)]), [1, 1, 1, 1]))
    vals = list(f.values()); D = 1
    for v in vals: D = D * v.denominator // math.gcd(D, v.denominator)
    G = 0
    for v in vals: G = math.gcd(G, (v * D).numerator)
    return D, G

def controle_apery(ns):
    for n in ns:
        D, G = analyse_apery(n)
        naive = 3 * sum(math.log(p) * int(math.floor(math.log(n) / math.log(p) + 1e-12)) for p in sympy.primerange(2, n + 1))
        fD = sympy.factorint(D // G)
        print(f"Apéry n={n}: log(D/G)/n={math.log(D//G)/n:.2f}  log d_n^3/n={naive/n:.2f}  v_2={fD.get(2,0)}  "
              f"exposants des p dans ]n/2,n] : {sorted(set(fD.get(p,0) for p in sympy.primerange(n//2+1, n+1)))}")
