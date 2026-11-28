"""
Étape 3 (O1) : classe de Fauzan pour ζ(3)/π³, schéma « à deux poids » (affine en r, comme Re + 3r·Im dans C_N).

Mesure positive de Fauzan–Prévost ν₃ (t = y²) : μ(t^e) = (−1)^e B_{2e+2}(2e+3)/2,  μ(1/(t+a²)) = a²ζ(3,a) − 1/(2a) − 1/2.
Nœuds : a ∈ ℤ (ζ(3)), a = j − 3/4 (ζ(3,1/4) = 28ζ(3) + π³), a = j − 1/4 (ζ(3,3/4) = 28ζ(3) − π³).

On cherche W₁, W₂ (mêmes pôles simples en −a²) tels que, pour 0 ≤ e ≤ 2h−2,
   μ(t^e W₁) = a_e + b_e ζ(3),     μ(t^e W₂) = a'_e + b_e π³        (même coefficient b_e).
Alors, si ζ(3) = r π³, μ(t^e (W₁ − r W₂)) = a_e − r a'_e est rationnel pour tout e, et
   P(X) := det[a_{i+j} − X a'_{i+j}]_{0≤i,j<h}  ∈ ℚ[X],  de degré ≤ h,  vérifie  P(ζ(3)/π³) = det[μ(t^{i+j}(W₁ − ρW₂))], ρ = ζ(3)/π³.
C'est exactement la situation de Fauzan (polynôme de degré h évalué au nombre visé), avec ξ = ζ(3)/π³.
Conditions, avec ρ_a^{(i)}(e) = Res_a(W_i)·a²·x_a^e, x_a = −a², S = (0, +1, −1) et T = (1, 28, 28) selon la classe (ℤ, 1/4, 3/4) :
   (i)  Σ S ρ^{(1)} = 0      (pas de π³ dans W₁)
   (ii) Σ T ρ^{(2)} = 0      (pas de ζ(3) dans W₂)
   (iii) Σ T ρ^{(1)} = Σ S ρ^{(2)}   (coefficient commun)
Théorème 9 de obstruction.md (= Théorème 5.2 de la note ; borne atteinte pour tout h : Proposition 5.3) : une solution « utile » (b non identiquement nul) exige au moins 2h nœuds : h ≤ (nombre de nœuds)/2.
Chez Fauzan (ζ(3) seul) : h = nombre de nœuds-pôles.

Construction testée : W_i = Z·V_i / Q, Z = Π_{a=1}^{Nz} (t + a²)^m (zéros de Fauzan), Q = Π_{pôles}(t + a²),
pôles : entiers Nz+1..Nz+h et nœuds j − 3/4 pour j = Nz+1..Nz+h (2h nœuds, borne du Théorème 9 atteinte),
V₁, V₂ de degré 2h−1 (V_i ↔ résidus de W_i) : le noyau est l'espace des résidus admissibles, de dimension 1 à 2h nœuds.
Mesure (même normalisation que fq.py du thread « pistes ») : marge = (log dén(P) − log contenu(P) + log|P(ξ)|)/h².
Tout est exact (rationnels) sauf l'évaluation finale en ξ, encadrée rigoureusement par arithmétique d'intervalles (certif.py),
y compris le logarithme (mp.iv.log) ; les bornes affichées sont arrondies vers l'extérieur. Les colonnes « log dén − log contenu »
et « log|P(ξ)| » sont des valeurs flottantes indicatives ; seule la marge est certifiée.
Contrôle : python fauzan_mixte.py zeta3 20 4 3  →  −1,42 (Fauzan pour ζ(3), identique à la référence −1,42).

Usage : python fauzan_paire.py            (campagne complète citée dans la note)
        python fauzan_paire.py h Nz m      ex. : python fauzan_paire.py 10 2 3
"""
import sys, math, time
from flint import fmpq, fmpq_poly, fmpq_mat
import mpmath as mp
from fauzan_mixte import mom, cls, H, nullspace
from certif import certified_log, outward

S = {0: 0, 1: 1, 3: -1}
T = {0: 1, 1: 28, 3: 28}

def lagrange(xs, ys):
    P = fmpq_poly([0])
    for i, xi in enumerate(xs):
        L = fmpq_poly([1]); d = fmpq(1)
        for j, xj in enumerate(xs):
            if j != i:
                L *= fmpq_poly([-xj, 1]); d *= (xi - xj)
        P += L * (ys[i] / d)
    return P

def run(h, Nz, m, quarter=fmpq(3, 4)):
    zeros = [fmpq(j) for j in range(1, Nz + 1)]
    poles = [fmpq(j) for j in range(Nz + 1, Nz + h + 1)] + [fmpq(j) - quarter for j in range(Nz + 1, Nz + h + 1)]
    Z = fmpq_poly([1])
    for a in zeros:
        Z *= fmpq_poly([a ** 2, 1]) ** m
    Q = fmpq_poly([1])
    for a in poles:
        Q *= fmpq_poly([a ** 2, 1])
    dQ = Q.derivative()
    d = 2 * h - 1; nV = d + 1          # deg V < deg Q : V <-> résidus (bijection), donc noyau = solutions en résidus
    base = {a: Z(-a ** 2) * a ** 2 / dQ(-a ** 2) for a in poles}     # Res_a(Z/Q)·a²
    rows = []
    for e in range(2 * h - 1):
        r1 = [sum((S[cls(a)] * base[a] * (-a ** 2) ** (k + e) for a in poles), fmpq(0)) for k in range(nV)] + [fmpq(0)] * nV
        r2 = [fmpq(0)] * nV + [sum((T[cls(a)] * base[a] * (-a ** 2) ** (k + e) for a in poles), fmpq(0)) for k in range(nV)]
        r3 = ([sum((T[cls(a)] * base[a] * (-a ** 2) ** (k + e) for a in poles), fmpq(0)) for k in range(nV)]
              + [-sum((S[cls(a)] * base[a] * (-a ** 2) ** (k + e) for a in poles), fmpq(0)) for k in range(nV)])
        rows += [r1, r2, r3]
    ker = nullspace(fmpq_mat(len(rows), 2 * nV, [x for r in rows for x in r]))
    v = ker[0]
    V1 = fmpq_poly(v[:nV]); V2 = fmpq_poly(v[nV:])
    W = []
    for V in (V1, V2):
        Num = Z * V
        res = {a: Num(-a ** 2) / dQ(-a ** 2) for a in poles}
        rat = []; zc = []; pc = []
        for e in range(2 * h - 1):
            q, _ = divmod(Num * fmpq_poly([0] * e + [1]), Q)
            c = sum((ci * mom(i) for i, ci in enumerate(q.coeffs())), fmpq(0))
            z = fmpq(0); p = fmpq(0)
            for a in poles:
                ca = res[a] * (-a ** 2) ** e
                c += ca * (-a ** 2 * H(a) - 1 / (2 * a) - fmpq(1, 2))
                z += T[cls(a)] * ca * a ** 2; p += S[cls(a)] * ca * a ** 2
            rat.append(c); zc.append(z); pc.append(p)
        W.append((rat, zc, pc))
    (a1, z1, p1), (a2, z2, p2) = W
    assert all(x == 0 for x in p1) and all(x == 0 for x in z2) and all(x == y for x, y in zip(z1, p2))
    b_nonzero = any(x != 0 for x in z1)
    xs = list(range(h + 1))
    vals = [fmpq_mat(h, h, [a1[i + j] - x * a2[i + j] for i in range(h) for j in range(h)]).det() for x in xs]
    P = lagrange(xs, vals)
    # Identité P(ρ) = det[μ(t^{i+j}(W₁ − ρW₂))] : elle est ALGÉBRIQUE, car les contraintes (i)-(iii) sont vérifiées
    # exactement ci-dessus (assert), donc μ(t^e(W₁ − ρW₂)) = a_e − ρ a'_e + b_e(ζ(3) − ρπ³) = a_e − ρ a'_e.
    # La marge est encadrée RIGOUREUSEMENT par arithmétique d'intervalles (certif.py).
    return dict(h=h, deg=P.degree(), b=b_nonzero, kerdim=len(ker), **normalise_et_certifie(P, h, 'rho'))

def normalise_et_certifie(P, h, which):
    cs = P.coeffs()
    D = 1
    for c in cs:
        D = math.lcm(D, int(c.q))
    ints = [int(c.p) * (D // int(c.q)) for c in cs]; g = 0
    for x in ints:
        g = math.gcd(g, abs(x))
    ints = [x // g for x in ints]                    # polynôme primitif à coefficients entiers : P·D/g
    lnorm = math.log(D) - math.log(g)                # log(dénominateur) − log(contenu) : INDICATIF (flottant)
    dps = 60 + max(len(str(abs(x))) for x in ints) + 3 * h * h
    I = certified_log(ints, which, dps)               # intervalle certifié contenant log|P(ξ)·D/g| = marge·h²
    assert I is not None, "0 dans l'intervalle de P(ξ) : augmenter la précision"
    M = I / (h * h)                                   # division exacte en arithmétique d'intervalles
    lo, hi, pos, neg = outward(M)
    return dict(lnorm=lnorm, marge_lo=lo, marge_hi=hi, signe=('> 0' if pos else '< 0' if neg else 'indéterminé'),
                lv=(float(M.a) - lnorm / h ** 2))     # log|P(ξ)|/h² : INDICATIF (flottant)

def controle_zeta3(h, Nz, m):
    """Fauzan pour ζ(3) : nœuds entiers, W = Z/Q, P(X) = det[a_{i+j} + X b_{i+j}] (polynôme exact), évalué en ζ(3)."""
    zeros = [fmpq(j) for j in range(1, Nz + 1)]
    poles = [fmpq(j) for j in range(Nz + 1, Nz + h + 1)]
    Z = fmpq_poly([1])
    for a in zeros:
        Z *= fmpq_poly([a ** 2, 1]) ** m
    Q = fmpq_poly([1])
    for a in poles:
        Q *= fmpq_poly([a ** 2, 1])
    dQ = Q.derivative()
    res = {a: Z(-a ** 2) / dQ(-a ** 2) for a in poles}
    A = []; B = []
    for e in range(2 * h - 1):
        q, _ = divmod(Z * fmpq_poly([0] * e + [1]), Q)
        c = sum((ci * mom(i) for i, ci in enumerate(q.coeffs())), fmpq(0)); b = fmpq(0)
        for a in poles:
            ca = res[a] * (-a ** 2) ** e
            c += ca * (-a ** 2 * H(a) - 1 / (2 * a) - fmpq(1, 2)); b += ca * a ** 2
        A.append(c); B.append(b)
    xs = list(range(h + 1))
    P = lagrange(xs, [fmpq_mat(h, h, [A[i + j] + x * B[i + j] for i in range(h) for j in range(h)]).det() for x in xs])
    return dict(h=h, deg=P.degree(), **normalise_et_certifie(P, h, 'z3'))

CAMPAGNE = [(4, 0, 1), (8, 0, 1), (10, 0, 1), (16, 0, 1), (20, 0, 1), (24, 0, 1), (10, 1, 1),
            (8, 2, 3), (10, 2, 3), (12, 2, 3), (15, 3, 3), (20, 4, 3), (10, 5, 3)]

def report(h, Nz, m):
    t0 = time.time()
    R = run(h, Nz, m)
    print(f"paire h={h:2d} Nz={Nz} m={m}  nœuds-pôles={2*h}  deg P={R['deg']}  b≠0 : {R['b']}  dim noyau={R['kerdim']}"
          f"  (log dén − log contenu)/h²={R['lnorm']/h**2:+.3f}  log|P(ρ)|/h²={R['lv']:+.3f}"
          f"  marge/h² ∈ [{R['marge_lo']}, {R['marge_hi']}] (certifié, arrondi vers l'extérieur ; signe {R['signe']})  ({time.time()-t0:.1f}s)", flush=True)

if __name__ == "__main__":
    if len(sys.argv) >= 4:
        report(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
    else:                       # sans argument : la campagne citée dans la note
        for args in CAMPAGNE:
            report(*args)
        print("contrôle : Fauzan pour ζ(3) (nœuds entiers), même normalisation (polynôme exact, contenu, évaluation certifiée en ζ(3))")
        for h, Nz, m in [(10, 2, 3), (20, 4, 3), (24, 4, 3)]:
            R = controle_zeta3(h, Nz, m)
            print(f"zeta3  h={h:2d} Nz={Nz} m={m}  deg P={R['deg']}  (log dén − log contenu)/h²={R['lnorm']/h**2:+.3f}"
                  f"  log|P(ζ(3))|/h²={R['lv']:+.3f}  marge/h² ∈ [{R['marge_lo']}, {R['marge_hi']}] (certifié, arrondi vers l'extérieur ; signe {R['signe']})", flush=True)
