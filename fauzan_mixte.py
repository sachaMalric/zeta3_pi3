"""
Étape 3 (O1) : la classe de Fauzan adaptée à ζ(3)/π³, avec nœuds entiers ET nœuds en quarts.

Cadre (mesure positive de Fauzan–Prévost ν₃, variable t = y²) :
  μ(R) = ∫_0^∞ R(y²) w₃(y) dy,   w₃ > 0,
  μ(t^e) = (−1)^e B_{2e+2} (2e+3)/2   (rationnel),
  μ(1/(t+a²)) = a² ζ(3,a) − 1/(2a) − 1/2     (démontré : Lemme 5.1 de la note, formule de Hermite).
Nœuds a ∈ {1,2,...} (constante ζ(3)), a ∈ {3/4−1+j}= j−3/4 (ζ(3,1/4) = 28ζ(3)+π³), a = j−1/4 (ζ(3,3/4) = 28ζ(3)−π³).

Sous l'hypothèse ζ(3) = r·π³ (r rationnel FIXÉ, la construction dépend de r, comme dans toute preuve par l'absurde),
la partie transcendante de μ(t^e W) vaut π³ · Σ_a λ_a a² Res_a(W) x_a^e, avec x_a = −a² et
  λ_a = r (a entier),  28r+1 (a ≡ 1/4),  28r−1 (a ≡ 3/4)        (tous > 0 car ζ(3,a) > 0).
Les entrées de Hankel μ(t^{i+j} W), 0 ≤ i,j < h, sont donc TOUTES rationnelles ssi
  Σ_a λ_a a² Res_a(W) x_a^e = 0   pour e = 0, …, 2h−2          (2h−1 conditions linéaires sur les résidus).
Théorème 9 de obstruction.md = Théorème 5.2 de la note (Vandermonde) : si W a des pôles simples en n_A nœuds et au moins un résidu non nul, alors n_A ≥ 2h.
Chez Fauzan (ζ(k) seul, nœuds entiers) il n'y a aucune condition : h = nombre de pôles.

Construction testée : W = Z(t) · V(t) / Q(t),
  Z = Π_{a zéro} (t + a²)^m   (zéros de Fauzan, multiplicité m),
  Q = Π_{a pôle} (t + a²),
  V polynôme de degré 2h−1 : ses 2h coefficients sont fixés (à un facteur près) par les 2h−1 conditions.
Mesure (même convention que fq.py) :
  Δ_hyp = det[rationnel(μ(t^{i+j}W))]  (la valeur que prend le déterminant SOUS l'hypothèse, rationnel exact),
  Δ_vrai = det[μ(t^{i+j}W)] calculé avec les vraies constantes (c'est la quantité qu'une preuve majore),
  marge = (log dén(Δ_hyp) + log|Δ_vrai|) / h²       (< 0 nécessaire pour une preuve ; ζ(3) chez Fauzan : −1,38 à h = 40).
Statut : toutes les quantités sont exactes sauf Δ_vrai, évalué numériquement en haute précision (NON certifié ; pour une
évaluation certifiée, voir fauzan_paire.py et certif.py). Aucun test de positivité du poids n'est fait : l'ancien test
« W de signe constant » portait sur une grille finie k/4 (0 ≤ k ≤ 399) et ne prouvait rien ; il a été retiré le 28/11/2026.
Contrôle (« zeta3 ») : nœuds entiers seulement, hypothèse ζ(3) = r, pas de condition (W = Z/Q, V = 1).

Usage : python fauzan_mixte.py MODE h Nz m [r]
  MODE = zeta3 | mixte (pôles : h entiers + h nœuds j−3/4) | tous (pôles répartis sur les trois classes)
  ex. : python fauzan_mixte.py mixte 12 2 4 5/129
"""
import sys, math, time
from flint import fmpq, fmpq_poly, fmpq_mat
import mpmath as mp

def mom(e):
    return (-1) ** e * fmpq.bernoulli(2 * e + 2) * fmpq(2 * e + 3, 2)

def build_nodes(mode, h, Nz):
    zeros = [fmpq(j) for j in range(1, Nz + 1)]
    if mode == 'zeta3':
        poles = [fmpq(j) for j in range(Nz + 1, Nz + h + 1)]
    elif mode == 'mixte':
        poles = [fmpq(j) for j in range(Nz + 1, Nz + h + 1)] + [fmpq(j) - fmpq(3, 4) for j in range(Nz + 1, Nz + h + 1)]
    elif mode == 'tous':
        k = (2 * h + 2) // 3
        poles = ([fmpq(j) for j in range(Nz + 1, Nz + k + 1)] + [fmpq(j) - fmpq(3, 4) for j in range(Nz + 1, Nz + k + 1)]
                 + [fmpq(j) - fmpq(1, 4) for j in range(Nz + 1, Nz + k + 1)])
    else:
        raise ValueError(mode)
    return zeros, poles

def cls(a):
    f = a - fmpq(int(a.floor()))
    return 0 if f == 0 else (1 if f == fmpq(1, 4) else 3)

def H(a):
    """Σ_{v≥0, a0+v<a} (a0+v)^-3 avec a0 ∈ {1, 1/4, 3/4} : ζ(3,a) = ζ(3,a0) − H(a)"""
    a0 = {0: fmpq(1), 1: fmpq(1, 4), 3: fmpq(3, 4)}[cls(a)]
    s = fmpq(0); x = a0
    while x < a:
        s += 1 / x ** 3; x += 1
    return s

def run(mode, h, Nz, m, r):
    zeros, poles = build_nodes(mode, h, Nz)
    Z = fmpq_poly([1])
    for a in zeros:
        Z *= fmpq_poly([a ** 2, 1]) ** m
    Q = fmpq_poly([1])
    for a in poles:
        Q *= fmpq_poly([a ** 2, 1])
    dQ = Q.derivative()
    lam = {0: r, 1: 28 * r + 1, 3: 28 * r - 1}
    if mode == 'zeta3':
        V = fmpq_poly([1])
    else:
        # résidus linéaires en v : Res_a = Z(x_a) x_a^d / Q'(x_a) pour V = t^d
        nV = 2 * h
        rows = []
        for e in range(2 * h - 1):
            rows.append([sum((lam[cls(a)] * a ** 2 * Z(-a ** 2) * (-a ** 2) ** (d + e) / dQ(-a ** 2) for a in poles), fmpq(0))
                         for d in range(nV)])
        A = fmpq_mat(2 * h - 1, nV, [x for row in rows for x in row])
        ker = nullspace(A)
        if len(ker) != 1:
            print(f"  (noyau de dimension {len(ker)})")
        v = ker[0]; L = 1
        for x in v:
            L = math.lcm(L, int(x.q))
        iv = [int(x.p) * (L // int(x.q)) for x in v]; g = 0
        for x in iv:
            g = math.gcd(g, abs(x))
        V = fmpq_poly([fmpq(x // g) for x in iv])      # normalisation : V primitif à coefficients entiers
    Num = Z * V
    res = {a: Num(-a ** 2) / dQ(-a ** 2) for a in poles}
    # entrées : partie rationnelle (sous hypothèse) et coefficients des constantes ζ(3,a0)
    rat = []; tr = []   # tr[e] = {classe: coefficient de ζ(3,a0)}
    for e in range(2 * h - 1):
        q, _ = divmod(Num * fmpq_poly([0] * e + [1]), Q)
        c = sum((ci * mom(i) for i, ci in enumerate(q.coeffs())), fmpq(0))
        t = {0: fmpq(0), 1: fmpq(0), 3: fmpq(0)}
        for a in poles:
            ca = res[a] * (-a ** 2) ** e
            c += ca * (-a ** 2 * H(a) - 1 / (2 * a) - fmpq(1, 2))
            t[cls(a)] += ca * a ** 2
        rat.append(c); tr.append(t)
    # sous hypothèse : ζ(3)=r (mode zeta3) ou ζ(3)=rπ³ (partie transcendante nulle par construction)
    if mode == 'zeta3':
        hyp = [rat[e] + tr[e][0] * r for e in range(2 * h - 1)]
    else:
        for e in range(2 * h - 1):
            assert tr[e][0] * r + tr[e][1] * (28 * r + 1) + tr[e][3] * (28 * r - 1) == 0
        hyp = rat
    Dh = fmpq_mat(h, h, [hyp[i + j] for i in range(h) for j in range(h)]).det()
    # valeur vraie, haute précision
    mp.mp.dps = 60 + 6 * h * h
    z3 = mp.zeta(3); pi3 = mp.pi ** 3
    const = {0: z3, 1: 28 * z3 + pi3, 3: 28 * z3 - pi3}
    tv = [mp.mpf(int(rat[e].p)) / int(rat[e].q) + sum(mp.mpf(int(tr[e][k].p)) / int(tr[e][k].q) * const[k] for k in (0, 1, 3))
          for e in range(2 * h - 1)]
    Dv = mp.det(mp.matrix([[tv[i + j] for j in range(h)] for i in range(h)]))
    lden = math.log(int(Dh.q)) if Dh != 0 else float('nan')
    lv = float(mp.log(abs(Dv)))
    return dict(h=h, n_poles=len(poles), lden=lden, lv=lv, marge=(lden + lv) / h ** 2, num=int(Dh.p), den=int(Dh.q))

def measure(mode, h, Nz, m, rs):
    """marge avec « contenu structurel » : g = pgcd des numérateurs de Δ_hyp pour plusieurs r (indépendant de r,
    analogue du contenu du polynôme de Fauzan) ; borne de preuve |Δ| ≥ g/dén.  marge_c = (log dén − log g + log|Δ_vrai|)/h²"""
    Rs = [run(mode, h, Nz, m, r) for r in rs]
    g = 0
    for R in Rs:
        g = math.gcd(g, abs(R['num']))
    R = Rs[0]
    R['lcont'] = math.log(g) if g > 1 else 0.0
    R['marge_c'] = (R['lden'] - R['lcont'] + R['lv']) / h ** 2
    return R

def nullspace(A):
    """noyau exact (liste de vecteurs fmpq) par élimination de Gauss"""
    R, rank = A.rref()
    n = A.ncols(); piv = []; row = 0
    for c in range(n):
        if row < rank and R[row, c] != 0:
            piv.append(c); row += 1
    free = [c for c in range(n) if c not in piv]
    out = []
    for f in free:
        v = [fmpq(0)] * n; v[f] = fmpq(1)
        for i, pc in enumerate(piv):
            v[pc] = -R[i, f]
        out.append(v)
    return out

if __name__ == "__main__":
    mode, h, Nz, m = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    rs = [fmpq(6, 5), fmpq(7, 6), fmpq(11, 9)] if mode == 'zeta3' else [fmpq(5, 129), fmpq(1, 26), fmpq(2, 51)]
    t0 = time.time()
    R = measure(mode, h, Nz, m, rs)
    print(f"{mode:6s} h={h:2d} Nz={Nz:2d} m={m} r={rs[0]}  pôles={R['n_poles']:3d}  (log dén − log contenu)/h²={(R['lden']-R['lcont'])/h**2:+.3f}"
          f"  log|Δ_vrai|/h²={R['lv']/h**2:+.3f}  marge={R['marge_c']:+.3f}  (évaluation numérique, non certifiée)"
          f"  ({time.time()-t0:.1f}s)", flush=True)
