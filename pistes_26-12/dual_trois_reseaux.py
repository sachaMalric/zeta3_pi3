"""Question 2 de la note v0.8 : schéma dual à trois réseaux (proposition 5.4).
W = N(t)/D_A(t), D_A = prod_{a in A} (t + a^2), croissance g = deg N - |A| (g >= 0 : partie polynomiale de degré g ;
g = -k < 0 : W = O(t^-k), conditions sum c_a x_a^j = 0, j <= k-2). On impose : moments mu(t^e W), e <= 2h-2, sans partie rationnelle.
Mesures : |A| minimal pour chaque g, degré du quotient R (proposition 5.4), degré par nœud, signe de W sur [0, inf),
marge log|P_prim(rho)|/h^2 (non certifiée, 600 chiffres)."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'pistes_15-12'))
from moteur_dual import comps_pole, mu_t
from sympy import Matrix, symbols, Poly, lcm, gcd, Rational as Q, factor_list, degree, zeros, real_roots, together, fraction
import mpmath as mp
X, t = symbols('X t')

def noeuds3(nz, nq, nt):
    return [Q(j) for j in range(1, nz+1)] + [Q(4*j+1, 4) for j in range(nq)] + [Q(4*j+3, 4) for j in range(nt)]

def repartit(m, nres):  # m nœuds répartis le plus également possible sur nres réseaux
    base = [m // nres + (1 if i < m % nres else 0) for i in range(nres)]
    return base + [0] * (3 - nres)

def construit(nodes, g, h):
    rows = 2*h - 1; degQ = max(g, -1); k = max(-g, 0)
    ncol = len(nodes) + degQ + 1
    M = zeros(rows + max(k-1, 0), ncol); Mb = zeros(rows, len(nodes)); Mg = zeros(rows, len(nodes))
    for e in range(rows):
        for j, a in enumerate(nodes):
            R, Bz, Gp = comps_pole(a, e)
            M[e, j], Mb[e, j], Mg[e, j] = R, Bz, Gp
        for kk in range(degQ + 1):
            M[e, len(nodes)+kk] = mu_t(e+kk)
    for jj in range(k-1):
        for j, a in enumerate(nodes):
            M[rows+jj, j] = (-a**2)**jj
    ns = M.nullspace()
    if len(ns) != 1: return None
    v = ns[0]; c = list(v[:len(nodes)]); qs = list(v[len(nodes):])
    if all(x == 0 for x in c): return None
    B = [sum(Mb[e, j]*c[j] for j in range(len(nodes))) for e in range(rows)]
    G = [sum(Mg[e, j]*c[j] for j in range(len(nodes))) for e in range(rows)]
    return c, qs, B, G

def analyse(nodes, g, h, rho):
    r = construit(nodes, g, h)
    if r is None: return None
    c, qs, B, G = r
    P = Matrix(h, h, lambda i, j: G[i+j] + X*B[i+j]).det()
    fl = factor_list(P)
    dR = sum(degree(f, X)*kk for f, kk in fl[1] if degree(f, X) > 1)
    W = sum(ci/(t + a**2) for ci, a in zip(c, nodes)) + sum(qk*t**kk for kk, qk in enumerate(qs))
    num, den = fraction(together(W))
    pos = all(r_ < 0 for r_ in real_roots(Poly(num, t))) if Poly(num, t).degree() > 0 else True
    sgn = mp.sign(mp.mpf(str(W.subs(t, 1).evalf(30))))
    Pp = Poly(P, X); co = [Q(q) for q in Pp.all_coeffs()]; d = 1
    for q in co: d = lcm(d, q.q)
    ints = [int(q*d) for q in co]; gg = 0
    for z in ints: gg = gcd(gg, z)
    val = mp.mpf(0)
    for z in ints: val = val*rho + z//gg
    return dR, pos, Pp.degree(), float(mp.log(abs(val))/h**2), float(mp.log(d)/h**2)

if __name__ == "__main__":
    mp.mp.dps = 600; rho = mp.zeta(3)/mp.pi**3
    print("A. Pour chaque croissance g, |A| minimal = 2h-1-g (comptage) ; degré de R mesuré ; trois réseaux répartis également")
    print("   (g < 0 : poids décroissant en t^g ; g >= 0 : partie polynomiale de degré g)")
    for h in (4, 6, 8):
        for g in sorted({-3, -1, 0, 1, h//2 - 1, h - 2}):
            m = 2*h - 1 - g
            if m < h: continue
            nodes = noeuds3(*repartit(m, 3))
            res = analyse(nodes, g, h, rho)
            if res is None: print(f"   h={h} g={g:+d} |A|={m}: pas de solution unique"); continue
            dR, pos, dP, marge, lden = res
            print(f"   h={h} g={g:+d} |A|={m:2d} : deg R={dR} (borne min(h,2(|A|-h))={min(h, 2*(m-h))}), degré/nœud={dR/m:.3f}, "
                  f"W>0 sur [0,inf) : {pos}, marge/h^2={marge:+.2f} (log den/h^2={lden:.2f})", flush=True)
    print("\nB. Comparaison deux réseaux (Z, Z+1/4) / trois réseaux, même |A|, g = 2h-1-|A|")
    for h in (4, 6, 8):
        for m in (3*h//2, 2*h - 1):
            g = 2*h - 1 - m
            for nres in (2, 3):
                res = analyse(noeuds3(*repartit(m, nres)), g, h, rho)
                if res is None: continue
                dR, pos, dP, marge, lden = res
                print(f"   h={h} |A|={m:2d} g={g} réseaux={nres} : deg R={dR}, degré/nœud={dR/m:.3f}, W>0 : {pos}, marge/h^2={marge:+.2f}", flush=True)
