"""Calibrage Catalan du schéma dual. Mesure de poids 2 : mu2(R) = int_0^inf R(y^2) (-y^2 f'(y)) dy, f = 1/(e^{2 pi y}-1), poids > 0.
(a) mu2(t^e) = (-1)^e B_{2e+2}/2 ; mu2(1/(t+a^2)) = (a/2) zeta(2,a) - 1/(4a) - 1/2 (intégration par parties + formule de Hermite).
    zeta(2,1/4) = pi^2 + 8G, zeta(2,3/4) = pi^2 - 8G, zeta(2,1) = pi^2/6 : facteurs 1/6 (Z), 1+8Y, 1-8Y avec Y = G/pi^2.
(b) Schéma dual (parties rationnelles tuées) : det = pi^{2h} P(Y), Y = G/pi^2 ; degré du quotient R, marge.
(c) Schéma « G seul » (parties pi^2 tuées) : il faut |A| >= 2h (Vandermonde), vérifié ici par le rang."""
import os, sys
from sympy import Rational as Q, bernoulli, Matrix, symbols, zeros, Poly, factor_list, degree, lcm, gcd
import mpmath as mp
Y = symbols('Y')

def mu2_t(k): return (-1)**k * bernoulli(2*k+2) / 2

def decomp2(a):
    f = a - (a.p // a.q)
    if f == 0: Tg, Sp, base = 0, Q(1, 6), Q(1)
    elif f == Q(1, 4): Tg, Sp, base = 8, 1, Q(1, 4)
    elif f == Q(3, 4): Tg, Sp, base = -8, 1, Q(3, 4)
    else: raise ValueError(a)
    r = -sum((base + j)**-2 for j in range(int(a - base)))
    return Tg, Sp, r

def comps2(a, e):
    """mu2(t^e/(t+a^2)) = R + Cg G + Cp pi^2"""
    Tg, Sp, r = decomp2(a); x = -a**2
    R = sum(x**(e-1-k) * mu2_t(k) for k in range(e)) + x**e * (a/2*r - 1/(4*a) - Q(1, 2))
    return R, x**e * a/2 * Tg, x**e * a/2 * Sp

def noeuds3(nz, nq, nt):
    return [Q(j) for j in range(1, nz+1)] + [Q(4*j+1, 4) for j in range(nq)] + [Q(4*j+3, 4) for j in range(nt)]

if __name__ == "__main__":
    mp.mp.dps = 40
    G_ = mp.catalan
    print("(a) Contrôle numérique de la mesure de poids 2")
    f1 = lambda y: -1/(mp.exp(2*mp.pi*y)-1)**2 * (-2*mp.pi*mp.exp(2*mp.pi*y))  # -f'(y) > 0
    w = lambda y: y**2 * f1(y)
    for e in range(3):
        num = mp.quad(lambda y: y**(2*e) * w(y), [0, 1, 5, mp.inf])
        print(f"   mu2(t^{e}) : intégrale {mp.nstr(num, 15)}, formule {mp.nstr(mp.mpf(mu2_t(e).p)/mu2_t(e).q, 15)}")
    for a in (Q(1), Q(2), Q(1, 4), Q(3, 4), Q(5, 4)):
        A = mp.mpf(a.p)/a.q
        num = mp.quad(lambda y: w(y)/(y**2 + A**2), [0, 1, 5, mp.inf])
        R, Cg, Cp = comps2(a, 0)
        form = mp.mpf(R.p)/R.q + mp.mpf(Cg.p)/Cg.q*G_ + mp.mpf(Cp.p)/Cp.q*mp.pi**2
        print(f"   a={a}: écart intégrale/formule = {mp.nstr(abs(num - form), 3)}")

    print("\n(b) Schéma dual pour Y = G/pi^2 (trois réseaux répartis également)")
    mp.mp.dps = 600; Yv = mp.catalan / mp.pi**2
    for h in (4, 6, 8):
        for g in sorted({-1, 0, h//2 - 1}):
            mA = 2*h - 1 - g; degQ = max(g, -1)
            base = [mA//3 + (1 if i < mA % 3 else 0) for i in range(3)]
            nodes = noeuds3(*base)
            M = zeros(2*h-1, mA + degQ + 1); Mg = zeros(2*h-1, mA); Mp = zeros(2*h-1, mA)
            for e in range(2*h-1):
                for j, a in enumerate(nodes):
                    M[e, j], Mg[e, j], Mp[e, j] = comps2(a, e)
                for k in range(degQ + 1): M[e, mA+k] = mu2_t(e+k)
            ns = M.nullspace()
            if len(ns) != 1: print(f"   h={h} g={g}: noyau de dim {len(ns)}"); continue
            c = list(ns[0][:mA])
            Bg = [sum(Mg[e, j]*c[j] for j in range(mA)) for e in range(2*h-1)]
            Bp = [sum(Mp[e, j]*c[j] for j in range(mA)) for e in range(2*h-1)]
            P = Matrix(h, h, lambda i, j: Bp[i+j] + Y*Bg[i+j]).det()
            fl = factor_list(P)
            lin = [str(f) for f, k in fl[1] for _ in range(k) if degree(f, Y) == 1]
            dR = sum(degree(f, Y)*k for f, k in fl[1] if degree(f, Y) > 1)
            Pp = Poly(P, Y); co = [Q(q) for q in Pp.all_coeffs()]; d = 1
            for q in co: d = lcm(d, q.q)
            ints = [int(q*d) for q in co]; gg = 0
            for z in ints: gg = gcd(gg, z)
            val = mp.mpf(0)
            for z in ints: val = val*Yv + z//gg
            print(f"   h={h} g={g:+d} |A|={mA} (Z,1/4,3/4)={tuple(base)} : deg P={Pp.degree()}, facteurs linéaires {sorted(set(lin))} x{len(lin)}, "
                  f"deg R={dR} (borne min(h,2(|A|-h))={min(h, 2*(mA-h))}), degré/nœud={dR/mA:.3f}, marge/h^2={float(mp.log(abs(val))/h**2):+.2f}", flush=True)

    print("\n(c) Schéma « G seul » : parties pi^2 nulles pour e <= 2h-2 ; rang de la matrice des coefficients de pi^2")
    for h in range(2, 9):
        m = 2*h - 1; base = [m//3 + (1 if i < m % 3 else 0) for i in range(3)]
        nodes = noeuds3(*base)
        Mp = Matrix(2*h-1, m, lambda e, j: comps2(nodes[j], e)[2])
        print(f"   h={h}, |A|=2h-1={m} : rang {Mp.rank()} (= |A| : seule solution nulle, il faut |A| >= 2h)")
