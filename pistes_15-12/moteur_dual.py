# Moteur du schéma dual (note v0.7.1, proposition « schéma dual », 15/12/2026).
# Schéma « un seul poids, partie rationnelle tuée » dans la classe de Fauzan.
# Entrées mu(t^e W) = B_e zeta(3) + G_e pi^3 (partie rationnelle nulle), e <= 2h-2.
# Alors det[mu(t^{i+j}W)] = pi^{3h} P(rho), P(X) = det[G + X B], rho = zeta(3)/pi^3.
import sys
from sympy import Rational as Q, bernoulli, Matrix, symbols, zeros, Poly
import mpmath as mp
mp.mp.dps = 40

def mu_t(k):  # mu(t^k) = (-1)^k B_{2k+2} (2k+3)/2
    return (-1)**k * bernoulli(2*k+2) * Q(2*k+3, 2)

def decomp_hurwitz(a):
    """zeta(3,a) = T zeta(3) + S pi^3 + r, a dans Z>=1, Z+1/4, Z+3/4 (a>0)."""
    f = a - (a.p // a.q)  # partie fractionnaire
    if f == 0:
        T, S, base = 1, 0, Q(1)
    elif f == Q(1, 4):
        T, S, base = 28, 1, Q(1, 4)
    elif f == Q(3, 4):
        T, S, base = 28, -1, Q(3, 4)
    else:
        raise ValueError(a)
    n = a - base
    r = -sum((base + j)**-3 for j in range(int(n)))
    return T, S, r

def comps_pole(a, e):
    """mu(t^e/(t+a^2)) = R + Bz zeta(3) + Gp pi^3."""
    T, S, r = decomp_hurwitz(a)
    x = -a**2
    R = sum(x**(e-1-k) * mu_t(k) for k in range(e))
    # mu(1/(t+a^2)) = a^2 zeta(3,a) - 1/(2a) - 1/2
    R += x**e * (a**2 * r - 1/(2*a) - Q(1, 2))
    return R, x**e * a**2 * T, x**e * a**2 * S

def systeme(nodes, degQ, h):
    rows = 2*h - 1
    ncol = len(nodes) + degQ + 1
    Mr = zeros(rows, ncol); Mb = zeros(rows, ncol); Mg = zeros(rows, ncol)
    for e in range(rows):
        for j, a in enumerate(nodes):
            R, Bz, Gp = comps_pole(a, e)
            Mr[e, j], Mb[e, j], Mg[e, j] = R, Bz, Gp
        for k in range(degQ + 1):
            Mr[e, len(nodes)+k] = mu_t(e+k)
    return Mr, Mb, Mg

def mu_num(W):  # intégrale directe de mu(W), W fonction de t
    def wdens(y):
        f2 = 4*mp.pi**2 * mp.exp(2*mp.pi*y)*(mp.exp(2*mp.pi*y)+1)/(mp.exp(2*mp.pi*y)-1)**3
        return y**3 * f2
    return mp.quad(lambda y: W(y**2)*wdens(y), [0, 1, 5, mp.inf])

def noeuds(nz, nq):
    return [Q(j) for j in range(1, nz+1)] + [Q(4*j+1, 4) for j in range(nq)]

