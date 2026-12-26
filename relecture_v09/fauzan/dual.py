# Proposition 5.4 : moteur exact minimal (indépendant du dépôt)
import sympy as sp, random, itertools
from sympy import Rational as Q, bernoulli
X = sp.symbols('X')
def mu_t(e): return (-1)**e*bernoulli(2*e+2)*(2*e+3)/Q(2)
def frac_of(a):
    # a = j + r, r in {1, 1/4, 3/4} ; renvoie (T,S, partie rationnelle de zeta(3,a))
    for r, T, S in [(Q(1), 1, 0), (Q(1, 4), 28, 1), (Q(3, 4), 28, -1)]:
        j = a - r
        if j.q == 1 and j >= 0:
            return T, S, -sum(1/(v+r)**3 for v in range(j))
    raise ValueError(a)
def node_rat(a, e):
    x = -a**2; T, S, rz = frac_of(a)
    ra = a**2*rz - 1/(2*a) - Q(1, 2)
    return sum(x**(e-1-k)*mu_t(k) for k in range(e)) + x**e*ra
def node_tr(a, e):
    x = -a**2; T, S, _ = frac_of(a)
    return x**e*a**2*T, x**e*a**2*S      # coeffs de zeta(3), pi^3
def systeme(A, degQ, h):
    rows = []
    for e in range(2*h-1):
        rows.append([node_rat(a, e) for a in A] + [mu_t(e+k) for k in range(degQ+1)])
    return sp.Matrix(rows)
def P_direct(A, c, h):
    B = [sum(ci*node_tr(a, e)[0] for a, ci in zip(A, c)) for e in range(2*h-1)]
    G = [sum(ci*node_tr(a, e)[1] for a, ci in zip(A, c)) for e in range(2*h-1)]
    return sp.expand(sp.Matrix(h, h, lambda i, j: G[i+j]+X*B[i+j]).det())
def P_CB(A, c, h):
    tot = 0
    for S in itertools.combinations(range(len(A)), h):
        v = 1
        for i, j in itertools.combinations(S, 2): v *= (A[i]**2-A[j]**2)**2
        for i in S:
            T, Sa, _ = frac_of(A[i]); v *= c[i]*A[i]**2*(T*X+Sa)
        tot += v
    return sp.expand(tot)
