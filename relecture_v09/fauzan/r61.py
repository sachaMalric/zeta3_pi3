# Remarque 6.1 : triplets, déterminant, Dirichlet Q=1666486
from mpmath import mp, zeta, pi, polylog, mpc, log, nint, fabs
import sympy as sp
mp.dps = 40
I = mpc(0, 1)
def E(F_terms):  # E_F(1) = sum_m i^m F'(m) par sommation directe accélérée via Li
    pass
# calcul direct des trois E via polylog (formules dérivées à la main) et contrôle par somme brute
def brute(Fp, M=200000):
    s = mpc(0); z = mpc(1)
    for m in range(1, M):
        z *= I; s += z*Fp(m)
    return s
L3 = polylog(3, I)
cands = {'t^-2': (lambda m: -2/mp.mpf(m)**3, -2*L3),
         '(t+2)^-2': (lambda m: -2/mp.mpf(m+2)**3, 2*L3-2*I+mp.mpf(1)/4),
         '1/t-1/(t+4)': (lambda m: -1/mp.mpf(m)**2+1/mp.mpf(m+4)**2, mp.mpf(3)/16-8*I/9)}
mp.dps = 20
for k, (Fp, forme) in cands.items():
    print(k, 'écart brut/forme close :', abs(brute(Fp, 40000)-forme))
mp.dps = 40
M = sp.Matrix([[sp.Rational(-1, 16), 0, 0], [sp.Rational(1, 16), sp.Rational(1, 12), 2], [0, sp.Rational(1, 16), sp.Rational(8, 9)]])
print('det =', M.det())
Qn, P, Pp = 1666486, 2003211, 51671526
z3, p3 = zeta(3), pi**3
print('nint :', nint(Qn*z3) == P, nint(Qn*p3) == Pp)
m = max(fabs(Qn*z3-P), fabs(Qn*p3-Pp))
print('max =', m, ' Q^-1/2 =', mp.mpf(Qn)**-0.5, ' log max =', log(m))
