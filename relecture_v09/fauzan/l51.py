# Lemme 5.1 : contrôles numériques (a), (b), g'', zeta(3,1/4)
from mpmath import mp, quad, exp, pi, zeta, bernoulli, inf, mpf, diff
import sympy as sp
mp.dps = 30
f = lambda y: 1/(exp(2*pi*y)-1)
w = lambda y: y**3*diff(f, y, 2) if y > 0 else mpf(1)/pi
# w explicite : y^3 f''(y), f'' = 4pi^2 e^{2pi y}(e^{2pi y}+1)/(e^{2pi y}-1)^3
def w(y):
    E = exp(2*pi*y)
    return y**3*4*pi**2*E*(E+1)/(E-1)**3
mu = lambda R: quad(lambda y: R(y**2)*w(y), [0, 1, 5, inf])
for e in range(4):
    print('a) e=%d'%e, mu(lambda t: t**e), (-1)**e*bernoulli(2*e+2)*(2*e+3)/2)
for a in [mpf(1)/4, mpf(3)/4, mpf(1), mpf(5)/4, mpf(7)/2]:
    print('b) a=%s'%a, mu(lambda t: 1/(t+a**2)), a**2*zeta(3, a)-1/(2*a)-mpf(1)/2)
print('zeta(3,1/4)-28z3-pi^3 =', zeta(3, mpf(1)/4)-28*zeta(3)-pi**3)
print('zeta(3,3/4)-28z3+pi^3 =', zeta(3, mpf(3)/4)-28*zeta(3)+pi**3)
print('zeta(3,1/2)-7z3 =', zeta(3, mpf(1)/2)-7*zeta(3))
y, A = sp.symbols('y a', positive=True)
g = y**3/(y**2+A**2)
print("g'' - formule :", sp.simplify(sp.diff(g, y, 2) - 2*A**2*(3*A**2*y-y**3)/(A**2+y**2)**3))
th = sp.atan(y/A)
print('sin3theta :', sp.simplify(sp.expand_trig(sp.sin(3*th)) - (3*A**2*y-y**3)/(A**2+y**2)**sp.Rational(3, 2)))
