# Contrôle de la mesure de poids 2 du bilan (calibrage Catalan)
from mpmath import mp, quad, exp, pi, zeta, bernoulli, inf, mpf, catalan
mp.dps = 30
def w2(y):
    E = exp(2*pi*y); return y**2*2*pi*E/(E-1)**2      # -y^2 f'(y) > 0
mu2 = lambda R: quad(lambda y: R(y**2)*w2(y), [0, 1, 5, inf])
for e in range(3): print('e=%d' % e, mu2(lambda t: t**e), (-1)**e*bernoulli(2*e+2)/2)
for a in [mpf(1)/4, mpf(3)/4, mpf(2), mpf(9)/4]:
    print('a=%s' % a, mu2(lambda t: 1/(t+a**2)) - (a/2*zeta(2, a)-1/(4*a)-mpf(1)/2))
print(zeta(2, mpf(1)/4)-pi**2-8*catalan, zeta(2, mpf(3)/4)-pi**2+8*catalan)
