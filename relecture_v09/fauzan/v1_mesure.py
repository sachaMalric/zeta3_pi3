import mpmath as mp
mp.mp.dps=30
f=lambda y: 1/mp.expm1(2*mp.pi*y)
w=lambda y: y**3*mp.diff(f,y,2)
def w2(y):  # closed form y^3 f''
    E=mp.exp(2*mp.pi*y); return y**3*4*mp.pi**2*E*(E+1)/(E-1)**3
def mu(R): return mp.quad(lambda y: R(y**2)*w2(y),[0,1,5,20,mp.inf])
for e in range(5):
    print('a)',e, mu(lambda t:t**e), (-1)**e*mp.bernoulli(2*e+2)*(2*e+3)/2)
for a in [mp.mpf(1),mp.mpf(1)/4,mp.mpf(3)/4,mp.mpf(5)/4,mp.mpf(7)/3]:
    print('b)',a, mu(lambda t:1/(t+a**2)), a**2*mp.zeta(3,a)-1/(2*a)-mp.mpf(1)/2)
print('z(3,1/4)',mp.zeta(3,0.25)-(28*mp.zeta(3)+mp.pi**3), mp.zeta(3,0.75)-(28*mp.zeta(3)-mp.pi**3))
# a<0 test: node a=-1/4 (in Z+3/4): mu depends on a^2 only
a=-mp.mpf(1)/4
print('a=-1/4: mu =',mu(lambda t:1/(t+a**2)),' formula with Z+3/4 class (a^2 zeta(3,3/4)+...):', a**2*(28*mp.zeta(3)-mp.pi**3))
# chi4 / tiers
g=lambda x: mp.cos(mp.pi*x)/mp.sin(mp.pi*x)**3
for x in [mp.mpf(1)/3, mp.mpf(1)/4, mp.mpf(5)/2+mp.mpf(1)/7, mp.mpf(7)/4]:
    print('chi4',x, mp.zeta(3,x)-mp.zeta(3,1-x) - mp.pi**3*g(x) if x<1 else mp.hurwitz(3,x)-mp.hurwitz(3,1-x)-mp.pi**3*g(x))
print(g(mp.mpf(1)/3), 4/(3*mp.sqrt(3)))
