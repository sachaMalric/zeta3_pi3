# Témoin F = 1/Q_0(t)^2, Q_0 = prod_{p=0 mod 4, p<=N}(t+p) : admissible + décroissante jusqu'au degré M = 2*floor(N/4), pour s=2..4.
import lib, sympy
from fractions import Fraction as Fr
t=sympy.Symbol('t')
for N in [5,8,12,13,19,24]:
    Q=sympy.prod([t+p for p in range(0,N+1,4)]); F=1/Q**2
    for s in [2,3,4]:
        c=[Fr(0)]*((N+1)*s)
        for p in range(0,N+1,4):
            ser=sympy.series(F*(t+p)**2,t,-p,2).removeO()  # (t+p)^2 F = a + b (t+p) + ...
            a=ser.subs(t,-p); b=sympy.diff(ser,t).subs(t,-p)
            c[p*s+1]=Fr(str(a)); c[p*s+0]=Fr(str(b))
        M=2*(N//4)
        rows=lib.target_rows(N,s,[lib.monomial(e) for e in range(M+1)],'z3pi3')+lib.dec_rows(N,s,M)
        ok=all(sum(x*y for x,y in zip(r,c))==0 for r in rows)
        rows2=lib.target_rows(N,s,[lib.monomial(e) for e in range(M+2)],'z3pi3')+lib.dec_rows(N,s,M+1)
        ok2=all(sum(x*y for x,y in zip(r,c))==0 for r in rows2)
        print(N,s,'M=',M,'ok',ok,' (M+1 ok?',ok2,')')
