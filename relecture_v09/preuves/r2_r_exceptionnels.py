# Remarque 4.2 : valeurs exceptionnelles de r (chute de rang) au seuil M+1 >= m_+ (côté "espace nul")
import sys, random; sys.path.insert(0,'/home/user/zeta3_pi3')
from fractions import Fraction as Fr
from obstruction_general import level_row, dec_row, monomial, counts, even, odd
import flint, sympy
def rows_AB(N,s,M):
    A=[];B=[]
    for d in range(M+1):
        P=monomial(d)
        for k in range(2,s+2):
            j=k-1; e=level_row(N,s,P,j,even); o=level_row(N,s,P,j,odd)
            if k==3: A.append(o); B.append([-3*x for x in e])
            else:
                A+= [e,o]; B+= [[0]*len(e)]*2
        r=dec_row(N,s,P); A.append(r); B.append([0]*len(r))
    return A,B
def detpoly(A,B,n,seed):
    rnd=random.Random(seed); m=len(A)
    C=[[rnd.randint(-5,5) for _ in range(m)] for _ in range(n)]
    def comb(X): return [[sum(C[i][k]*X[k][j] for k in range(m)) for j in range(n)] for i in range(n)]
    SA=comb(A); SB=comb(B)
    # det(SA + r SB) degré <= rang(SB) <= n ; interpolation
    xs=list(range(n+1)); ys=[]
    for x in xs:
        Mx=flint.fmpq_mat(n,n,[ (lambda q: flint.fmpq(q.numerator,q.denominator))(Fr(SA[i][j]+x*SB[i][j])) for i in range(n) for j in range(n)])
        ys.append(Mx.det())
    r=sympy.Symbol('r')
    return sympy.interpolate(list(zip(xs,[sympy.Rational(int(y.p),int(y.q)) for y in ys])), r), r
for s in (2,3):
  for N in range(2,15):
    n,no=counts(N); mp=max(2*n[0],2*n[2],no)
    M=mp-1
    A,B=rows_AB(N,s,M); nn=s*(N+1)
    if len(A)<nn: print("moins de lignes que d'inconnues ?",N,s); continue
    p1,r=detpoly(A,B,nn,1); p2,_=detpoly(A,B,nn,2); p3,_=detpoly(A,B,nn,3)
    g=sympy.gcd(sympy.gcd(sympy.Poly(p1,r),sympy.Poly(p2,r)),sympy.Poly(p3,r))
    roots=[x for x in sympy.roots(g,filter='Q') ] if g.degree()>0 else []
    print(f"s={s} N={N} M={M} (m+={mp}) : pgcd des mineurs ~ {sympy.factor(g.as_expr())}  racines rationnelles: {roots}",flush=True)
