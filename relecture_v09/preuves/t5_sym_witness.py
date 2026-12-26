# Témoin : F symétrique à pôles pairs seuls, s=3, N=16, sigma=+1, L=12 ; coefficients formels de Li_k(i).
import lib, flint
from fractions import Fraction as Fr
from t4_sym import sym_basis
N,s,sigma,L=16,3,1,12
B=sym_basis(N,s,sigma,lambda p:p%2==0)
Ps=[lib.monomial(2*i,Fr(N,2)) for i in range(L+1)]
rows=lib.target_rows(N,s,Ps,'z3pi3')+lib.dec_rows(N,s,2*L)
nc=(N+1)*s
AB=lib.mat(rows,nc)*lib.mat(B,nc).transpose()
# noyau
import sympy
M=sympy.Matrix(AB.nrows(),AB.ncols(),lambda i,j: sympy.Rational(int(AB[i,j].p),int(AB[i,j].q)))
ns=M.nullspace(); print('dim noyau',len(ns))
v=ns[0]
c=[sum(Fr(int(sympy.fraction(v[k])[0]),int(sympy.fraction(v[k])[1]))*B[k][idx] for k in range(len(B))) for idx in range(nc)]
print('poles impairs nuls:',all(c[p*s+r]==0 for p in range(1,N+1,2) for r in range(s)))
# coefficients formels de Li_k(i): -(k-1) sum_p (-i)^p [FP]_{p,k-1}
for i,P in enumerate(Ps):
    out=[]
    for k in range(2,s+2):
        re=sum(a*b for a,b in zip(lib.level_vec(N,s,P,k-1,'re'),c)); im=sum(a*b for a,b in zip(lib.level_vec(N,s,P,k-1,'im'),c))
        out.append((k,-(k-1)*re,-(k-1)*im))
    print(i,[(k,str(a),str(b)) for k,a,b in out][:3])
# decroissance: verif
print('dec ok', all(sum(a*b for a,b in zip(r,c))==0 for r in lib.dec_rows(N,s,2*L)))
