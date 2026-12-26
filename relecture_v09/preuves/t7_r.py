# Remarque 4.2 : condition Li_3 dépendant de r : S_o - 3r S_e = 0 (niveau 2). Recherche des r rationnels exceptionnels.
import lib, flint, random
from fractions import Fraction as Fr
random.seed(7)
def rows_r(N,s,M,r):
    Ps=[lib.monomial(e) for e in range(M+1)]
    rows=[]
    for P in Ps:
        for k in range(2,s+2):
            j=k-1
            re=lib.level_vec(N,s,P,j,'re'); im=lib.level_vec(N,s,P,j,'im')
            if k==3:
                # S_e = re ; S_o = -im  ->  S_o - 3 r S_e
                rows.append([-a-3*r*b for a,b in zip(im,re)])
            else:
                rows.append(re); rows.append(im)
    return rows+lib.dec_rows(N,s,M)
def detpoly(N,s,M,mode,R):
    pts=list(range(M+3)); vals=[]
    for x in pts:
        A=lib.mat(rows_r(N,s,M,Fr(x)),s*(N+1))
        S = R*A if mode=='col' else A*R
        vals.append(S.det())
    import sympy
    X=sympy.Symbol('X')
    p=sympy.interpolate([(x,sympy.Rational(int(v.p),int(v.q))) for x,v in zip(pts,vals)],X)
    return sympy.Poly(p,X)
def randmat(m,n): return flint.fmpq_mat(m,n,[random.randint(-3,3) for _ in range(m*n)])
out=[]
for s in [2,3]:
    for N in range(4,19):
        n=lib.counts(N); no=n[1]+n[3]; mm=min(2*n[0],2*n[2],no); mp_=2*n[0]; nc=s*(N+1)
        for M in range(0,mp_+2):
            neq=2*s*(M+1)
            if M+1<=mm: mode='row'
            elif M+1>=mp_: mode='col'
            else: continue
            if mode=='row': Rs=[randmat(nc,neq) for _ in range(2)]
            else: Rs=[randmat(nc,neq) for _ in range(2)]
            polys=[detpoly(N,s,M,mode,R) for R in Rs]
            import sympy
            if polys[0].is_zero or polys[1].is_zero: out.append(('poly nul',s,N,M,mode)); continue
            g=sympy.gcd(polys[0],polys[1])
            cands=[rt for rt in sympy.roots(g,filter='Q').keys()] if g.degree()>0 else []
            # vérification exacte
            for r in cands:
                A=lib.mat(rows_r(N,s,M,Fr(int(sympy.fraction(r)[0]),int(sympy.fraction(r)[1]))),nc); rk=A.rank()
                ok = (rk==neq) if mode=='row' else (rk==nc)
                if not ok: out.append((s,N,M,mode,str(r),rk,neq,nc))
            if cands: print('candidats',s,N,M,mode,cands)
print('r exceptionnels rationnels :',out)
