# Bibliothèque indépendante : construit les conditions directement depuis (-i)^p et le développement à l'infini.
from fractions import Fraction as Fr
from math import comb
import flint

def cpow_mi(p):
    # (-i)^p -> (re, im) entiers
    return [(1,0),(0,-1),(-1,0),(0,1)][p%4]

def deriv_coef(Pcoeffs, x, k):
    # P^{(k)}(x)/k! ; Pcoeffs liste monomes en t
    return sum(comb(d,k)*Pcoeffs[d]*Fr(x)**(d-k) for d in range(k,len(Pcoeffs)))

def level_vec(N,s,P,j,part,sel=lambda p:True):
    # coefficient sur c_{p,r} de part(sum_p (-i)^p [FP]_{p,j}), part in 're','im'
    v=[Fr(0)]*((N+1)*s)
    for p in range(N+1):
        if not sel(p): continue
        re,im=cpow_mi(p); w = re if part=='re' else im
        if w==0: continue
        for r in range(j,s+1):
            v[p*s+r-1]+=w*deriv_coef(P,-p,r-j)
    return v

def dec_rows(N,s,M):
    # coefficients de t^{-n}, n=1..M+1, du developpement de F a l'infini
    rows=[]
    for n in range(1,M+2):
        v=[Fr(0)]*((N+1)*s)
        for p in range(N+1):
            for r in range(1,min(s,n)+1):
                v[p*s+r-1]+=Fr(binom_neg(r,n-r))*Fr(p)**(n-r)
        rows.append(v)
    return rows

def binom_neg(r,k):
    # coefficient de x^k dans (1+x)^{-r}
    return (-1)**k*comb(r+k-1,k)

def monomial(e,shift=Fr(0)):
    # (t+shift)^e en coefficients
    return [comb(e,d)*shift**(e-d) for d in range(e+1)]

def target_rows(N,s,Ps,target):
    rows=[]
    for P in Ps:
        for k in range(2,s+2):
            j=k-1
            if target=='z3pi3':
                if k==3: rows.append(level_vec(N,s,P,j,'im'))
                else:
                    rows.append(level_vec(N,s,P,j,'re')); rows.append(level_vec(N,s,P,j,'im'))
            elif target=='catalan':
                if k==2: rows.append(level_vec(N,s,P,j,'im'))
                else:
                    rows.append(level_vec(N,s,P,j,'re')); rows.append(level_vec(N,s,P,j,'im'))
            elif target=='z3':
                # untwisted: weight 1, kill zeta(k) k>=4 (zeta(2) killed by decroissance)
                if k>=4:
                    v=[Fr(0)]*((N+1)*s)
                    for p in range(N+1):
                        for r in range(j,s+1): v[p*s+r-1]+=deriv_coef(P,-p,r-j)
                    rows.append(v)
    return rows

def mat(rows,ncols):
    if not rows: return flint.fmpq_mat(0,ncols)
    return flint.fmpq_mat(len(rows),ncols,[flint.fmpq(Fr(x).numerator,Fr(x).denominator) for r in rows for x in r])

def rank(rows,ncols):
    if not rows: return 0
    return mat(rows,ncols).rank()

def counts(N):
    n=[sum(1 for p in range(N+1) if p%4==c) for c in range(4)]
    return n
