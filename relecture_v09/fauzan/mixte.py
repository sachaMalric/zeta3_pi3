# Remarque 5.6 : dimension de l'espace V des couples (W1,W2) (résidus seuls, sans partie polynomiale)
# conditions e<h : (i) sum T rho2 x^e=0 ; (ii) sum S rho1 x^e=0 ; (iii) sum T rho1 x^e = sum S rho2 x^e
import sympy as sp
from sympy import Rational as Q
def nodes(nZ, n1, n3):
    return [(Q(j), 1, 0) for j in range(1, nZ+1)] + [(j+Q(1, 4), 28, 1) for j in range(n1)] + [(j+Q(3, 4), 28, -1) for j in range(n3)]
def dims(A, h):
    n = len(A); rows = []
    for e in range(h):
        x = [(-a*a)**e for a, T, S in A]
        rows.append([0]*n + [T*xx for (a, T, S), xx in zip(A, x)])
        rows.append([S*xx for (a, T, S), xx in zip(A, x)] + [0]*n)
        rows.append([T*xx for (a, T, S), xx in zip(A, x)] + [-S*xx for (a, T, S), xx in zip(A, x)])
    M = sp.Matrix(rows); ker = M.nullspace()
    Bimg = sp.Matrix([[sum(S*(-a*a)**e*v[n+k] for k, (a, T, S) in enumerate(A)) for e in range(h)] for v in ker]) if ker else sp.zeros(1, h)
    return len(ker), Bimg.rank()
for (nZ, n1, n3) in [(3, 3, 0), (3, 2, 2), (4, 4, 0), (3, 3, 3)]:
    A = nodes(nZ, n1, n3)
    for h in range(2, len(A)+1):
        d, rb = dims(A, h)
        print('nZ,n1/4,n3/4=%s |A|=%d h=%d : dim V=%d (2|A|-3h=%d), rang des b=%d' % ((nZ, n1, n3), len(A), h, d, 2*len(A)-3*h, rb))
