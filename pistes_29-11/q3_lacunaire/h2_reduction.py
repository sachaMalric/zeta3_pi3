"""(H2) : réduction p | T_p  <=>  p | S(N-p) (bilan_q3.md §8). Contrôles : zéros (N = 1002, 2002), rapport terme à terme constant."""
import sys; sys.path.insert(0,'.')
from fractions import Fraction as Fr
from math import factorial, comb
from sympy import primerange, factorint
from h2_Tp_modp import Tp_mod_fast

def binomQ(x, k):  # C(x, k) pour x rationnel
    r = Fr(1)
    for i in range(k): r = r * (x - i) / (i + 1)
    return r
def dfact(a):  # a!! pour a impair >= -1
    r = 1
    while a > 1: r *= a; a -= 2
    return r
def S(m):
    l = Fr(m - 2, 4); tot = Fr(0)
    for k in range(0, (m - 1) // 2 + 1):
        q = 2 * k; c = (m - q + 1) // 2
        t = (-1) ** k * (Fr(m, 2) - q) * binomQ(l + q, q) ** 2 * binomQ(l + m - q, m - q) ** 2 * Fr(4 ** c, dfact(2 * c - 1) ** 2) / factorial(k) ** 2
        tot += t
    return tot
# test : rapport T_p / [(L!)^4 2^{-m-1} S(m)] mod p
for N in (1002, 2002):
    n = N // 2; L = (2 * (n + 1) - 3) // 4
    ratios = set(); agree = 0; tot = 0
    for p in primerange(N // 2 + 1, N + 1):
        m = N - p; s = S(m)
        fact = [1] * p
        for x in range(1, p): fact[x] = fact[x - 1] * x % p
        T = Tp_mod_fast(p, n, L, 2, fact)
        sv = s.numerator % p * pow(s.denominator % p, p - 2, p) % p
        pred = pow(fact[L], 4, p) * pow(pow(2, m + 1, p), p - 2, p) * sv % p
        tot += 1; agree += ((T == 0) == (sv == 0))
        if pred: ratios.add(T * pow(pred, p - 2, p) % p if T else 0)
    print(N, "accord zéros", agree, "/", tot, " rapports T/pred :", {r if r < 3 else r - p for r in ratios} if len(ratios) < 6 else len(ratios))

print("rapport terme à terme (tête de la somme, q' = N - q)")
for N in (1002,):
    n = N // 2; L = (2 * (n + 1) - 3) // 4
    for p in list(primerange(N // 2 + 1, N + 1))[:6]:
        m = N - p; l = Fr(m - 2, 4); rs = set()
        for k in range(0, (m - 1) // 2 + 1):
            q = 2 * k  # pôle de tête ; pôle de queue Q = N - q, K = n - k
            Q = N - q; K = n - k
            # terme exact (-1)^K c_{Q,2} mod p
            num = (n - Q) % p
            a = 1
            for j in range(1, L + 1): a = a * ((Q + j) % p) * ((N - Q + j) % p) % p
            den = pow(4, n, p) * pow(factorial(K) % p * (factorial(n - K) % p) % p, 2, p) % p
            exact = (-1) ** K * num * a * a % p * pow(den, p - 2, p) % p
            c = (m - q + 1) // 2
            t = (-1) ** k * (Fr(m, 2) - q) * binomQ(l + q, q) ** 2 * binomQ(l + m - q, m - q) ** 2 * Fr(4 ** c, dfact(2 * c - 1) ** 2) / factorial(k) ** 2
            tv = t.numerator % p * pow(t.denominator % p, p - 2, p) % p
            if exact and tv: rs.add(exact * pow(tv, p - 2, p) % p)
            elif exact or tv: rs.add('Z')
        print(p, m, rs)
