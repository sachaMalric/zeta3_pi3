"""Q3, contournement de (H2) par la part 2-adique des dénominateurs (design tordu lacunaire s = 2, r = 2).

Fait de base : pour un vecteur rationnel x = (q, re/3, im), le facteur λ qui le rend primitif entier vaut
lcm(dén.)/pgcd(num.), et v_p(λ) = -min_i v_p(x_i). Donc v_2(λ) >= -v_2(q).

Formule exacte : c_{2k,2} = (n-2k) (L!)^4 C(n,k)^2 C(2k+L,L)^2 C(N-2k+L,L)^2 / (4^n n!^2), d'où
q = C/32 = -(L!)^4 T / (16 * 4^n * n!^2), T = sum_k (-1)^k (n-2k) [C(n,k) C(2k+L,L) C(N-2k+L,L)]^2 (entier),
et, avec 4L = N-2 et Legendre, -v_2(q) = N + 6 + 4 s_2(L) - 2 s_2(n) - v_2(T).

Partie 1 : contrôle de la formule contre le moteur exact. Partie 2 : v_2(T), m = min des retenues de Kummer,
|S| = nombre de termes de valuation minimale 2m, sigma = somme des (-1)^k (n-2k) sur S. Partie 3 : pgcd des
numérateurs G (un premier qui divise les trois numérateurs ferait baisser λ)."""
import sys, math, collections
from math import comb
from moteur import forms
from scan1 import design_tordu

def v2(x): return (x & -x).bit_length() - 1
def s2(x): return bin(x).count('1')
def car(a, b): return s2(a) + s2(b) - s2(a + b)
def v2q(x): return v2(abs(int(x.p))) - v2(int(x.q))

print("1) Formule -v2(q) = N + 6 + 4 s2(L) - 2 s2(n) - v2(T), contrôle contre le moteur exact")
for n in range(11, 100, 8):
    roots, poles, N, L = design_tordu(n, 2, 2)
    C, re, im, _ = forms(roots, poles, 2, True)
    T = sum((-1)**k * (n-2*k) * (comb(n,k)*comb(2*k+L,L)*comb(N-2*k+L,L))**2 for k in range(n+1))
    lhs = -v2q(C/32); rhs = N + 6 + 4*s2(L) - 2*s2(n) - v2(T)
    nums = [abs(int(v.p)) for v in (C/32, re/3, im)]; G = 0
    for x in nums: G = math.gcd(G, x)
    print(f"   N={N:4d}: -v2(q) = {lhs:4d}, formule = {rhs:4d}, {'OK' if lhs == rhs else 'ÉCHEC'} ; pgcd des numérateurs G = {G}", flush=True)

print("\n2) v2(T) pour N = 62 .. 3202 (n impair), calcul modulo 2^(2m+60)")
res = []
for n in range(31, 1602, 2):
    N = 2*n; L = (2*(n+1) - 3)//4
    vals = [car(k, n-k) + car(2*k, L) + car(N-2*k, L) for k in range(n+1)]
    m = min(vals); S = [k for k in range(n+1) if vals[k] == m]
    sig = sum((-1)**k * (n-2*k) for k in S)
    M = 2**(2*m + 60)
    T = sum((-1)**k * (n-2*k) * (comb(n,k)*comb(2*k+L,L)*comb(N-2*k+L,L))**2 % M for k in range(n+1)) % M
    res.append((n, N, m, len(S), v2(sig), v2(T), N + 6 + 4*s2(L) - 2*s2(n) - v2(T)))
for r in res[::50]:
    print(f"   N={r[1]:5d}: m={r[2]}, |S|={r[3]:3d}, v2(sigma)={r[4]}, v2(T)={r[5]:2d}, -v2(q)={r[6]} ({r[6]/r[1]:.4f} N)")
print(f"   max v2(T) = {max(r[5] for r in res)} ; max v2(T)/N = {max(r[5]/r[1] for r in res):.4f} (il suffirait de < 0,22)")
print(f"   min -v2(q)/N = {min(r[6]/r[1] for r in res):.4f} ; donc log(λ_2)/N >= {math.log(2)*min(r[6]/r[1] for r in res):.4f} > 0,5402")
print(f"   max m = {max(r[2] for r in res)}")
print(f"   v2(T) = 2m + v2(sigma) : {sum(1 for r in res if r[5] == 2*r[2] + r[4])}/{len(res)}")
print(f"   |S| : {collections.Counter(r[3] for r in res).most_common(8)}")
