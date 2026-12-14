"""Q3, piste 2-adique : structure de v_2(T(L)), T(L) = sum_k (-1)^k (n-2k) [C(n,k) C(2k+L,L) C(N-2k+L,L)]^2,
n = 2L+1, N = 2n (design tordu lacunaire s = 2, r = 2 ; on a toujours 4L = N-2).
1) v(L) = v_2(T(L)) pour L < 520 (calcul exact modulo 2^(2m+40), m = minimum des retenues de Kummer).
2) Règle de récurrence binaire : v(L) - v(L >> 1) selon les derniers chiffres binaires de L.
3) Borne v(L) <= 2 * (nombre de chiffres binaires de L).
4) Indice d'une congruence de type Lucas : rapport des parties impaires T(2L+e)/T(L) modulo 16."""
from math import comb
import collections
def v2(x): return (x & -x).bit_length() - 1
def car(a, b): return bin(a).count('1') + bin(b).count('1') - bin(a+b).count('1')
LMAX = 520
v = {}
for L in range(1, LMAX):
    n = 2*L + 1; N = 2*n
    m = min(car(k, n-k) + car(2*k, L) + car(N-2*k, L) for k in range(n+1))
    M = 2**(2*m + 40)
    T = sum((-1)**k * (n-2*k) * (comb(n,k)*comb(2*k+L,L)*comb(N-2*k+L,L))**2 % M for k in range(n+1)) % M
    v[L] = v2(T)
print("1) v_2(T(L)) pour L = 1..64 :")
for L in range(1, 65): print(f"   L={L:3d} = {bin(L)[2:]:>7s}  v={v[L]}")
print("\n2) Règles v(L) - v(L>>1) selon L mod 2^a (a = 6), sur L < %d :" % LMAX)
a = 6
for r in range(2**a):
    Ls = [L for L in v if L % 2**a == r and L >= 2**(a+1)]
    ds = sorted(set(v[L] - v[L >> 1] for L in Ls))
    print(f"   L ≡ {format(r, '06b')} : {ds}")
print("\n   Règles simples vérifiées sur tous les L < %d :" % LMAX)
chk = lambda cond, f: all(f(L) for L in v if cond(L) and L >= 2)
print("   L ≡ 01 (mod 4) : v(L) = v(L>>1) + 1 :", chk(lambda L: L % 4 == 1, lambda L: v[L] == v[L>>1] + 1))
print("   L ≡ 10, 11 (mod 4) : v(L) = v(L>>1) + 2 :", chk(lambda L: L % 4 >= 2, lambda L: v[L] == v[L>>1] + 2))
print("   L ≡ 000 (mod 8) : v(L) = v(L>>1) :", chk(lambda L: L % 8 == 0, lambda L: v[L] == v[L>>1]))
print("   L ≡ 100 (mod 8) : v(L) < v(L>>1) :", chk(lambda L: L % 8 == 4, lambda L: v[L] < v[L>>1]))
print("   => chaque chiffre binaire ajoute au plus 2 :", all(v[L] - v[L>>1] <= 2 for L in v if L >= 2))
print("\n3) max (v(L) - 2*bitlen(L)) =", max(v[L] - 2*L.bit_length() for L in v), " ; max v =", max(v.values()))
print("\n4) Rapport des parties impaires T(2L+e)/T(L) mod 16 (L < 128) :")
def T(L):
    n = 2*L + 1; N = 2*n
    return sum((-1)**k * (n-2*k) * (comb(n,k)*comb(2*k+L,L)*comb(N-2*k+L,L))**2 for k in range(n+1))
Ts = {L: T(L) for L in range(1, 258)}
odd = lambda x: x >> v2(x)
res = collections.defaultdict(set)
for L in range(1, 128):
    for e in (0, 1):
        r = (odd(Ts[2*L+e]) * pow(odd(Ts[L]), -1, 16)) % 16
        res[(L % 4, e)].add(r)
for key in sorted(res): print(f"   L ≡ {key[0]} (mod 4), e = {key[1]} : {sorted(res[key])}")
