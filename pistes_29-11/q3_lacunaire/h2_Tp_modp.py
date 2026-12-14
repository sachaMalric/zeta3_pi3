"""(H2) : T_p mod p pour le design tordu lacunaire s = 2 (scan1.design_tordu, r et L donnés), p premier dans ]N/2, N].
Formule fermée (démontrée, bilan_q3.md §7) : pour le pôle q = 2k (0 <= k <= n, N = 2n),
  c_{2k,2} = (-1)^{rL} (n-2k) [ (2k+L)!/(2k)! ]^r [ (N-2k+L)!/(N-2k)! ]^r / ( 4^n (k!)^2 ((n-k)!)^2 ),
  T_p = sum_{2k >= p} (-1)^k c_{2k,2}.
Réduction mod p : k!, (n-k)!, 4^n sont des unités ; un terme est nul mod p dès que p divise un des produits du numérateur.
(1) contrôle de la formule contre le moteur exact (N = 122, 242) ; (2) proportion delta des p qui ne divisent pas T_p, N jusqu'à 40 000."""
import sys, math, time
from sympy import primerange

def Tp_mod(p, n, L, r):
    N = 2 * n
    # factorielles mod p jusqu'à N + L (on ne les utilise que là où elles sont des unités ou nulles proprement)
    tot = 0
    for k in range((p + 1) // 2, n + 1):
        q = 2 * k
        # produits (q+1..q+L) et (N-q+1..N-q+L) : nuls mod p si un multiple de p y tombe
        if (q + L) // p > q // p or (N - q + L) // p > (N - q) // p:
            continue
        num = (n - q) % p
        a = 1
        for j in range(1, L + 1):
            a = a * ((q + j) % p) * ((N - q + j) % p) % p
        num = num * pow(a, r, p) % p
        den = pow(4, n, p) * pow(math.factorial(k) % p * (math.factorial(n - k) % p) % p, 2, p) % p
        tot = (tot + (-1) ** k * num * pow(den, p - 2, p)) % p
    return tot

def Tp_mod_fast(p, n, L, r, fact):
    N = 2 * n; tot = 0
    for k in range((p + 1) // 2, n + 1):
        q = 2 * k
        if (q + L) // p > q // p or (N - q + L) // p > (N - q) // p:
            continue
        # (q+L)!/q! mod p, sans multiple de p dans ]q, q+L] : on travaille avec les restes
        def prod(lo, hi):   # prod_{lo < x <= hi} x mod p, aucun multiple de p dedans
            a, b = lo % p, hi % p
            if b >= a:
                return fact[b] * pow(fact[a], p - 2, p) % p
            return fact[p - 1] * pow(fact[a], p - 2, p) % p * fact[b] % p
        num = (n - q) % p * pow(prod(q, q + L) * prod(N - q, N - q + L) % p, r, p) % p
        den = pow(4, n, p) * pow(fact[k] * fact[n - k] % p, 2, p) % p
        tot = (tot + (-1) ** k * num * pow(den, p - 2, p)) % p
    return tot

if __name__ == "__main__":
    sys.path.insert(0, '.')
    from moteur import partial_fractions
    from scan1 import design_tordu
    print("(1) contrôle de la formule fermée contre le moteur exact")
    for n in (61, 121):
        roots, poles, N, L = design_tordu(n, 2, 2)
        pf = partial_fractions(roots, poles, 2)
        ok = 0; ps = list(primerange(N // 2 + 1, N + 1))
        for p in ps:
            T = sum((1 if q % 4 == 0 else -1) * pf[q][1] for q in poles if q >= p)
            exact = int(T.p) % p * pow(int(T.q) % p, p - 2, p) % p
            ok += (exact == Tp_mod(p, n, L, 2))
        print(f"   N={N}: {ok}/{len(ps)} accords")
    print("(2) delta = proportion des p de ]N/2, N] ne divisant pas T_p  (r = 2, L comme dans scan1 : L = (2(n+1)-3)//4)")
    for n in (501, 1001, 2501, 5001, 10001, 20001):
        t = time.time(); N = 2 * n; L = (2 * (n + 1) - 3) // 4
        ps = list(primerange(N // 2 + 1, N + 1)); nz = 0; zeros = []
        for p in ps:
            fact = [1] * p
            for x in range(1, p): fact[x] = fact[x - 1] * x % p
            v = Tp_mod_fast(p, n, L, 2, fact)
            nz += (v != 0)
            if v == 0: zeros.append(p)
        print(f"   N={N}: {nz}/{len(ps)} premiers ne divisent pas T_p  (delta = {nz/len(ps):.4f}) ; diviseurs : {zeros[:8]}  ({time.time()-t:.0f}s)", flush=True)
