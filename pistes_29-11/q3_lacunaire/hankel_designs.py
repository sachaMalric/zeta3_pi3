"""Q3 : déterminant de Hankel construit sur les designs (sans oracle).
Tordu (zeta(3)/pi^3) : F antisymétrique lacunaire (scan1.design_tordu), moments PAIRS u^{2m}, u = t + n (l'antisymétrie
est conservée, donc aucun parasite pour s <= 3 ; vérifié exactement). Pour chaque moment, E = C Li_3(i) + alpha + i beta,
q = C/32, L1 = q zeta(3) - alpha/3, L2 = q pi^3 + beta. Sous l'hypothèse zeta(3) = X pi^3, L1 - X L2 = -alpha/3 - X beta.
  P(X) = det[ -alpha_{i+j}/3 - X beta_{i+j} ]_{i,j<K}  (exact, Q[X]),  et  P(rho) = det[L1 - rho L2] avec rho = zeta(3)/pi^3.
Contrôle (zeta(3)) : F d'Apéry (pôles doubles 0..N, zéros doubles 1..L), moments (t+1/2)^e, P(X) = det[re_{i+j} + X C_{i+j}],
évalué en X = zeta(3).  Marge = log|P_prim(valeur)|, P_prim = polynôme entier primitif proportionnel à P (il contient déjà log(dén/contenu))  (évaluation finale numérique, non certifiée)."""
import sys, math, time
from flint import fmpq, fmpq_mat, fmpq_poly
import mpmath as mp
from moteur import forms

def lagrange(xs, ys):
    P = fmpq_poly([0])
    for i, xi in enumerate(xs):
        Lp = fmpq_poly([1]); d = fmpq(1)
        for j, xj in enumerate(xs):
            if j != i:
                Lp *= fmpq_poly([-xj, 1]); d *= (xi - xj)
        P += Lp * (ys[i] / d)
    return P

def det_poly(A, B, K):
    xs = [fmpq(x) for x in range(K + 1)]
    vals = [fmpq_mat(K, K, [A[i + j] + x * B[i + j] for i in range(K) for j in range(K)]).det() for x in xs]
    return lagrange(xs, vals)

def margin(P, xi):
    cs = P.coeffs(); D = 1
    for c in cs: D = math.lcm(D, int(c.q))
    ints = [int(c.p) * (D // int(c.q)) for c in cs]; g = 0
    for v in ints: g = math.gcd(g, abs(v))
    ints = [v // g for v in ints]
    digits = max(len(str(abs(v))) for v in ints if v) + 50
    mp.mp.dps = digits + 50
    X = xi()
    val = mp.fsum(mp.mpf(v) * X ** i for i, v in enumerate(ints))
    return math.log(D) - math.log(g), float(mp.log(abs(val)))

def tordu(n, s, r, K):
    N = 2 * n; mmax = 2 * K - 2
    L = (s * (n + 1) - 2 - 1 - 2 * mmax) // (2 * r)
    poles = list(range(0, N + 1, 2))
    A = []; B = []
    for m in range(mmax + 1):
        roots = [(fmpq(-n), 1 + 2 * m)] + [(fmpq(j), r) for j in range(1, L + 1)] + [(fmpq(-N - j), r) for j in range(1, L + 1)]
        C, re, im, par = forms(roots, poles, s, True)
        assert not par
        A.append(-re / 3); B.append(-im)          # -alpha/3 - X beta   (alpha = re, beta = im)
    P = det_poly(A, B, K)
    return margin(P, lambda: mp.zeta(3) / mp.pi ** 3), N, L

def apery(N, K, r=2, s=2):
    emax = 2 * K - 2
    L = (s * (N + 1) - 2 - emax) // r
    poles = list(range(0, N + 1))
    A = []; B = []
    for e in range(emax + 1):
        roots = [(fmpq(-1, 2), e)] if e else []
        roots = roots + [(fmpq(j), r) for j in range(1, L + 1)]
        C, re, im, par = forms(roots, poles, s, False)
        assert not par
        A.append(re); B.append(C)
    P = det_poly(A, B, K)
    return margin(P, lambda: mp.zeta(3)), L

if __name__ == "__main__":
    print("contrôle Apéry (zeta(3)) : marge = log|P_prim(zeta(3))|")
    for N, K in [(20, 1), (20, 4), (30, 6), (40, 8)]:
        t = time.time(); (ln, lv), L = apery(N, K)
        print(f"  N={N} K={K} L={L}: log(D/g)/N={ln/N:+.2f}  log|P(X)|/N={(lv-ln)/N:+.2f}  marge/N={lv/N:+.3f}  marge/(K N)={lv/(K*N):+.3f}  ({time.time()-t:.0f}s)", flush=True)
    print("tordu lacunaire (zeta(3)/pi^3), moments pairs en u")
    for s, r in [(2, 2), (3, 2), (3, 3)]:
        for n, K in [(21, 1), (21, 3), (31, 4), (41, 6)]:
            t = time.time(); (ln, lv), N, L = tordu(n, s, r, K)
            print(f"  s={s} r={r} N={N} K={K} L={L}: log(D/g)/N={ln/N:+.2f}  log|P(X)|/N={(lv-ln)/N:+.2f}  marge/N={lv/N:+.3f}  marge/(K N)={lv/(K*N):+.3f}  ({time.time()-t:.0f}s)", flush=True)
