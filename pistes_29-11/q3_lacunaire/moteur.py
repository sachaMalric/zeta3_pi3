"""
Moteur exact pour Q3 (cas lacunaire). Formes E = sum_{m>=1} w^m F'(m), w = i (tordu) ou w = 1 (contrôle zeta(3)),
F = A/B, B = prod_{p in poles} (t+p)^s, A = prod (t-a)^mult (racines rationnelles, hors pôles).
Tout est exact sur Q (python-flint) sauf l'évaluation finale de |forme|, faite en haute précision (mpmath).

Partie polaire en -p : g(eps) = F(-p+eps) * eps^s ; coefficients c_{p,j} (j = s, s-1, ...) par la dérivée logarithmique.
sum_{m>=1} w^m (m+p)^-k = w^{-p} (Li_k(w) - H_k(p)),  H_k(p) = sum_{u=1}^{p} w^u u^-k.
Tordu (poles pairs) : w^{-p} = (-1)^{p/2} = eps_p réel. E = C Li_3(i) + rho, rho dans Q(i) ; on vérifie EXACTEMENT que les
coefficients de Li_k(i), k != 3, sont nuls. Formes : qz = q zeta(3) - Re(rho)/3, qp = q pi^3 + Im(rho), q = C/32.
Contrôle : E = C zeta(3) + rho, rho dans Q, on vérifie que zeta(2), zeta(4), ... ont un coefficient nul.
Phi = log(D/g) + log max(|formes|), (D, g) = dénominateur commun et contenu du vecteur des coefficients (forme primitive).
"""
import math
from flint import fmpq
import mpmath as mp

def partial_fractions(roots, poles, s):
    """roots : liste (a, mult) ; renvoie {p: [c_{p,1},...,c_{p,s}]} pour F = prod(t-a)^mult / prod(t+p)^s"""
    out = {}
    for p in poles:
        x = fmpq(-p)
        g0 = fmpq(1)
        logd = [fmpq(0)] * s           # dérivées successives de log g en 0, divisées par k! ; on utilise les sommes de puissances
        pw = [fmpq(0)] * (s + 1)       # pw[k] = sum mult/(x-a)^k sur racines  - s * sum 1/(x+p')^k sur autres pôles
        for (a, m) in roots:
            d = x - a
            g0 *= d ** m
            inv = 1 / d
            for k in range(1, s):
                pw[k] += m * inv ** k
        for q in poles:
            if q == p:
                continue
            d = x + q
            g0 /= d ** s
            inv = 1 / d
            for k in range(1, s):
                pw[k] -= s * inv ** k
        # log g(eps) = log g0 + sum_k (-1)^{k+1} pw[k] eps^k / k ; série de g par exponentielle
        lc = [fmpq(0)] * s
        for k in range(1, s):
            lc[k] = (-1) ** (k + 1) * pw[k] / k
        ser = [fmpq(0)] * s; ser[0] = fmpq(1)
        # exp d'une série tronquée à l'ordre s-1 : ser' = lc' * ser
        for n in range(1, s):
            acc = fmpq(0)
            for k in range(1, n + 1):
                acc += k * lc[k] * ser[n - k]
            ser[n] = acc / n
        # F = g(eps)/eps^s : coefficient de eps^-j = ser[s-j] * g0
        out[p] = [g0 * ser[s - j] for j in range(1, s + 1)]   # out[p][j-1] = c_{p,j}
    return out

def H_parts(pmax, kmax, twisted):
    """H[k][p] = sum_{u=1}^p w^u u^-k : (partie réelle, partie imaginaire) exactes"""
    H = {}
    for k in range(2, kmax + 1):
        re = fmpq(0); im = fmpq(0); tab = [(fmpq(0), fmpq(0))]
        for u in range(1, pmax + 1):
            v = fmpq(1, u ** k)
            if not twisted:
                re += v
            elif u % 2 == 0:
                re += v if u % 4 == 0 else -v
            else:
                im += v if u % 4 == 1 else -v
            tab.append((re, im))
        H[k] = tab
    return H

def forms(roots, poles, s, twisted):
    pf = partial_fractions(roots, poles, s)
    H = H_parts(max(poles), s + 1, twisted)
    coefLi = {k: fmpq(0) for k in range(2, s + 2)}
    re = fmpq(0); im = fmpq(0)
    for p, c in pf.items():
        e = 1 if not twisted else (1 if p % 4 == 0 else -1)
        assert (not twisted) or p % 2 == 0
        # F' = sum_j -j c_{p,j} (t+p)^{-(j+1)}
        for j in range(1, s + 1):
            k = j + 1
            a = -j * c[j - 1] * e
            coefLi[k] += a
            hr, hi = H[k][p]
            re -= a * hr; im -= a * hi
    parasites = {k: v for k, v in coefLi.items() if k != 3 and v != 0}
    C = coefLi[3]
    return C, re, im, parasites

def phi(C, re, im, twisted, dps_extra=60):
    if twisted:
        q = C / 32
        vec = [q, re / 3, im]
    else:
        vec = [C, re]
    D = 1
    for v in vec:
        D = math.lcm(D, int(v.q))
    ints = [int(v.p) * (D // int(v.q)) for v in vec]
    g = 0
    for v in ints:
        g = math.gcd(g, abs(v))
    ints = [v // g for v in ints]
    digits = max(len(str(abs(v))) for v in ints if v) + 10
    mp.mp.dps = digits + dps_extra
    if twisted:
        f1 = mp.mpf(ints[0]) * mp.zeta(3) - mp.mpf(ints[1])
        f2 = mp.mpf(ints[0]) * mp.pi ** 3 + mp.mpf(ints[2])
        size = max(abs(f1), abs(f2))
    else:
        size = abs(mp.mpf(ints[0]) * mp.zeta(3) + mp.mpf(ints[1]))
    lognorm = math.log(D) - math.log(g)
    return lognorm, float(mp.log(size)), ints

def direct_sum(roots, poles, s, twisted, dps=40):
    """contrôle indépendant : sum_m w^m F'(m) par sommation numérique directe"""
    mp.mp.dps = dps
    def F(t):
        v = mp.mpf(1)
        for (a, m) in roots:
            v *= (t - mp.mpf(int(a.p)) / int(a.q)) ** m
        for p in poles:
            v /= (t + p) ** s
        return v
    w = mp.mpc(0, 1) if twisted else 1
    blk = lambda v: mp.fsum(w ** c * mp.diff(F, 4 * v + c) for c in range(1, 5))
    return mp.nsum(blk, [0, mp.inf])
