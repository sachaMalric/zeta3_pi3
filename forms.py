"""
Moteur exact de formes linéaires en valeurs zêta / bêta de Dirichlet (caractère mod 4).

On part d'une fonction rationnelle S(m) = sum_{p,s} A[p][s] / (m+p)^s  (pôles en m = -p, p >= 0 entier)
et d'un poids périodique w(m mod 4). On calcule EXACTEMENT

    F = sum_{m>=1} w(m) S(m)

dans la base {1, log2, pi, zeta(s), beta(s)} avec
    beta(s) = sum_{k>=0} (-1)^k / (2k+1)^s   (beta(1)=pi/4, beta(2)=Catalan, beta(3)=pi^3/32).

Rappels utilisés : pour r = 1..4, D_r(s) = sum_{u ≡ r mod 4} u^{-s}
    D_1 = (lam+beta)/2, D_3 = (lam-beta)/2, D_2 = 2^{-s} lam, D_4 = 4^{-s} zeta,  lam(s) = (1-2^{-s}) zeta(s)
    s = 1 : régularisation par psi(r/4)/(-4) (la partie divergente doit s'annuler) :
            psi(1/4) = -g - pi/2 - 3 log2,  psi(1/2) = -g - 2 log2,  psi(3/4) = -g + pi/2 - 3 log2,  psi(1) = -g
"""
from fractions import Fraction as Fr
from math import factorial
from collections import defaultdict

# ---------- séries tronquées exactes ----------
def ser_mul(a, b, N):
    c = [Fr(0)] * N
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j in range(min(len(b), N - i)):
            c[i + j] += x * b[j]
    return c

def ser_lin(c0, c1, N):
    """série de (c0 + c1*eps)"""
    s = [Fr(0)] * N
    s[0] = Fr(c0)
    if N > 1:
        s[1] = Fr(c1)
    return s

def ser_inv_lin_pow(c0, c1, k, N):
    """série de (c0 + c1*eps)^(-k), c0 != 0"""
    c0 = Fr(c0); c1 = Fr(c1)
    # (c0(1+x))^-k avec x = (c1/c0) eps ; (1+x)^-k = sum binom(-k,i) x^i
    out = [Fr(0)] * N
    r = c1 / c0
    coef = Fr(1)
    for i in range(N):
        out[i] = coef * (r ** i) / (c0 ** k)
        coef = coef * (-k - i) / (i + 1)
    return out

# ---------- fonctions rationnelles "bien équilibrées" (Ball–Rivoal) en t ----------
def ball_rivoal_pf(n, a, r=1, with_2t_plus_n=True, extra_num=None):
    """
    R(t) = n!^(a-2r) * (2t+n)^e * (t-rn)_{rn} (t+n+1)_{rn} / (t)_{n+1}^a
    Renvoie dict A[j][s] : R(t) = sum_{j=0..n} sum_{s=1..a} A[j][s]/(t+j)^s
    extra_num : liste de (c0_fun, c1) facteurs linéaires additionnels (non utilisé par défaut)
    """
    N = a  # on a besoin des coeffs eps^0..eps^{a-1}
    pref = Fr(factorial(n)) ** (a - 2 * r)
    A = {}
    for j in range(n + 1):
        # t = -j + eps
        g = [Fr(0)] * N
        g[0] = pref
        if with_2t_plus_n:
            g = ser_mul(g, ser_lin(n - 2 * j, 2, N), N)
        # (t - i), i = 1..rn
        for i in range(1, r * n + 1):
            g = ser_mul(g, ser_lin(-j - i, 1, N), N)
        # (t + i), i = n+1 .. n+rn
        for i in range(n + 1, n + r * n + 1):
            g = ser_mul(g, ser_lin(i - j, 1, N), N)
        # 1/(t+i)^a, i != j
        for i in range(n + 1):
            if i == j:
                continue
            g = ser_mul(g, ser_inv_lin_pow(i - j, 1, a, N), N)
        # R = eps^{-a} g  =>  A[j][s] = coeff eps^{a-s} de g
        A[j] = {s: g[a - s] for s in range(1, a + 1)}
    return A

def to_m_variable(A, scale=2):
    """R(t) avec t = m/scale :  A[j][s]/(t+j)^s = A[j][s]*scale^s/(m+scale*j)^s"""
    B = defaultdict(dict)
    for j, d in A.items():
        for s, v in d.items():
            B[scale * j][s] = B[scale * j].get(s, Fr(0)) + v * Fr(scale) ** s
    return dict(B)

# ---------- sommation pondérée exacte ----------
def weighted_sum(Apf, w):
    """
    Apf : dict p -> {s: coeff}  (S(m) = sum A[p][s]/(m+p)^s)
    w   : liste de 4 rationnels, w[m % 4]
    Renvoie dict symbole -> Fraction, symboles: '1','log2','pi','zeta(s)','beta(s)'
    """
    w = [Fr(x) for x in w]
    out = defaultdict(Fr)
    # coefficient de D_r(s) : sum_p A[p][s] * w((r - p) mod 4)
    Dcoef = defaultdict(Fr)  # (r, s) -> coeff
    for p, d in Apf.items():
        for s, v in d.items():
            if v == 0:
                continue
            for r in range(1, 5):
                Dcoef[(r, s)] += v * w[(r - p) % 4]
            # partie finie : - sum_{u=1}^{p} w(u-p) u^{-s}
            for u in range(1, p + 1):
                out['1'] -= v * w[(u - p) % 4] / Fr(u) ** s
    smax = max(s for (_, s) in Dcoef) if Dcoef else 0
    for s in range(1, smax + 1):
        c1, c2, c3, c4 = (Dcoef[(r, s)] for r in (1, 2, 3, 4))
        if s == 1:
            tot = c1 + c2 + c3 + c4
            assert tot == 0, f"divergence non compensée : {tot}"
            # sum c_r * (-psi(r/4)/4)
            # -psi(1/4)/4 = (g + pi/2 + 3log2)/4 ; -psi(1/2)/4 = (g+2log2)/4 ; -psi(3/4)/4 = (g - pi/2 + 3log2)/4 ; -psi(1)/4 = g/4
            out['pi'] += (c1 - c3) * Fr(1, 8)
            out['log2'] += (c1 + c3) * Fr(3, 4) + c2 * Fr(1, 2)
            continue
        # lam(s) = (1-2^-s) zeta(s)
        lamf = 1 - Fr(1, 2 ** s)
        zeta_c = (c1 + c3) / 2 * lamf + c2 * Fr(1, 2 ** s) * lamf + c4 * Fr(1, 4 ** s)
        # (c1+c3)/2*lam... careful: D_1 = (lam+beta)/2, D_3=(lam-beta)/2 -> c1 D1 + c3 D3 = (c1+c3)/2 lam + (c1-c3)/2 beta
        beta_c = (c1 - c3) / 2
        out[f'zeta({s})'] += zeta_c
        out[f'beta({s})'] += beta_c
    return {k: v for k, v in out.items() if v != 0}

# ---------- réduction aux "vrais" nombres ----------
# beta(odd) et zeta(even) sont des multiples rationnels de puissances de pi
from math import comb

def reduce_pi(form):
    """remplace zeta(2k)=q*pi^2k et beta(2k+1)=q*pi^(2k+1). Renvoie dict symbole->Fraction
    avec symboles '1','log2','pi^k','zeta(odd)','beta(even)'."""
    zeta_even = {2: Fr(1, 6), 4: Fr(1, 90), 6: Fr(1, 945), 8: Fr(1, 9450)}
    beta_odd = {1: Fr(1, 4), 3: Fr(1, 32), 5: Fr(5, 1536), 7: Fr(61, 184320)}
    out = defaultdict(Fr)
    for k, v in form.items():
        if k.startswith('zeta('):
            s = int(k[5:-1])
            if s in zeta_even:
                out[f'pi^{s}'] += v * zeta_even[s]
            else:
                out[k] += v
        elif k.startswith('beta('):
            s = int(k[5:-1])
            if s in beta_odd:
                out[f'pi^{s}'] += v * beta_odd[s]
            else:
                out[k] += v
        elif k == 'pi':
            out['pi^1'] += v
        else:
            out[k] += v
    return {k: v for k, v in out.items() if v != 0}

# ---------- évaluation numérique ----------
def numeric(form, dps=60):
    import mpmath as mp
    mp.mp.dps = dps
    val = mp.mpf(0)
    for k, v in form.items():
        c = mp.mpf(v.numerator) / v.denominator
        if k == '1':
            x = 1
        elif k == 'log2':
            x = mp.log(2)
        elif k == 'pi':
            x = mp.pi
        elif k.startswith('pi^'):
            x = mp.pi ** int(k[3:])
        elif k.startswith('zeta('):
            x = mp.zeta(int(k[5:-1]))
        elif k.startswith('beta('):
            s = int(k[5:-1])
            x = (mp.zeta(s, mp.mpf(1) / 4) - mp.zeta(s, mp.mpf(3) / 4)) / mp.mpf(4) ** s
        else:
            raise ValueError(k)
        val += c * x
    return val

def direct_sum(Apf, w, dps=40):
    import mpmath as mp
    mp.mp.dps = dps
    def S(m):
        return sum(mp.mpf(v.numerator) / v.denominator / (m + p) ** s for p, d in Apf.items() for s, v in d.items())
    # somme par classes mod 4 pour la stabilité
    tot = mp.mpf(0)
    for r in range(4):
        if w[r] == 0:
            continue
        tot += mp.mpf(Fr(w[r]).numerator) / Fr(w[r]).denominator * mp.nsum(lambda k: S(4 * k + (r if r else 4)), [0, mp.inf])
    return tot

# ---------- fonction rationnelle générale en m ----------
def general_pf(roots, poles, const=1, lin=None):
    """
    S(m) = const * prod_{rho in roots} (m - rho) * prod_{(c0,c1) in lin} (c0 + c1 m) / prod_{p in poles} (m+p)^{poles[p]}
    roots : liste d'entiers/rationnels ; poles : dict p -> ordre ; lin : liste de facteurs linéaires (c0, c1)
    Hypothèse : deg num < deg den. Renvoie dict p -> {s: A}.
    """
    lin = lin or []
    out = {}
    for p, a in poles.items():
        N = a
        g = [Fr(0)] * N; g[0] = Fr(const)
        # m = -p + eps
        for rho in roots:
            g = ser_mul(g, ser_lin(Fr(-p) - Fr(rho), 1, N), N)
        for (c0, c1) in lin:
            g = ser_mul(g, ser_lin(Fr(c0) - Fr(c1) * p, Fr(c1), N), N)
        for q, b in poles.items():
            if q == p:
                continue
            g = ser_mul(g, ser_inv_lin_pow(Fr(q) - Fr(p), 1, b, N), N)
        out[p] = {s: g[a - s] for s in range(1, a + 1)}
    return out
