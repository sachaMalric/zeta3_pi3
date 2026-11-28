"""
Méthode des déterminants de Hankel (à la Fauzan / Lai) appliquée à la famille B.

Famille B : S_n(m) = (2m+4n)^e * prod_{k=1}^{Z} (m-k)(m+4n+k) / prod_{j=0}^{n} (m+4j)^a
Fonctionnelle complexe  E(P) = sum_{m>=1} i^m S_n(m) P(x),  x = (m+2n)^2   (P polynôme)
Comme P(x) est symétrique (m -> -4n-m), E(P) = c(P) Li_s(i) + rho(P), rho(P) dans Q(i), c(P) réel.

On forme la matrice de Hankel H_ij = E(x^{i+j}), 0 <= i,j < K, et ses parties Re / Im :
   Re H = Re(rho) + c * Re Li_s(i),   Im H = Im(rho) + c * Im Li_s(i)

Quatre tests, chacun donne un polynôme P(θ) = det(A + θ B) à coefficients rationnels
et une valeur θ* telle que P(θ*) = "vrai" déterminant (réel) :
  'zeta3'   : a=4, Re H = Re rho - (3/32) c zeta(3)       -> θ = zeta(3)          (connu : irrationnel)
  'catalan' : a=3, Im H = Im rho + c G                    -> θ = G                (statut : preuve de Sun 2026 contestée, voir README)
  'G/pi2'   : a=3, hyp. G = r pi^2 : 48 r Re H + Im H = 48 r Re rho + Im rho (+ c(G - r pi^2))  -> θ = r* = G/pi^2
  'z3/pi3'  : a=4, hyp. zeta(3) = r pi^3 : Re H + 3 r Im H = Re rho + 3 r Im rho (+ ...)        -> θ = r* = zeta(3)/pi^3
Sous l'hypothèse θ* = u/v rationnel : den(P) * v^K * P(u/v) est un entier ; il est non nul si P(θ*) != 0.
Contradiction dès que  Phi := log(den(P)/content(P)) + log|P(θ*)| + K log v  < 0.
On mesure Phi (sans le terme K log v, qui est O(n) alors que tout le reste est O(n^2)).
"""
from forms import *
import mpmath as mp, math, sys, time

RE = [1, 0, -1, 0]; IM = [0, 1, 0, -1]

def entries(n, a, e, Z, K):
    """renvoie listes (pour k = 0..2K-2) des formes réelles Re et Im (dict symbole -> Fraction)"""
    poles = {4 * j: a for j in range(n + 1)}
    roots = list(range(1, Z + 1)) + [-(4 * n) - q for q in range(1, Z + 1)]
    base_lin = [(4 * n, 2)] if e else []
    out = []
    for k in range(2 * K - 1):
        lin = base_lin + [(2 * n, 1)] * (2 * k)
        P = general_pf(roots, poles, 1, lin)
        fr = reduce_pi(weighted_sum(P, RE)); fi = reduce_pi(weighted_sum(P, IM))
        out.append((fr, fi))
    return out

def det_frac(M):
    """Bareiss exact sur Fractions"""
    n = len(M)
    D = 1
    for row in M:
        for v in row:
            D = D * v.denominator // math.gcd(D, v.denominator)
    A = [[int(v * D) for v in row] for row in M]
    sign = 1; prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((r for r in range(k + 1, n) if A[r][k] != 0), None)
            if sw is None:
                return Fr(0)
            A[k], A[sw] = A[sw], A[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return Fr(sign * A[n - 1][n - 1], D ** n)

def poly_det(Amat, Bmat):
    """coefficients exacts de P(θ) = det(A + θ B) (degré <= K) par interpolation"""
    K = len(Amat)
    pts = list(range(K + 1))
    vals = [det_frac([[Amat[i][j] + t * Bmat[i][j] for j in range(K)] for i in range(K)]) for t in pts]
    # Newton -> coefficients monomiaux
    coef = list(vals)
    for j in range(1, K + 1):
        for i in range(K, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (pts[i] - pts[i - j])
    # coef = différences divisées ; convertir en monôme
    poly = [Fr(0)] * (K + 1)
    for i in range(K, -1, -1):
        # poly = poly*(θ - pts[i]) + coef[i]
        new = [Fr(0)] * (K + 1)
        for d in range(K):
            new[d + 1] += poly[d]
            new[d] -= poly[d] * pts[i]
        new[0] += coef[i]
        poly = new
    return poly

def target_values():
    mp.mp.dps = 3000
    G = mp.catalan; z3 = mp.zeta(3); pi = mp.pi
    return {'zeta3': z3, 'catalan': G, 'G/pi2': G / pi ** 2, 'z3/pi3': z3 / pi ** 3}

def build_test(test, ent, K):
    """matrices A, B (Fractions) de P(θ) = det(A + θ B)"""
    def get(f, key):
        return f.get(key, Fr(0))
    H = lambda k: ent[k]
    A = [[None] * K for _ in range(K)]; B = [[None] * K for _ in range(K)]
    for i in range(K):
        for j in range(K):
            fr, fi = H(i + j)
            if test == 'zeta3':
                z = fr if 'zeta(3)' in fr else fi
                A[i][j] = get(z, '1'); B[i][j] = get(z, 'zeta(3)')
            elif test == 'catalan':
                g = fr if 'beta(2)' in fr else fi
                A[i][j] = get(g, '1'); B[i][j] = get(g, 'beta(2)')
            elif test == 'G/pi2':
                g, p = (fr, fi) if 'beta(2)' in fr else (fi, fr)
                # 48 r * (partie pi^2) + (partie G) ; on veut une combinaison où G et pi^2 s'annulent sous G = r pi^2
                # p = rho_p + c_p pi^2 ; g = rho_g + c_g G, avec c_p = -c_g/48  -> 48 r p + g = 48 r rho_p + rho_g + c_g (G - r pi^2)
                A[i][j] = get(g, '1'); B[i][j] = 48 * get(p, '1')
                assert get(p, 'pi^2') * (-48) == get(g, 'beta(2)')
            elif test == 'z3/pi3':
                z, p = (fr, fi) if 'zeta(3)' in fr else (fi, fr)
                # z = rho_z - 3c/32 zeta3 ; p = rho_p + c/32 pi^3 -> z + 3 r p = rho_z + 3 r rho_p + 3c/32 (r pi^3 - zeta3)
                A[i][j] = get(z, '1'); B[i][j] = 3 * get(p, '1')
                assert get(p, 'pi^3') * (-3) == get(z, 'zeta(3)')
    return A, B

def check_structure(test, ent):
    allowed = {'zeta3': ({'1', 'zeta(3)'}, {'1', 'pi^3'}), 'z3/pi3': ({'1', 'zeta(3)'}, {'1', 'pi^3'}),
               'catalan': ({'1', 'beta(2)'}, {'1', 'pi^2'}), 'G/pi2': ({'1', 'beta(2)'}, {'1', 'pi^2'})}[test]
    for fr, fi in ent:
        s = {frozenset(fr), frozenset(fi)}
        ok = any(set(x) <= allowed[0] for x in (fr, fi)) and any(set(x) <= allowed[1] for x in (fr, fi))
        if not ok:
            return False
    return True

def analyse(test, n, K, Z, e, T):
    a = 4 if test in ('zeta3', 'z3/pi3') else 3
    ent = entries(n, a, e, Z, K)
    if not check_structure(test, ent):
        return None
    A, B = build_test(test, ent, K)
    poly = poly_det(A, B)
    den = 1
    for c in poly:
        den = den * c.denominator // math.gcd(den, c.denominator)
    cont = 0
    for c in poly:
        cont = math.gcd(cont, int(c * den))
    th = T[test]
    val = mp.mpf(0)
    for d, c in enumerate(poly):
        val += mp.mpf(c.numerator) / c.denominator * th ** d
    if val == 0:
        return dict(phi=None)
    logden = math.log(den) - math.log(cont)
    logval = float(mp.log(abs(val)))
    # contrôle : forme linéaire seule (K=1) pour comparaison
    return dict(logden=logden, logval=logval, phi=logden + logval, sign=int(mp.sign(val)))

def parity_e(test, n):
    """choix de e (0/1) qui donne la bonne structure pour ce n"""
    a = 4 if test in ('zeta3', 'z3/pi3') else 3
    for e in (1, 0):
        ent = entries(n, a, e, 1, 1)
        if check_structure(test, ent):
            return e
    return None

if __name__ == "__main__":
    test = sys.argv[1]
    T = target_values()
    ns = [int(x) for x in sys.argv[2].split(',')]
    kappas = [float(x) for x in sys.argv[3].split(',')]   # K = kappa * n
    for n in ns:
        e = parity_e(test, n)
        if e is None:
            print(f"{test} n={n}: pas de parité valide"); continue
        a = 4 if test in ('zeta3', 'z3/pi3') else 3
        for kap in kappas:
            K = max(1, round(kap * n))
            Z = (a * (n + 1) - 2 - e - 4 * (K - 1)) // 2
            if Z < 0:
                continue
            t0 = time.time()
            r = analyse(test, n, K, Z, e, T)
            if r is None:
                print(f"{test} n={n} K={K} Z={Z}: structure KO"); continue
            if r.get('phi') is None:
                print(f"{test} n={n} K={K} Z={Z}: P(θ*) = 0"); continue
            print(f"{test:8s} n={n:2d} K={K:2d} Z={Z:3d}  log den={r['logden']:9.1f}  log|P(θ*)|={r['logval']:9.1f}  Phi={r['phi']:+9.1f}  Phi/n^2={r['phi']/n**2:+.3f}  ({time.time()-t0:.1f}s)", flush=True)
