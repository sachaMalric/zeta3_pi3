"""
Seuil de sauvetage de Hankel (README, Partie 2, « prochaine étape 1 »), mesuré proprement.

Base : famille d'Apéry/Ball affaiblie (Z zéros au lieu de n, rescue.py), poids 1, ζ(3) seul, N = n.
Modèle de perte PUREMENT ARITHMÉTIQUE : on divise toutes les entrées de Hankel par un même entier Λ = e^{cN}.
C'est exactement le type de perte observé pour ζ(3)/π³ (diag.py : même décroissance, dénominateurs plus gros).
Effet exact (le déterminant K×K est homogène de degré K) :
    Φ_K(c) = Φ_K(0) + c·N·K         et, pour la forme seule,  Φ_1(c) = Φ_1(0) + c·N.
Hankel « sauve » tant qu'il existe K avec Φ_K(c) < 0, i.e.  c < c*(n,Z) := max_K ( −Φ_K(0) / (N·K) ).
Le seuil en termes de base est donc  Φ_1(0)/N + c*  : toute famille de ce type dont la base est au-dessus échoue.
ATTENTION : c'est un modèle (perte uniforme par entrée). Une perte qui croît avec l'indice du moment (cas des
familles Q, Q2 : coût en degré) n'est PAS couverte.
Usage : python rescue_seuil.py 16,20,24
"""
import sys, math
import mpmath as mp
from fractions import Fraction as Fr
from hankel import poly_det
import hankel_apery as HA
mp.mp.dps = 3000
z3 = mp.zeta(3)

def phi(n, Z, K):
    """même calcul que rescue.phi (rescue.py exécute du code à l'import, d'où cette copie)"""
    ent = HA.entries(n, 4, Z, K)
    A = [[ent[i + j].get('1', Fr(0)) for j in range(K)] for i in range(K)]
    B = [[ent[i + j].get('zeta(3)', Fr(0)) for j in range(K)] for i in range(K)]
    P = poly_det(A, B); den = 1
    for c in P: den = den * c.denominator // math.gcd(den, c.denominator)
    cont = 0
    for c in P: cont = math.gcd(cont, int(c * den))
    val = sum(mp.mpf(c.numerator) / c.denominator * z3 ** d for d, c in enumerate(P))
    return math.log(den) - math.log(cont) + float(mp.log(abs(val)))

def run(n, Z):
    Kmax = min((4 * (n + 1) - 3 - 2 * Z) // 4 + 1, n)
    res = []
    for K in range(1, Kmax + 1):
        res.append((K, phi(n, Z, K)))
    base = res[0][1]
    cstar, Kbest = max(((-p) / (n * K), K) for K, p in res)
    return base, cstar, Kbest, res

if __name__ == "__main__":
    ns = [int(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else [16, 20, 24]
    for n in ns:
        for Z in sorted(set([0, n // 4, n // 2, n])):
            base, cstar, Kb, res = run(n, Z)
            print(f"n=N={n:2d} Z={Z:2d} : base Φ_1/N={base/n:+.3f}   c*={cstar:+.3f} (atteint en K={Kb})   "
                  f"=> seuil de base Φ_1/N + c* = {base/n + cstar:+.3f}   "
                  f"[Φ_K/N² pour K=1..: {' '.join(f'{p/n**2:+.2f}' for _, p in res)}]", flush=True)
