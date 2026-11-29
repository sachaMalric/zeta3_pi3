"""
Piste Q2 de la note v0.5 (« autres nœuds ») : quels nœuds rationnels a peuvent fournir pi^3 à coefficient RATIONNEL ?

Énoncé démontré (voir bilan.md, Proposition P2.1) :
  pour x = a/f rationnel, D(x) := zeta(3,x) - zeta(3,1-x) = pi^3 g(x), g(x) = cos(pi x)/sin(pi x)^3   (formule des compléments dérivée deux fois),
  et une combinaison sum_x c_x g(x), c_x dans Q, est rationnelle seulement si elle égale sa projection sur la composante chi_{-4} :
     y = (1/phi(2f)) sum_{c in (Z/2fZ)^*} chi_{-4}(c) sum_x c_x g(c x).
  Conséquence : un nœud de dénominateur réduit f' ne contribue à la partie rationnelle que si 4 | f'.
  De plus les seuls modules dont tous les caractères sont 1 et chi_{-4} sont f' = 4 (phi(f') = 2 et 4 | f').

Ce script VÉRIFIE NUMÉRIQUEMENT (pas une preuve) :
  (1) l'identité D(x) = pi^3 g(x) pour des x variés ;
  (2) la formule de projection : pour chaque f <= 24 et chaque a, la moyenne galoisienne de g(a/f) ; elle est nulle ssi 4 ne divise pas f/pgcd(a,f) ;
  (3) par PSLQ, l'absence de relation 1 = sum c_a g(a/f) quand 4 ne divise pas f (observation, PSLQ borné) ;
  (4) le coût arithmétique naturel d'une classe a = j + r/f' : log ppcm{f' v + r : v < J} / J, comparé à la formule
      c(f') = (f'/phi(f')) * sum_{u unité, 1 <= u < f'} 1/u (r = 1), minimale en f' = 4 (8/3).
"""
import math
import mpmath as mp
mp.mp.dps = 60

def g(x):
    return mp.cos(mp.pi * x) / mp.sin(mp.pi * x) ** 3

def chi4(c):
    return 0 if c % 2 == 0 else (1 if c % 4 == 1 else -1)

print("(1) identité zeta(3,x) - zeta(3,1-x) = pi^3 cos(pi x)/sin(pi x)^3")
for (p, q) in [(1, 4), (1, 3), (1, 6), (1, 5), (2, 7), (1, 12), (5, 12), (3, 8)]:
    x = mp.mpf(p) / q
    err = mp.zeta(3, x) - mp.zeta(3, 1 - x) - mp.pi ** 3 * g(x)
    print(f"   x={p}/{q}: écart = {mp.nstr(err, 5)}")

print("(2) moyenne galoisienne y(a/f) = (1/phi(2f)) sum_c chi_{-4}(c) g(c a/f), c dans (Z/2f)^*")
bad = 0
for f in range(2, 25):
    row = []
    for a in range(1, f):
        if 2 * a == f:
            continue
        cs = [c for c in range(1, 2 * f) if math.gcd(c, 2 * f) == 1]
        y = mp.fsum(chi4(c) * g(mp.mpf(c * a) / f) for c in cs) / len(cs)
        fp = f // math.gcd(a, f)
        nonzero = abs(y) > mp.mpf(10) ** -40
        if nonzero != (fp % 4 == 0):
            bad += 1
        # si non nul, y doit être rationnel : on l'identifie
        if nonzero:
            r = mp.identify(y)
            row.append(f"{a}:{r}")
    print(f"   f={f:2d}: composantes rationnelles non nulles -> {', '.join(row) if row else 'aucune'}")
print(f"   désaccords avec « non nul ssi 4 | f' » : {bad}")

print("(3) PSLQ : relation 1 = sum c_a g(a/f), 1 <= a < f/2, pgcd(a,f)=1 ?")
for f in [3, 5, 6, 7, 9, 10, 15, 4, 8, 12]:
    reps = [a for a in range(1, (f + 1) // 2) if math.gcd(a, f) == 1 and 2 * a != f]
    vec = [mp.mpf(1)] + [g(mp.mpf(a) / f) for a in reps]
    rel = mp.pslq(vec, maxcoeff=10 ** 8, maxsteps=10 ** 6)
    print(f"   f={f:2d} ({len(reps)} nœuds) : relation {rel}")

print("(4) coût naturel d'une classe j + 1/f' (4 | f') : log ppcm{f' v + 1 : v < J}/J")
def lcm_class(fp, r, J):
    L = 1
    for v in range(J):
        L = math.lcm(L, fp * v + r)
    return math.log(L) / J
for fp in [4, 8, 12, 16, 20, 24]:
    units = [u for u in range(1, fp) if math.gcd(u, fp) == 1]
    c = fp / len(units) * sum(1 / u for u in units)
    print(f"   f'={fp:2d}: formule c(f')={c:.4f} ; mesuré J=20000 : {lcm_class(fp, 1, 20000):.4f}")
