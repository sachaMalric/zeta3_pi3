"""Heuristique (point col) : meilleure décroissance possible des designs lacunaires tordus sans condition supplémentaire (s <= 3).
Profil : zéros d'ordre r en 1..L et en -N-1..-N-L (L = lam N), zéros d'ordre r' aux impairs de [-N,0], pôles d'ordre s sur 2Z.
Exposant : Psi(w) = r [int_0^lam log(w-u)du + int_0^lam log(w+1+u)du] - sig int_0^1 log(w+v)dv + i pi w/2,
sig = (s - r')/2, contrainte de degré 2 r lam <= sig. On prend 2 r lam = sig (zéros maximaux) et on optimise lam.
On garde le col du demi-plan supérieur de plus grande partie réelle (celui que confirme conv.py pour s=2, r=2)."""
import mpmath as mp
mp.mp.dps = 25
def I(a, b, w):
    F = lambda x: (w + x) * mp.log(w + x) - (w + x)
    return F(b) - F(a)
def Psi(w, r, sig, lam):
    return r * (I(-lam, 0, w) + I(1, 1 + lam, w)) - sig * I(0, 1, w) + 1j * mp.pi * w / 2
def best_col(r, sig, lam):
    best = None
    for x0 in [-1 - lam, -0.5, lam]:
        for y0 in [0.1, 0.3, 0.8]:
            try:
                w = mp.findroot(lambda u: mp.diff(lambda v: Psi(v, r, sig, lam), u), mp.mpc(x0, y0))
            except Exception:
                continue
            if w.imag <= 0 or abs(w) > 50:
                continue
            v = float(mp.re(Psi(w, r, sig, lam)))
            if best is None or v > best[1]:
                best = (w, v)
    return best
print("contrôle : s=2, r=2, lam=1/4 (attendu -0.540)", best_col(2, 1, 0.25))
for sig in [1.0, 1.5]:
    print(f"sig = {sig}  (s = {int(2*sig)} sans zéros impairs)")
    for lam in [0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75]:
        r = sig / (2 * lam)
        b = best_col(r, sig, lam)
        print(f"   lam={lam:.2f} r={r:5.2f}: Re Psi = {b[1]:+.4f}  (col {mp.nstr(b[0], 5)})" if b else f"   lam={lam} : pas de col")
