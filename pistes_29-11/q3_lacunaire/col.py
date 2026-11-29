"""Prédiction par point col (heuristique) de log|E_raw|/N pour le design antisymétrique tordu de scan1.py.
Psi(w) = r int_0^lam [log(w-u) + log(w+1+u)] du - (s/2) int_0^1 log(w+v) dv + i pi w/2   (demi-plan supérieur)
         ou ... - 3 i pi w/2 (demi-plan inférieur : noyau pi e^{-i pi z/2}/sin(pi z)).
On cherche les cols Psi'(w)=0 et on affiche Re Psi."""
import mpmath as mp
mp.mp.dps = 30
def I(a, b, w):   # int_a^b log(w+u) du
    F = lambda x: (w + x) * mp.log(w + x) - (w + x)
    return F(b) - F(a)
def Psi(w, r, s, lam, up):
    val = r * (-(I(-lam, 0, w) * 1)) if False else None
    # int_0^lam log(w-u) du = int_{-lam}^{0} log(w+x) dx
    z1 = I(-lam, 0, w)
    z2 = I(1, 1 + lam, w)
    p = I(0, 1, w)
    k = (1j * mp.pi * w / 2) if up else (-3j * mp.pi * w / 2)
    return r * (z1 + z2) - mp.mpf(s) / 2 * p + k
def scan(r, s, lam, up):
    res = []
    for x0 in [-1.5, -0.7, -0.3, 0.2, 0.6, 1.2]:
        for y0 in ([0.2, 0.6, 1.5] if up else [-0.2, -0.6, -1.5]):
            try:
                w = mp.findroot(lambda w: mp.diff(lambda u: Psi(u, r, s, lam, up), w), mp.mpc(x0, y0))
            except Exception:
                continue
            if (w.imag > 0) == up and all(abs(w - v) > 1e-8 for v, _ in res):
                res.append((w, mp.re(Psi(w, r, s, lam, up))))
    return res
for (s, r, lam) in [(2, 2, 0.25), (3, 2, 0.375), (3, 3, 0.25)]:
    print(f"s={s} r={r} lambda={lam}")
    for up in (True, False):
        for w, v in scan(r, s, lam, up):
            print(f"   col w={mp.nstr(w, 6)}  Re Psi={float(v):+.4f}")
