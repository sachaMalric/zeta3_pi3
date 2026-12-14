"""(H1) : chemin de descente pour E_N = sum_{m>=1} i^m F'(m), design s = 2, r = 2, lambda = 1/4 (col.py).
(1) col w1 du demi-plan supérieur ; (2) lignes de plus grande pente depuis w1 (dw/dtau = -conj(Psi'(w))/|Psi'(w)|) :
    où aboutissent-elles ? (3) demi-droite verticale descendante depuis le point d'arrivée réel x0 : max de Re Psi_inf.
(4) comparaison avec les valeurs exactes de E_N (log|E_N| + 0,5402 N contre a + b log N ; vitesse de rotation de arg E_N).
Vérification numérique (mpmath, 30 chiffres, pas d'arithmétique d'intervalles)."""
import sys, math
import mpmath as mp
sys.argv = ['x']
from col import Psi
mp.mp.dps = 30
r, s, lam = 2, 2, mp.mpf(1) / 4
Pu = lambda w: Psi(w, r, s, lam, True)
Pl = lambda w: Psi(w, r, s, lam, False)
dPu = lambda w: mp.diff(Pu, w)
w1 = mp.findroot(dPu, mp.mpc(0.24, 0.17)); P1 = Pu(w1)
print(f"(1) col w1 = {mp.nstr(w1, 10)}, Psi(w1) = {mp.nstr(P1, 10)}")
a = mp.diff(Pu, w1, 2); phi = (mp.pi - mp.arg(a)) / 2
for sgn in (+1, -1):
    w = w1 + sgn * mp.mpf('1e-3') * mp.exp(1j * phi); h = mp.mpf('2e-3'); mx = -10; steps = 0
    prev = mp.re(Pu(w))
    while steps < 20000:
        g = dPu(w); w = w - h * mp.conj(g) / abs(g); steps += 1
        v = mp.re(Pu(w))
        assert v <= prev + 1e-12; prev = v
        if mp.im(w) < 1e-4 or mp.im(w) > 6:
            break
    print(f"(2) branche {sgn:+d} : arrivée w = {mp.nstr(w, 6)}  Re Psi = {float(prev):+.4f}  (décroissance stricte vérifiée, Im Psi conservée : {mp.nstr(mp.im(Pu(w)) - mp.im(P1), 3)})")
    if mp.im(w) < 1e-3: x0 = mp.re(w)
ys = [mp.mpf(k) / 200 for k in range(1, 2001)]
mxl = max(float(mp.re(Pl(mp.mpc(x0, -y)))) for y in ys)
print(f"(3) demi-droite Re w = {mp.nstr(x0, 6)}, Im w de 0 à -10 : max Re Psi_inf = {mxl:+.4f}  (< Re Psi(w1) = {float(mp.re(P1)):+.4f} : {mxl < float(mp.re(P1))})")
