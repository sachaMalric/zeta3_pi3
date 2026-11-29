"""Q4 (moments symétriques, cas « seul le niveau 2 actif ») : comparaison du seuil démontré L* (bilan_q4.md, Prop. Q4.1)
avec les valeurs exactes L_full du journal ../../logs/th8_etendu.log (vérification exacte, 48 cas).
Cas « niveau 2 seul » : tau*sigma = +1, tau = -1 si N = 0 mod 4, +1 si N = 2 mod 4.
L* = max(n_o - 1, [n_e - 1 si s >= 3], min(n_0, n_2) + ceil((n_o - 1)/2)) ; la Prop. Q4.1 dit : L >= L*  =>  partie impaire nulle,
donc L_full <= L* - 1, et K = L/2 + 1 <= N/4 + O(1)."""
import re, os, math
log = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'logs', 'th8_etendu.log')
ok = tot = 0
for line in open(log, encoding='utf-8'):
    m = re.match(r"s=(\d) N=\s*(\d+) sigma=([+-]1) n_o=\s*(\d+): L_full=\s*(-?\d+)", line)
    if not m:
        continue
    s, N, sig, no, Lf = map(int, m.groups())
    tau = -1 if N % 4 == 0 else 1
    if tau * sig != 1:
        continue
    n = [sum(1 for p in range(N + 1) if p % 4 == c) for c in range(4)]
    ne = n[0] + n[2]
    Ls = max(no - 1, (ne - 1) if s >= 3 else 0, min(n[0], n[2]) + math.ceil((no - 1) / 2))
    good = Lf <= Ls - 1
    tot += 1; ok += good
    print(f"s={s} N={N:2d} sigma={sig:+d}: L_full={Lf:2d}  seuil démontré L*-1={Ls-1:2d}  n_o-2={no-2:2d}  N/3={N/3:5.1f}  {'OK' if good else 'ÉCART'}")
print(f"=> {ok}/{tot} cas « niveau 2 seul » compatibles avec la Prop. Q4.1")
