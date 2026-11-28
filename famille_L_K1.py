"""Famille L (s = 4, poids i^m), forme seule (K = 1), pour le tableau unifié du README.
Échelle arithmétique : les pôles sont en m = 0, 4, …, 4·N_L, donc N_arith = 4·N_L (N_L = 6n, Z = 2n comme famille_L.py)."""
import famille_L as FL
if __name__ == "__main__":
    for n in (2, 3, 4):
        N = 6 * n; Z = 2 * n
        ph = FL.run(N, Z, 1, 4)['z3/pi3'][0]
        print(f"L s=4 n={n} N_L={N} N_arith={4*N} K=1: Phi={ph:+.1f} Phi/N_arith={ph/(4*N):+.3f}", flush=True)
