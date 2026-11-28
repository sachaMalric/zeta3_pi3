"""
Régénère TOUS les logs du dossier dans logs/ (un fichier par commande), avec les paramètres exacts utilisés
dans le README. Chaque chiffre du README renvoie à un de ces fichiers.

Usage :
    python run_all.py            # tout (≈ 5 à 10 min sur 4 cœurs ; la plus longue commande prend ≈ 4 min)
    python run_all.py --list     # affiche les commandes sans les lancer
    python run_all.py hankel     # seulement les commandes dont le nom contient « hankel »
Options : --jobs N (défaut : nombre de cœurs), --timeout S (défaut : 7200 s par commande).
Le script s'arrête proprement si fpylll manque : les commandes qui en ont besoin sont signalées « SAUTÉE ».
"""
import subprocess, sys, os, time, shlex
from concurrent.futures import ThreadPoolExecutor

PY = sys.executable
NEEDS_FLINT = {"fauzan_paire.py", "fauzan_mixte.py"}
NEEDS_FPYLLL = {"famille_Q2.py", "famille_W.py", "twist2.py", "famille_Q_lll.py"}

# (nom du log, commande)
COMMANDS = [
    ("01_validation", "01_validation.py"),
    ("02_reference_apery", "02_reference_apery.py"),
    ("03_famille_A", "03_famille_A_poles_entiers.py"),
    ("04_famille_C", "04_famille_C_pas2.py 4 1 1 8,12,16,20"),
    ("05_famille_B", "05_famille_B_pas4.py 4 1 8,16,24"),
    ("06_calibrage_catalan", "06_calibrage_catalan.py"),
    ("hankel_z3pi3", "hankel.py z3/pi3 8,12,16,20,24 0.01,0.125,0.25,0.5,0.75,1"),
    ("hankel_zeta3", "hankel.py zeta3 8,12,16,20 0.01,0.125,0.25,0.5,0.75"),
    ("hankel_catalan", "hankel.py catalan 8,12,16,20 0.01,0.125,0.25,0.5,0.75"),
    ("hankel_Gpi2", "hankel.py G/pi2 8,12,16,20 0.01,0.125,0.25,0.5,0.75"),
    ("hankel_apery", "hankel_apery.py 12,16,20,24 0.25,0.5,0.75,1"),
    ("rescue_n12", "rescue.py 12"), ("rescue_n16", "rescue.py 16"),
    ("rescue_n20", "rescue.py 20"), ("rescue_n24", "rescue.py 24"),
    ("rescue_seuil", "rescue_seuil.py 12,16,20,24"),
    ("diag", "diag.py"),
    ("famille_D", "famille_D.py 8,12,16,20,24 0.01,0.125,0.25,0.5"),
    ("famille_D2", "famille_D2.py"),
    ("famille_L_s1", "famille_L.py 1 1,2,3"),
    ("famille_L_s4", "famille_L.py 4 2,3,4"),
    ("famille_L_s4_K1", "famille_L_K1.py"),
    ("famille_Q", "famille_Q.py 20,30 1,2"),
    ("famille_Q2", "famille_Q2.py 2 20:1:0:14 30:1:0:14 20:2:0:14 30:2:0:14"),
    ("famille_Q2_oracle", "famille_Q2.py 2 --oracle 20:1:0:14 30:1:0:14 20:2:0:14 30:2:0:14"),
    ("famille_W", "famille_W.py 24:6:2:2:1:1 32:8:2:2:1:1 24:4:6:6:2:1 32:6:6:6:2:1 32:4:10:10:3:1"),
    ("famille_W_oracle", "famille_W.py --oracle 24:6:2:2:1:1 32:8:2:2:1:1 24:4:6:6:2:1 32:6:6:6:2:1 32:4:10:10:3:1"),
    ("twist", "twist.py"),
    ("twist_pp", "twist_pp.py 24 6"),
    ("twist2", "twist2.py 24:4:3:4:12:1 32:6:4:4:16:1 24:4:3:6:12:2"),
    ("twist2_oracle", "twist2.py --oracle 24:4:3:4:12:1 32:6:4:4:16:1 24:4:3:6:12:2"),
    ("twist3", "twist3.py 24,36"),
    ("obstruction_check", "obstruction_check.py"),
    ("obstruction_general", "obstruction_general.py"),
    ("padique_B", "padique_B.py 8,16,24,32,40"),
    ("delta_check", "delta_check.py"),
    ("calibrage", "calibrage.py"),
    ("th8_etendu", "th8_etendu.py"),
    ("o2_quarts", "o2_quarts.py"),
    ("fauzan_paire", "fauzan_paire.py"),
    ("fauzan_mixte_controle", "fauzan_mixte.py zeta3 20 4 3"),
]

def have_flint():
    try:
        import flint  # noqa
        return True
    except Exception:
        return False

def have_fpylll():
    try:
        import fpylll  # noqa
        return True
    except Exception:
        return False

def run(name, cmd, timeout):
    script = cmd.split()[0]
    path = os.path.join("logs", name + ".log")
    if script in NEEDS_FPYLLL and not HAVE_FPYLLL:
        return name, "SAUTÉE (fpylll absent)", 0.0
    if script in NEEDS_FLINT and not HAVE_FLINT:
        return name, "SAUTÉE (python-flint absent)", 0.0
    t0 = time.time()
    with open(path, "w", encoding="utf-8") as f:
        f.write(f"# commande : python {cmd}\n# date : {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.flush()
        try:
            p = subprocess.run([PY, "-u"] + shlex.split(cmd), stdout=f, stderr=subprocess.STDOUT, timeout=timeout)
            status = "OK" if p.returncode == 0 else f"ERREUR (code {p.returncode})"
        except subprocess.TimeoutExpired:
            status = "TIMEOUT"
        f.write(f"# statut : {status}, durée {time.time()-t0:.0f} s\n")
    return name, status, time.time() - t0

if __name__ == "__main__":
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    os.makedirs("logs", exist_ok=True)
    args = sys.argv[1:]
    jobs = os.cpu_count() or 2; timeout = 7200
    if "--jobs" in args:
        i = args.index("--jobs"); jobs = int(args[i + 1]); del args[i:i + 2]
    if "--timeout" in args:
        i = args.index("--timeout"); timeout = int(args[i + 1]); del args[i:i + 2]
    listing = "--list" in args
    args = [a for a in args if a != "--list"]
    todo = [(n, c) for n, c in COMMANDS if not args or any(a in n for a in args)]
    if listing:
        for n, c in todo:
            print(f"{n:22s} python {c}")
        sys.exit(0)
    HAVE_FPYLLL = have_fpylll()
    HAVE_FLINT = have_flint()
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        for name, status, dt in ex.map(lambda nc: run(nc[0], nc[1], timeout), todo):
            print(f"{name:22s} {status:28s} {dt:7.0f} s", flush=True)
