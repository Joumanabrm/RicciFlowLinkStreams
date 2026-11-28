"""Script unique de reproduction (livrable du sujet).

    python reproduire.py            # tests + exemples jouets + Mosaic (5 graines) + ablation
    python reproduire.py --rapide   # tests + exemples jouets + Mosaic (1 graine, scenario partition)

Sorties : resultats/ (CSV, tableau Markdown, parametres) et figures/ (PNG).
Compter environ 1 a 3 minutes par instance Mosaic sur un portable.
"""

import argparse
import os
import subprocess
import sys

RACINE = os.path.dirname(os.path.abspath(__file__))


def lancer(commande):
    print("\n$ " + " ".join(commande), flush=True)
    env = dict(os.environ, MPLBACKEND="Agg")
    subprocess.run(commande, cwd=RACINE, check=True, env=env)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rapide", action="store_true")
    ap.add_argument("--sans-tests", action="store_true")
    args = ap.parse_args()
    py = sys.executable
    if not args.sans_tests:
        lancer([py, "-m", "pytest", "-q", "tests"])
    lancer([py, "experiences/exemples_jouets.py"])
    if args.rapide:
        lancer([py, "experiences/mosaic_piste_a.py", "--scenarios", "partition", "--graines", "0"])
    else:
        lancer([py, "experiences/mosaic_piste_a.py", "--graines", "0", "1", "2", "3", "4",
                "--segments", "--ablation"])


if __name__ == "__main__":
    main()
