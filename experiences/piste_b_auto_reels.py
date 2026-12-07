"""Choix automatique coupe directe / flot (coupe="auto") sur les donnees reelles.

On calcule la courbure du depart une seule fois par jeu, on releve sa moyenne
(l'indicateur de coupe="auto") et le resultat de la coupe directe. Le resultat
avec flot est celui de la piste B deja calcule (resultats/piste_b/*.csv).

    python experiences/piste_b_auto_reels.py --jeux HSD11 HSD12 HSD13 InVS13 InVS15
"""

import argparse
import csv
import os
import sys

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "src"))
sys.path.insert(0, os.path.join(RACINE, "experiences"))

from piste_b_indicateur import traiter                                   # noqa: E402
from ricci_ls.piste_b import SEUIL_AUTO                                  # noqa: E402
from ricci_ls.sociopatterns import JEUX, construire_jeu                  # noqa: E402

# memes reglages que la piste B dans sociopatterns_reels.py
PARAMS = dict(representation="cases", resolution=3600.0, omega=0.5, k=5.0, alpha=0.5,
              regle="modularite")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jeux", nargs="+", default=list(JEUX), choices=list(JEUX))
    ap.add_argument("--donnees", default=os.path.join(RACINE, "donnees", "sociopatterns"))
    ap.add_argument("--sortie", default=os.path.join(RACINE, "sorties", "resultats"))
    args = ap.parse_args()
    os.makedirs(args.sortie, exist_ok=True)
    chemin = os.path.join(args.sortie, "piste_b_auto_reels.csv")
    fait = set()
    if os.path.exists(chemin):
        with open(chemin, encoding="utf-8") as f:
            fait = {l["jeu"] for l in csv.DictReader(f)}
    for jeu in args.jeux:
        if jeu in fait:
            continue
        L, V, _ = construire_jeu(jeu, args.donnees)
        r = traiter(L, V, L, PARAMS)
        r["choix"] = "coupe_directe" if r["courbure_moyenne"] > SEUIL_AUTO else "flot"
        ligne = {"jeu": jeu, **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}}
        neuf = not os.path.exists(chemin)
        with open(chemin, "a", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(ligne))
            if neuf:
                w.writeheader()
            w.writerow(ligne)
        print(f"{jeu:<8} courbure moyenne={r['courbure_moyenne']:.3f} -> {r['choix']:<14} "
              f"coupe directe F1_LS={r['f1_ls']:.3f} ({r['nb_detectees']} communautes, {r['duree_s']:.0f} s)",
              flush=True)


if __name__ == "__main__":
    main()
