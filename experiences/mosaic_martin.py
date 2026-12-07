"""Pistes A et B sur les instances Mosaic de l'article (fichiers fournis par Martin).

90 instances : phi = 0,1 ... 0,9, 10 runs chacun, 100 noeuds, T = [0, 1000].
Les pistes A et B travaillent sur le flot instantane avec des cases de 50 (T/20,
le meme rapport que les cases de 3 sur nos instances de duree 60). LSCPM n'est
pas relance : ses communautes sont lues dans les fichiers de Martin, pour chaque
Delta, et k est choisi par la modularite (et, a titre de reference, par F1).

    python experiences/mosaic_martin.py --donnees <dossier MOSAIC> --runs 1 2 3
"""

import argparse
import csv
import glob
import os
import sys
import time

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "src"))

from ricci_ls.baselines import louvain_evenementiel                      # noqa: E402
from ricci_ls.metriques import evaluer                                   # noqa: E402
from ricci_ls.mosaic_martin import charger_instance, lire_communautes    # noqa: E402
from ricci_ls.pipeline import piste_a                                    # noqa: E402
from ricci_ls.piste_b import piste_b                                     # noqa: E402

CASE = 50.0
PISTE_A = dict(representation="cases", resolution=CASE, lam=1 / CASE, alpha=0.5, p=2,
               iterations=15, pas=1.0, regle="modularite")
PISTE_B = dict(representation="cases", resolution=CASE, omega=0.5, k=5.0, alpha=0.5,
               iterations=15, pas=1.0, regle="modularite")
DELTA_EVAL = 50.0      # fichiers "Delta_0.5" de Martin (Delta du nom x 100)


def arrondir(d):
    return {k: (round(v, 4) if isinstance(v, float) else v) for k, v in d.items()}


def deja_fait(chemin):
    if not os.path.exists(chemin):
        return set()
    with open(chemin, encoding="utf-8") as f:
        return {(l["instance"], l["methode"]) for l in csv.DictReader(f)}


def ajouter(chemin, ligne, colonnes):
    neuf = not os.path.exists(chemin)
    with open(chemin, "a", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=colonnes, extrasaction="ignore")
        if neuf:
            w.writeheader()
        w.writerow(ligne)


COLONNES = ["instance", "phi", "run", "methode", "delta", "k", "nb_liens", "communautes_verite",
            "nb_detectees", "f1_ls", "nmi_ls", "f1_1a1", "ari", "nmi_partition", "q_cm",
            "q_cm_locale", "duree_s"]


def lscpm_martin(dossier, nom, L, V, deltas):
    """Communautes LSCPM de Martin, k choisi par Q (et par F1 en reference)."""
    lignes = []
    for d in deltas:
        LD = L.delta_transformation(float(d) * 100)
        res = []
        for k in range(3, 8):
            f = os.path.join(dossier, f"{nom}_Delta_{d}_LSCPM_k{k}_communities.txt")
            if not os.path.exists(f):
                continue
            comms = lire_communautes(f)
            if not comms:
                continue
            res.append((k, evaluer(comms, V, LD)))
        if not res:
            # fichiers vides : LSCPM n'a rien trouve, on compte un score nul
            vide = {"nb_detectees": 0, "f1_ls": 0.0, "nmi_ls": 0.0, "f1_1a1": 0.0}
            for regle in ("lscpm", "lscpm_oracle"):
                lignes.append({**vide, "methode": regle, "delta": d, "k": None})
            continue
        for regle, cle in (("lscpm", "q_cm"), ("lscpm_oracle", "f1_ls")):
            k, r = max(res, key=lambda x: x[1][cle])
            lignes.append({**r, "methode": regle, "delta": d, "k": k})
    return lignes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--donnees", required=True)
    ap.add_argument("--runs", nargs="+", type=int, default=list(range(1, 11)))
    ap.add_argument("--phis", nargs="+", default=[f"0p{i}" for i in range(1, 10)])
    ap.add_argument("--methodes", nargs="+", default=["piste_A", "piste_B", "lscpm"])
    ap.add_argument("--deltas", nargs="+",
                    default=[f"{0.1 + 0.2 * i:.1f}" for i in range(11)])   # 0,1 a 2,1 : ce que contiennent les fichiers
    ap.add_argument("--sortie", default=os.path.join(RACINE, "sorties", "resultats"))
    args = ap.parse_args()
    os.makedirs(args.sortie, exist_ok=True)
    chemin = os.path.join(args.sortie, "mosaic_martin.csv")
    fait = deja_fait(chemin)

    for phi in args.phis:
        for run in args.runs:
            dossier = os.path.join(args.donnees, f"MOSAIC_phi{phi}_run{run:02d}")
            if not os.path.isdir(dossier):
                continue
            L, V, infos = charger_instance(dossier)
            nom = infos["instance"]
            LD = L.delta_transformation(DELTA_EVAL)
            print(f"== {nom} ({infos['nb_liens']} liens, {len(V)} communautes)", flush=True)
            base = {"instance": nom, "phi": infos["phi"], "run": infos["run"],
                    "nb_liens": infos["nb_liens"], "communautes_verite": len(V)}

            for methode, fonction, params in (("piste_A", piste_a, PISTE_A),
                                              ("piste_B", piste_b, PISTE_B)):
                if methode not in args.methodes or (nom, methode) in fait:
                    continue
                t = time.perf_counter()
                r = fonction(L, **params)
                e = evaluer(r["communautes"], V, LD)
                ligne = arrondir({**base, **e, "methode": methode, "delta": DELTA_EVAL / 100,
                                  "duree_s": time.perf_counter() - t})
                ajouter(chemin, ligne, COLONNES)
                print(f"    {methode:<13} F1_LS={e['f1_ls']:.3f}  NMI_LS={e['nmi_ls']:.3f}  "
                      f"({e['nb_detectees']} communautes, {ligne['duree_s']:.0f} s)", flush=True)

            if "louvain" in args.methodes and (nom, "louvain") not in fait:
                # Louvain sur le graphe espace-temps de la piste A (memes cases, meme lambda)
                t = time.perf_counter()
                comms = louvain_evenementiel(L, lam=PISTE_A["lam"], resolution=CASE,
                                             representation="cases", seed=infos["run"])
                e = evaluer(comms, V, LD)
                ligne = arrondir({**base, **e, "methode": "louvain", "delta": DELTA_EVAL / 100,
                                  "duree_s": time.perf_counter() - t})
                ajouter(chemin, ligne, COLONNES)
                print(f"    louvain       F1_LS={e['f1_ls']:.3f}  NMI_LS={e['nmi_ls']:.3f}  "
                      f"({e['nb_detectees']} communautes, {ligne['duree_s']:.0f} s)", flush=True)

            if "lscpm" in args.methodes and (nom, "lscpm") not in fait:
                for r in lscpm_martin(dossier, nom, L, V, args.deltas):
                    ajouter(chemin, arrondir({**base, **r, "duree_s": 0.0}), COLONNES)


if __name__ == "__main__":
    main()
