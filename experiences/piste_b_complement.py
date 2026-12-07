"""Complements a la campagne piste B sur Mosaic.

Trois morceaux, lancables separement (chaque ligne est ecrite des qu'elle est
calculee, donc un run coupe peut reprendre la ou il s'est arrete) :

    --piste-b   la piste B de base sur les graines demandees
    --refs      LSFALO (couche choisie par Q, et oracle) et LSCPM (k choisi par Q)
    --ablation  les variantes de la piste B sur plusieurs graines (scenario partition)

La piste A et les autres baselines viennent de resultats/campagne5 (memes
instances : 60 noeuds, duree 60, graines 0 a 4).

    python experiences/piste_b_complement.py --piste-b --graines 3 4
    python experiences/piste_b_complement.py --refs --graines 0 1 2 3 4
    python experiences/piste_b_complement.py --ablation --graines 1 2 3 4
"""

import argparse
import csv
import os
import sys
import time

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "src"))
sys.path.insert(0, os.path.join(RACINE, "experiences"))

from mosaic_piste_a import DELTA_LSFALO, SCENARIOS, arrondir             # noqa: E402
from piste_b_mosaic import DELTA_EVAL, PISTE_B                           # noqa: E402
from ricci_ls.lscpm import lscpm_meilleur_k                              # noqa: E402
from ricci_ls.lsfalo import lsfalo                                       # noqa: E402
from ricci_ls.metriques import evaluer                                   # noqa: E402
from ricci_ls.mosaic import generer_mosaic                               # noqa: E402
from ricci_ls.piste_b import piste_b                                     # noqa: E402

PARAMS = {"nodes": 60, "t_end": 60.0}

# variantes de l'etude de sensibilite (la base est omega = 0,5, k = 5)
VARIANTES = [("base", "-", {})]
VARIANTES += [("omega", w, {"omega": w}) for w in [0.1, 0.3, 0.7, 0.9]]
VARIANTES += [("k", k, {"k": k}) for k in [2.0, 10.0]]
VARIANTES += [("iterations", 1, {"iterations": 1})]


def deja_fait(chemin, cles):
    if not os.path.exists(chemin):
        return set()
    with open(chemin, encoding="utf-8") as f:
        return {tuple(str(l[c]) for c in cles) for l in csv.DictReader(f)}


COLONNES = ["nb_detectees", "nb_reference", "f1_ls", "nmi_ls", "f1_1a1", "ari", "nmi_partition",
            "q_cm", "q_cm_locale", "scenario", "graine", "methode", "duree_s",
            "lscpm_k", "parametre", "valeur"]


def ajouter(chemin, ligne):
    # colonnes fixes : toutes les lignes ont le meme en-tete, meme celles de LSCPM
    # qui ajoutent lscpm_k (avant, l'en-tete venait de la premiere ligne ecrite)
    neuf = not os.path.exists(chemin)
    with open(chemin, "a", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=COLONNES, extrasaction="ignore")
        if neuf:
            w.writeheader()
        w.writerow(ligne)


def instance(nom, graine):
    L, V, _, _ = generer_mosaic(seed=graine, **PARAMS, **SCENARIOS[nom])
    return L, V, L.delta_transformation(DELTA_EVAL)


def ligne(nom, graine, methode, comms, V, LD, duree, extra=None):
    r = evaluer(comms, V, LD)
    r.update(scenario=nom, graine=graine, methode=methode, duree_s=round(duree, 1), **(extra or {}))
    r = arrondir(r)
    print(f"    {nom:<13} g{graine} {methode:<16} F1_LS={r['f1_ls']:.3f}  NMI_LS={r['nmi_ls']:.3f}  "
          f"({r['nb_detectees']} communautes, {duree:.0f} s)", flush=True)
    return r


def faire_piste_b(scenarios, graines, chemin):
    fait = deja_fait(chemin, ["scenario", "graine", "methode"])
    for nom in scenarios:
        for g in graines:
            if (nom, str(g), "piste_B") in fait:
                continue
            L, V, LD = instance(nom, g)
            r = piste_b(L, **PISTE_B)
            ajouter(chemin, ligne(nom, g, "piste_B", r["communautes"], V, LD, r["duree"]))


def faire_refs(scenarios, graines, chemin):
    fait = deja_fait(chemin, ["scenario", "graine", "methode"])
    for nom in scenarios:
        for g in graines:
            if (nom, str(g), "lscpm") in fait:
                continue
            L, V, LD = instance(nom, g)
            L2 = L.delta_transformation(DELTA_LSFALO)
            t = time.perf_counter()
            rl = lsfalo(L2, verite=V)
            ajouter(chemin, ligne(nom, g, "lsfalo", rl["communautes"], V, LD, time.perf_counter() - t))
            if rl.get("F1_oracle_par_couche"):
                ro = lsfalo(L2, verite=V, choix_couche="oracle_f1")
                ajouter(chemin, ligne(nom, g, "lsfalo_oracle", ro["communautes"], V, LD, 0.0))
            t = time.perf_counter()
            rc = lscpm_meilleur_k(L2, echelle=100)
            ajouter(chemin, ligne(nom, g, "lscpm", rc["communautes"], V, LD, time.perf_counter() - t,
                                  {"lscpm_k": rc["k"]}))


def faire_ablation(graines, chemin, nom="partition"):
    fait = deja_fait(chemin, ["graine", "parametre", "valeur"])
    for g in graines:
        L, V, LD = instance(nom, g)
        for param, valeur, change in VARIANTES:
            if (str(g), param, str(valeur)) in fait:
                continue
            r = piste_b(L, **{**PISTE_B, **change})
            ajouter(chemin, ligne(nom, g, f"{param}={valeur}", r["communautes"], V, LD, r["duree"],
                                  {"parametre": param, "valeur": valeur}))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--piste-b", action="store_true")
    ap.add_argument("--refs", action="store_true")
    ap.add_argument("--ablation", action="store_true")
    ap.add_argument("--scenarios", nargs="+", default=["partition", "chevauchement"])
    ap.add_argument("--graines", nargs="+", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--sortie", default=os.path.join(RACINE, "sorties", "resultats"))
    args = ap.parse_args()
    os.makedirs(args.sortie, exist_ok=True)
    if args.piste_b:
        faire_piste_b(args.scenarios, args.graines, os.path.join(args.sortie, "piste_B_graines.csv"))
    if args.refs:
        faire_refs(args.scenarios, args.graines, os.path.join(args.sortie, "references_lsfalo_lscpm.csv"))
    if args.ablation:
        faire_ablation(args.graines, os.path.join(args.sortie, "ablation_piste_B_graines.csv"))


if __name__ == "__main__":
    main()
