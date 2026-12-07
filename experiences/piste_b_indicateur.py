"""Indicateur de bruit au depart du flot, pour choisir entre coupe directe et flot.

Pour chaque instance : on calcule la courbure du depart (une seule fois), on
releve plusieurs indicateurs, puis on applique la coupe directe sur cette
courbure. Les resultats de la base (avec flot) viennent des campagnes deja faites.

    python experiences/piste_b_indicateur.py --donnees <dossier MOSAIC>
"""

import argparse
import csv
import os
import sys
import time

import numpy as np

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "src"))
sys.path.insert(0, os.path.join(RACINE, "experiences"))

from ricci_ls.chirurgie import choisir_seuil, couper, vers_communautes   # noqa: E402
from ricci_ls.graphe_evenementiel import construire_graphe_evenementiel  # noqa: E402
from ricci_ls.metriques import evaluer                                   # noqa: E402
from ricci_ls.piste_b import (appliquer_longueurs, calculer_courbures_b,  # noqa: E402
                              echelles, mesures_temporelles)

COLONNES = ["banc", "instance", "phi", "graine", "part_negative", "part_negative_interaction",
            "part_negative_persistance", "courbure_mediane", "courbure_moyenne",
            "nb_detectees", "f1_ls", "nmi_ls", "duree_s"]


def indicateurs(G):
    k = np.array([d["courbure"] for _, _, d in G.edges(data=True)])
    inter = np.array([d["courbure"] for x, y, d in G.edges(data=True) if x[0] != y[0]])
    pers = np.array([d["courbure"] for x, y, d in G.edges(data=True) if x[0] == y[0]])
    part = lambda a: float((a < 0).mean()) if len(a) else float("nan")   # noqa: E731
    return {"part_negative": part(k), "part_negative_interaction": part(inter),
            "part_negative_persistance": part(pers), "courbure_mediane": float(np.median(k)),
            "courbure_moyenne": float(k.mean())}


def traiter(L, V, LD, params):
    t = time.perf_counter()
    G = construire_graphe_evenementiel(L, lam=1.0, resolution=params["resolution"],
                                       representation=params["representation"])
    ech = echelles(G, k=params["k"])
    appliquer_longueurs(G, params["omega"], ech["sigma"], ech["tau"])
    m = mesures_temporelles(G, params["omega"], ech["sigma"], ech["tau"], ech["tau_h"], params["alpha"])
    calculer_courbures_b(G, m)
    ind = indicateurs(G)
    for _, _, d in G.edges(data=True):
        d["weight"] = 1.0 - d["courbure"]
    H, _ = couper(G, choisir_seuil(G, params["regle"]))
    e = evaluer(vers_communautes(H, min_noeuds=2), V, LD)
    return {**ind, "nb_detectees": e["nb_detectees"], "f1_ls": e["f1_ls"], "nmi_ls": e["nmi_ls"],
            "duree_s": round(time.perf_counter() - t, 1)}


def sources(donnees):
    from mosaic_martin import DELTA_EVAL as DM, PISTE_B as PM
    from mosaic_piste_a import SCENARIOS
    from piste_b_mosaic import DELTA_EVAL as DN, PISTE_B as PN
    from ricci_ls.mosaic import generer_mosaic
    from ricci_ls.mosaic_martin import charger_instance, lister_instances
    for sc in ["partition", "chevauchement"]:
        for g in range(5):
            L, V, _, _ = generer_mosaic(seed=g, nodes=60, t_end=60.0, **SCENARIOS[sc])
            yield "nos_" + sc, f"{sc}_g{g}", None, g, L, V, L.delta_transformation(DN), PN
    for dos in lister_instances(donnees):
        L, V, i = charger_instance(dos)
        yield "martin", i["instance"], i["phi"], i["run"], L, V, L.delta_transformation(DM), PM


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--donnees", required=True)
    ap.add_argument("--sortie", default=os.path.join(RACINE, "sorties", "resultats"))
    args = ap.parse_args()
    os.makedirs(args.sortie, exist_ok=True)
    chemin = os.path.join(args.sortie, "piste_b_indicateur.csv")
    fait = set()
    if os.path.exists(chemin):
        with open(chemin, encoding="utf-8") as f:
            fait = {l["instance"] for l in csv.DictReader(f)}
    for banc, nom, phi, graine, L, V, LD, params in sources(args.donnees):
        if nom in fait:
            continue
        r = traiter(L, V, LD, params)
        ligne = {"banc": banc, "instance": nom, "phi": phi, "graine": graine,
                 **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}}
        neuf = not os.path.exists(chemin)
        with open(chemin, "a", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=COLONNES, extrasaction="ignore")
            if neuf:
                w.writeheader()
            w.writerow(ligne)
        print(f"{nom:<24} part_neg={r['part_negative']:.3f}  F1_LS={r['f1_ls']:.3f}  "
              f"({r['nb_detectees']} communautes, {r['duree_s']:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
