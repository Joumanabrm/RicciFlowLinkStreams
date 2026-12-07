"""Variantes de la piste B, comparees a la base validee avec les M2.

Le diagnostic (docs/resultats.md) montre que la courbure du depart separe bien
les groupes, mais que le flot ecrase ensuite le contraste. Les variantes testent
trois facons d'y remedier :

  normalisee          courbure (d - W) / max(d, l_h) au lieu de 1 - W/d, l_h etant
                      la longueur d'un pas d'horizon : une arete courte n'a plus une
                      courbure enorme juste parce que la mesure regarde loin ;
  pas_0.3             flot plus doux (eta = 0,3 au lieu de 1) ;
  iterations_3        flot plus court ;
  coupe_courbure      pas de flot, coupe directe sur la courbure du depart ;
  + les combinaisons normalisee / coupe_courbure, normalisee / 3 iterations.

Deux bancs d'essai (chaque ligne est ecrite des qu'elle est calculee, un run coupe
reprend la ou il s'est arrete) :
    --banc nos        nos instances Mosaic, scenario partition, graines 0 a 4
    --banc nos_chevauchement   idem, scenario avec chevauchement
    --banc martin     instances de l'article, runs 1 a 3 de chaque phi

    python experiences/piste_b_variantes.py --banc nos
    python experiences/piste_b_variantes.py --banc martin --donnees <dossier MOSAIC>
"""

import argparse
import csv
import os
import sys
import time

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "src"))
sys.path.insert(0, os.path.join(RACINE, "experiences"))

from ricci_ls.metriques import evaluer                                   # noqa: E402
from ricci_ls.piste_b import piste_b                                     # noqa: E402

VARIANTES = {
    "base": {},
    "normalisee": {"normalisation": "horizon"},
    "pas_0.3": {"pas": 0.3},
    "iterations_3": {"iterations": 3},
    "normalisee_iterations_3": {"normalisation": "horizon", "iterations": 3},
    "coupe_courbure": {"coupe": "courbure"},
    "coupe_courbure_normalisee": {"coupe": "courbure", "normalisation": "horizon"},
    "coupe_courbure_k2": {"coupe": "courbure", "k": 2.0},
    "coupe_courbure_k10": {"coupe": "courbure", "k": 10.0},
}

COLONNES = ["banc", "instance", "phi", "graine", "variante", "nb_detectees", "nb_reference",
            "f1_ls", "nmi_ls", "f1_1a1", "ari", "q_cm", "q_cm_locale", "duree_s"]


def instances_nos(scenario="partition"):
    from mosaic_piste_a import SCENARIOS
    from piste_b_mosaic import DELTA_EVAL, PISTE_B
    from ricci_ls.mosaic import generer_mosaic
    for g in range(5):
        L, V, _, _ = generer_mosaic(seed=g, nodes=60, t_end=60.0, **SCENARIOS[scenario])
        yield f"{scenario}_g{g}", None, g, L, V, L.delta_transformation(DELTA_EVAL), PISTE_B


def instances_martin(dossier, runs):
    sys.path.insert(0, os.path.join(RACINE, "experiences"))
    from mosaic_martin import DELTA_EVAL, PISTE_B
    from ricci_ls.mosaic_martin import charger_instance
    for i in range(1, 10):
        for run in runs:
            chemin = os.path.join(dossier, f"MOSAIC_phi0p{i}_run{run:02d}")
            if os.path.isdir(chemin):
                L, V, infos = charger_instance(chemin)
                yield infos["instance"], infos["phi"], run, L, V, L.delta_transformation(DELTA_EVAL), PISTE_B


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--banc", choices=["nos", "nos_chevauchement", "martin"], required=True)
    ap.add_argument("--donnees", default=None)
    ap.add_argument("--runs", nargs="+", type=int, default=[1, 2, 3])
    ap.add_argument("--variantes", nargs="+", default=list(VARIANTES), choices=list(VARIANTES))
    ap.add_argument("--sortie", default=os.path.join(RACINE, "sorties", "resultats"))
    args = ap.parse_args()
    os.makedirs(args.sortie, exist_ok=True)
    chemin = os.path.join(args.sortie, f"piste_b_variantes_{args.banc}.csv")
    fait = set()
    if os.path.exists(chemin):
        with open(chemin, encoding="utf-8") as f:
            fait = {(l["instance"], l["variante"]) for l in csv.DictReader(f)}

    if args.banc == "martin":
        source = instances_martin(args.donnees, args.runs)
    else:
        source = instances_nos("chevauchement" if args.banc == "nos_chevauchement" else "partition")
    for nom, phi, graine, L, V, LD, base in source:
        for variante in args.variantes:
            if (nom, variante) in fait:
                continue
            t = time.perf_counter()
            r = piste_b(L, **{**base, **VARIANTES[variante]})
            e = evaluer(r["communautes"], V, LD)
            ligne = {**e, "banc": args.banc, "instance": nom, "phi": phi, "graine": graine,
                     "variante": variante, "duree_s": round(time.perf_counter() - t, 1)}
            ligne = {k: (round(v, 4) if isinstance(v, float) else v) for k, v in ligne.items()}
            neuf = not os.path.exists(chemin)
            with open(chemin, "a", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=COLONNES, extrasaction="ignore")
                if neuf:
                    w.writeheader()
                w.writerow(ligne)
            print(f"{nom:<24} {variante:<26} F1_LS={e['f1_ls']:.3f}  NMI_LS={e['nmi_ls']:.3f}  "
                  f"({e['nb_detectees']} communautes, {ligne['duree_s']:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
