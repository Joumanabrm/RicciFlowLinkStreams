"""Protocole Piste A sur l'Overlapping Mosaic Benchmark.

Pour chaque scenario et chaque graine :
  1. generation Mosaic (generateur de M. Waffo Kemgne, inchange) ;
  2. Piste A (graphe evenementiel + flot de Ricci + chirurgie) ;
  3. baselines : graphe agrege, snapshots, Louvain sur le meme graphe evenementiel, LSFALO, LSCPM ;
  4. metriques de l'article : F~1_LS, NMI_LS, Q_LS^CM (+ F1 1-1, ARI / NMI si partition).

Par defaut, les sorties vont dans sorties/ (ignore par git). Pour une campagne
a publier, donner explicitement --sortie resultats/<nom> --figures figures/<nom>.

Exemples :
    python experiences/mosaic_piste_a.py --graines 0 1 2
    python experiences/mosaic_piste_a.py --graines 0 --segments --ablation
"""

import argparse
import csv
import json
import os
import sys
import time

import numpy as np

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "src"))

from ricci_ls.baselines import baseline_agrege, baseline_snapshots, louvain_evenementiel  # noqa: E402
from ricci_ls.chirurgie import choisir_seuil, couper, vers_communautes                    # noqa: E402
from ricci_ls.courbure import calculer_courbures                                          # noqa: E402
from ricci_ls.figures import (etiqueter_aretes, figure_chirurgie, figure_courbures,       # noqa: E402
                              figure_poids, figure_vxt)
from ricci_ls.graphe_evenementiel import construire_graphe_evenementiel, resume          # noqa: E402
from ricci_ls.lsfalo import lsfalo                                                        # noqa: E402
from ricci_ls.lscpm import lscpm_meilleur_k                                               # noqa: E402
from ricci_ls.metriques import evaluer                                                    # noqa: E402
from ricci_ls.mosaic import generer_mosaic, proportion_liens_internes, verite_observable  # noqa: E402
from ricci_ls.pipeline import piste_a                                                     # noqa: E402

SCENARIOS = {
    # partition (Mosaic d'origine) : ARI / NMI de partition calculables
    "partition": dict(ot_frac=0.0, on_frac=0.0),
    # recouvrement en temps et en noeuds
    "chevauchement": dict(ot_frac=0.2, on_frac=0.2),
    # recouvrement + derive (jitter)
    "jitter": dict(ot_frac=0.2, on_frac=0.2, jitter_prob=0.3),
}

# reglages par defaut de la Piste A (justifies dans docs/piste_a.md et par l'ablation)
PISTE_A = dict(representation="cases", resolution=3.0, lam=1 / 3, alpha=0.5, p=2,
               iterations=15, pas=1.0, regle="modularite")
DELTA_MODULARITE = 1.0      # Delta-transformation pour Q_LS^CM (liens instantanes -> [t, t + Delta])
PROCESSUS = 1               # fixe par --processus (calcul de la courbure en parallele)
DELTA_LSFALO = 2.0          # Delta-transformation donnee a LSFALO (il travaille sur des liens intervalles)


def arrondir(d):
    return {k: (round(v, 4) if isinstance(v, float) else v) for k, v in d.items()}


def un_run(nom, params_mosaic, graine, dossier_fig, segments=False, figures=True):
    L, V, M, infos = generer_mosaic(seed=graine, **params_mosaic)
    LD = L.delta_transformation(DELTA_MODULARITE)
    contexte = {"scenario": nom, "graine": graine, "nb_liens": infos["nb_liens"],
                "communautes_verite": len(V),
                "phi_mesure": round(1 - proportion_liens_internes(L, V), 4)}
    lignes, resultats = [], {}

    def noter(methode, communautes, duree, extra=None):
        r = evaluer(communautes, V, LD)
        r.update(contexte, methode=methode, duree_s=round(duree, 2), **(extra or {}))
        lignes.append(arrondir(r))
        resultats[methode] = communautes
        print(f"    {methode:<22} F1_LS={r['f1_ls']:.3f}  NMI_LS={r['nmi_ls']:.3f}  "
              f"Q_CM={r['q_cm']:.3f}  Q_CM_loc={r['q_cm_locale']:.3f}  ({r['nb_detectees']} communautes, {duree:.0f} s)", flush=True)

    noter("plafond_observable", verite_observable(L, V), 0.0)

    r = piste_a(L, garder_courbures=figures, processus=PROCESSUS, **PISTE_A)
    noter("piste_A", r["communautes"], r["duree"],
          {"iterations_faites": len(r["historique"]), "seuil": round(r["seuil"], 4),
           **{f"graphe_{k}": v for k, v in resume(r["graphe"]).items()}})

    if segments:
        rs = piste_a(LD, processus=PROCESSUS,
                     **{**PISTE_A, "representation": "segments", "resolution": None, "lam": 1.0})
        noter("piste_A_segments", rs["communautes"], rs["duree"],
              {**{f"graphe_{k}": v for k, v in resume(rs["graphe"]).items()}})

    t = time.perf_counter()
    noter("louvain_evenementiel",
          louvain_evenementiel(L, lam=PISTE_A["lam"], resolution=PISTE_A["resolution"], seed=graine),
          time.perf_counter() - t)
    t = time.perf_counter()
    rl = lsfalo(L.delta_transformation(DELTA_LSFALO), verite=V)
    noter("lsfalo", rl["communautes"], time.perf_counter() - t,
          {"lsfalo_couche": rl["couche"], "lsfalo_cliques": rl["nb_cliques"]})
    if rl.get("F1_oracle_par_couche"):
        # reference seulement : couche choisie avec la verite terrain, comme dans les scripts LSFALO
        ro = lsfalo(L.delta_transformation(DELTA_LSFALO), verite=V, choix_couche="oracle_f1")
        noter("lsfalo_oracle", ro["communautes"], 0.0, {"lsfalo_couche": ro["couche"]})
    t = time.perf_counter()
    rc = lscpm_meilleur_k(L.delta_transformation(DELTA_LSFALO), echelle=100)
    noter("lscpm", rc["communautes"], time.perf_counter() - t, {"lscpm_k": rc["k"]})
    for k, comms in rc["par_k"].items():     # l'article rapporte chaque k
        noter(f"lscpm_k{k}", comms, 0.0)
    t = time.perf_counter()
    noter("ricci_agrege", baseline_agrege(L, p=PISTE_A["p"], processus=PROCESSUS), time.perf_counter() - t)
    t = time.perf_counter()
    noter("ricci_snapshots_10", baseline_snapshots(L, 10.0, p=PISTE_A["p"], processus=PROCESSUS), time.perf_counter() - t)

    if figures:
        noeuds = list(range(params_mosaic.get("nodes", 60)))
        T = L.T
        figure_vxt([("Verite terrain (Mosaic)", V), ("Piste A", resultats["piste_A"]),
                    ("Louvain evenementiel", resultats["louvain_evenementiel"]),
                    ("Ricci par snapshots", resultats["ricci_snapshots_10"])],
                   T, noeuds, os.path.join(dossier_fig, f"{nom}_communautes_vxt.png"), L,
                   titre=f"Communautes dans V x T - scenario {nom}, graine {graine}")
        G0 = construire_graphe_evenementiel(L, lam=PISTE_A["lam"], resolution=PISTE_A["resolution"])
        calculer_courbures(G0, PISTE_A["alpha"], PISTE_A["p"])
        etiquette = etiqueter_aretes(G0, V)
        types = {e: etiquette[e].split()[0] for e in etiquette}
        k0 = {(x, y): d["courbure"] for x, y, d in G0.edges(data=True)}
        kf = r["historique"][-1]["courbures"]
        figure_courbures(k0, kf, types, os.path.join(dossier_fig, f"{nom}_courbures.png"))
        figure_poids(r["historique"], etiquette, os.path.join(dossier_fig, f"{nom}_poids.png"))
        figure_chirurgie(r["graphe"], r["seuil"], etiquette,
                         os.path.join(dossier_fig, f"{nom}_chirurgie.png"))
    return lignes, (L, V, r)


def ablation(L, V, r_ref, dossier):
    """Sensibilite aux parametres sur une instance : resolution, lambda, p, regle de chirurgie."""
    LD = L.delta_transformation(DELTA_MODULARITE)
    lignes = []

    def noter(param, valeur, communautes, duree):
        res = evaluer(communautes, V, LD)
        res.update(parametre=param, valeur=valeur, duree_s=round(duree, 1))
        lignes.append(arrondir(res))
        print(f"    {param}={valeur:<12} F1_LS={res['f1_ls']:.3f} NMI_LS={res['nmi_ls']:.3f}", flush=True)

    # regles de chirurgie : meme flot, seuils differents (aucune verite terrain utilisee)
    G = r_ref["graphe"]
    for regle in ["modularite", "ecart_type", "quantile"]:
        H, _ = couper(G, choisir_seuil(G, regle))
        noter("regle", regle, vers_communautes(H), 0)
    for res_ in [1.0, 2.0, 5.0]:
        r = piste_a(L, processus=PROCESSUS, **{**PISTE_A, "resolution": res_, "lam": 1 / res_})
        noter("resolution", res_, r["communautes"], r["duree"])
    for lam in [0.1, 1.0]:
        r = piste_a(L, processus=PROCESSUS, **{**PISTE_A, "lam": lam})
        noter("lambda", lam, r["communautes"], r["duree"])
    r = piste_a(L, processus=PROCESSUS, **{**PISTE_A, "p": 0})
    noter("p", 0, r["communautes"], r["duree"])
    ecrire_csv(lignes, os.path.join(dossier, "ablation.csv"))
    return lignes


def ecrire_csv(lignes, fichier):
    cles = []
    for l in lignes:
        for k in l:
            if k not in cles:
                cles.append(k)
    with open(fichier, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cles)
        w.writeheader()
        w.writerows(lignes)


def tableau_resume(lignes, fichier):
    metriques = ["f1_ls", "nmi_ls", "q_cm", "q_cm_locale", "f1_1a1", "ari", "nb_detectees", "duree_s"]
    groupes = {}
    for l in lignes:
        groupes.setdefault((l["scenario"], l["methode"]), []).append(l)
    texte = ["| scenario | methode | n | " + " | ".join(metriques) + " |",
             "|---" * (3 + len(metriques)) + "|"]
    for (sc, me), ls in groupes.items():
        cell = []
        for m in metriques:
            v = np.array([l[m] for l in ls], dtype=float)
            v = v[~np.isnan(v)]
            cell.append("-" if len(v) == 0 else
                        (f"{v.mean():.3f} ± {v.std():.3f}" if len(v) > 1 else f"{v.mean():.3f}"))
        texte.append(f"| {sc} | {me} | {len(ls)} | " + " | ".join(cell) + " |")
    with open(fichier, "w", encoding="utf-8") as f:
        f.write("\n".join(texte) + "\n")
    print("\n".join(texte))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scenarios", nargs="+", default=list(SCENARIOS), choices=list(SCENARIOS))
    ap.add_argument("--graines", nargs="+", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--noeuds", type=int, default=60)
    ap.add_argument("--duree", type=float, default=60.0)
    ap.add_argument("--segments", action="store_true",
                    help="ajoute la Piste A en representation 'segments' (Delta-transformation, plus lent)")
    ap.add_argument("--ablation", action="store_true", help="etude de sensibilite sur la 1re instance")
    ap.add_argument("--processus", type=int, default=max(1, (os.cpu_count() or 2) - 1),
                    help="processus pour la courbure (defaut : nombre de coeurs - 1 ; resultat identique)")
    # par defaut : dossier de brouillon ignore par git, pour qu'un essai n'ecrase
    # jamais les resultats publies dans resultats/ et figures/
    ap.add_argument("--sortie", default=os.path.join(RACINE, "sorties", "resultats"),
                    help="dossier des CSV (defaut : sorties/resultats, ignore par git)")
    ap.add_argument("--figures", default=os.path.join(RACINE, "sorties", "figures"),
                    help="dossier des figures (defaut : sorties/figures, ignore par git)")
    args = ap.parse_args()
    global PROCESSUS
    PROCESSUS = args.processus
    print(f"Courbure calculee avec {PROCESSUS} processus", flush=True)
    os.makedirs(args.sortie, exist_ok=True)
    os.makedirs(args.figures, exist_ok=True)

    lignes, premiere = [], None
    for nom in args.scenarios:
        params = {"nodes": args.noeuds, "t_end": args.duree, **SCENARIOS[nom]}
        for g in args.graines:
            print(f"== scenario {nom}, graine {g}", flush=True)
            ls, inst = un_run(nom, params, g, args.figures, segments=args.segments,
                              figures=(g == args.graines[0]))
            lignes += ls
            if premiere is None:
                premiere = inst
            ecrire_csv(lignes, os.path.join(args.sortie, "mosaic_runs.csv"))

    print("\n== Resume (moyenne ± ecart-type sur les graines)")
    tableau_resume(lignes, os.path.join(args.sortie, "mosaic_resume.md"))
    with open(os.path.join(args.sortie, "parametres.json"), "w", encoding="utf-8") as f:
        json.dump({"piste_a": PISTE_A, "scenarios": SCENARIOS, "graines": args.graines,
                   "noeuds": args.noeuds, "duree": args.duree,
                   "delta_modularite": DELTA_MODULARITE, "delta_lsfalo": DELTA_LSFALO,
                   "processus": PROCESSUS}, f, indent=2)
    if args.ablation and premiere is not None:
        print("\n== Ablation (premiere instance)")
        L, V, r = premiere
        ablation(L, V, r, args.sortie)


if __name__ == "__main__":
    main()
