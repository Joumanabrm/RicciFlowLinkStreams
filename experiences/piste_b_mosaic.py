"""Piste B contre piste A sur l'Overlapping Mosaic Benchmark, et etude de sensibilite.

Base validee avec les M2 : D = omega ln(1 + d_S/sigma) + (1 - omega) ln(1 + dt/tau),
q = exp(-D), N+ = contacts directs dans [t, t + tau_h], tau_h = k tau,
sigma = diametre, tau = ecart median ; etats, aretes, flot (15 iterations, eta = 1)
et chirurgie (modularite) identiques a la piste A.

    python experiences/piste_b_mosaic.py --graines 0 1 2
    python experiences/piste_b_mosaic.py --graines 0 --ablation
"""

import argparse
import os
import sys

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "src"))
sys.path.insert(0, os.path.join(RACINE, "experiences"))

from mosaic_piste_a import PISTE_A, SCENARIOS, arrondir, ecrire_csv, tableau_resume  # noqa: E402
from ricci_ls.courbure import calculer_courbures                                    # noqa: E402
from ricci_ls.figures import (etiqueter_aretes, figure_chirurgie, figure_courbures,  # noqa: E402
                              figure_poids, figure_vxt)
from ricci_ls.graphe_evenementiel import construire_graphe_evenementiel             # noqa: E402
from ricci_ls.metriques import evaluer                                              # noqa: E402
from ricci_ls.mosaic import generer_mosaic, proportion_liens_internes                # noqa: E402
from ricci_ls.pipeline import piste_a                                               # noqa: E402
from ricci_ls.piste_b import (appliquer_longueurs, calculer_courbures_b, echelles,   # noqa: E402
                              mesures_temporelles, piste_b)

# base validee : seuls omega et k sont des parametres de l'etude de sensibilite
PISTE_B = dict(representation="cases", resolution=3.0, omega=0.5, k=5.0, alpha=0.5,
               iterations=15, pas=1.0, regle="modularite")
DELTA_EVAL = 1.0


def resume_par_classe(G, etiquette, attribut):
    import numpy as np
    out = {}
    for c in sorted(set(etiquette.values())):
        v = [G.edges[e][attribut] for e in etiquette if etiquette[e] == c]
        out[c] = float(np.median(v))
    return out


def un_run(nom, params, graine, dossier_fig, figures=False):
    L, V, M, infos = generer_mosaic(seed=graine, **params)
    LD = L.delta_transformation(DELTA_EVAL)
    ctx = {"scenario": nom, "graine": graine, "nb_liens": infos["nb_liens"],
           "phi_mesure": round(1 - proportion_liens_internes(L, V), 4)}
    lignes, comms = [], {}

    def noter(methode, r, extra=None):
        e = evaluer(r["communautes"], V, LD)
        e.update(ctx, methode=methode, duree_s=round(r["duree"], 1), **(extra or {}))
        lignes.append(arrondir(e))
        comms[methode] = r["communautes"]
        print(f"    {methode:<10} F1_LS={e['f1_ls']:.3f}  NMI_LS={e['nmi_ls']:.3f}  ARI={e['ari']:.3f}  "
              f"({e['nb_detectees']} communautes, {r['duree']:.0f} s)", flush=True)

    ra = piste_a(L, garder_courbures=figures, **PISTE_A)
    noter("piste_A", ra)
    rb = piste_b(L, garder_courbures=figures, **PISTE_B)
    noter("piste_B", rb, {f"echelle_{k}": round(v, 3) for k, v in rb["echelles"].items()})

    if figures:
        noeuds = list(range(params.get("nodes", 60)))
        figure_vxt([("Verite terrain (Mosaic)", V), ("Piste A", comms["piste_A"]),
                    ("Piste B", comms["piste_B"])], L.T, noeuds,
                   os.path.join(dossier_fig, f"pisteB_{nom}_communautes_vxt.png"), L,
                   titre=f"Piste A et piste B - scenario {nom}, graine {graine}")
        # courbures de depart et poids, par classe d'arete, pour la piste B
        G0 = construire_graphe_evenementiel(L, lam=1.0, resolution=PISTE_B["resolution"])
        ech = rb["echelles"]
        appliquer_longueurs(G0, PISTE_B["omega"], ech["sigma"], ech["tau"])
        mes = mesures_temporelles(G0, PISTE_B["omega"], ech["sigma"], ech["tau"], ech["tau_h"],
                                  PISTE_B["alpha"])
        calculer_courbures_b(G0, mes)
        etiquette = etiqueter_aretes(G0, V)
        types = {e: etiquette[e].split()[0] for e in etiquette}
        k0 = {(x, y): d["courbure"] for x, y, d in G0.edges(data=True)}
        figure_courbures(k0, rb["historique"][-1]["courbures"], types,
                         os.path.join(dossier_fig, f"pisteB_{nom}_courbures.png"))
        figure_poids(rb["historique"], etiquette, os.path.join(dossier_fig, f"pisteB_{nom}_poids.png"))
        figure_chirurgie(rb["graphe"], rb["seuil"], etiquette,
                         os.path.join(dossier_fig, f"pisteB_{nom}_chirurgie.png"))
        # meme diagnostic pour la piste A, a titre de comparaison
        GA = construire_graphe_evenementiel(L, lam=PISTE_A["lam"], resolution=PISTE_A["resolution"])
        calculer_courbures(GA, PISTE_A["alpha"], PISTE_A["p"])
        diag = {"courbure_r0_A": resume_par_classe(GA, etiquette, "courbure"),
                "courbure_r0_B": resume_par_classe(G0, etiquette, "courbure"),
                "poids_final_A": resume_par_classe(ra["graphe"], etiquette, "weight"),
                "poids_final_B": resume_par_classe(rb["graphe"], etiquette, "weight")}
        return lignes, (L, V), diag
    return lignes, (L, V), None


def ablation(L, V, dossier):
    LD = L.delta_transformation(DELTA_EVAL)
    lignes = []

    def noter(param, valeur, r):
        e = evaluer(r["communautes"], V, LD)
        e.update(parametre=param, valeur=valeur, tau_h=round(r["echelles"]["tau_h"], 2),
                 duree_s=round(r["duree"], 1))
        lignes.append(arrondir(e))
        print(f"    {param}={valeur:<10} F1_LS={e['f1_ls']:.3f}  NMI_LS={e['nmi_ls']:.3f}  "
              f"({e['nb_detectees']} communautes)", flush=True)
        ecrire_csv(lignes, os.path.join(dossier, "ablation_piste_B.csv"))

    for omega in [0.1, 0.3, 0.5, 0.7, 0.9]:
        noter("omega", omega, piste_b(L, **{**PISTE_B, "omega": omega}))
    for k in [2.0, 10.0]:          # k = 5 est deja la valeur de reference (omega = 0,5)
        noter("k", k, piste_b(L, **{**PISTE_B, "k": k}))
    duree = L.T[1] - L.T[0]
    noter("horizon_extreme", "T/2", piste_b(L, **{**PISTE_B, "tau_h": duree / 2}))
    return lignes


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scenarios", nargs="+", default=["partition", "chevauchement"], choices=list(SCENARIOS))
    ap.add_argument("--graines", nargs="+", type=int, default=[0, 1, 2])
    ap.add_argument("--ablation", action="store_true")
    ap.add_argument("--sortie", default=os.path.join(RACINE, "sorties", "resultats"))
    ap.add_argument("--figures", default=os.path.join(RACINE, "sorties", "figures"))
    args = ap.parse_args()
    os.makedirs(args.sortie, exist_ok=True)
    os.makedirs(args.figures, exist_ok=True)

    import json
    lignes, premiere, diags = [], None, {}
    for nom in args.scenarios:
        for g in args.graines:
            print(f"== scenario {nom}, graine {g}", flush=True)
            ls, inst, diag = un_run(nom, {"nodes": 60, "t_end": 60.0, **SCENARIOS[nom]}, g,
                                    args.figures, figures=(g == args.graines[0]))
            lignes += ls
            if diag:
                diags[nom] = diag
            premiere = premiere or inst
            ecrire_csv(lignes, os.path.join(args.sortie, "piste_B_mosaic.csv"))
    print("\n== Resume")
    tableau_resume(lignes, os.path.join(args.sortie, "piste_B_mosaic_resume.md"))
    with open(os.path.join(args.sortie, "piste_B_diagnostic.json"), "w", encoding="utf-8") as f:
        json.dump({"piste_B": PISTE_B, "diagnostic_graine0": diags}, f, indent=2, ensure_ascii=False)
    if args.ablation:
        print("\n== Ablation piste B (premiere instance)")
        ablation(*premiere, args.sortie)


if __name__ == "__main__":
    main()
