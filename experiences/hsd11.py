"""Donnees reelles : HSD11 (lycee de Marseille, 2011, SocioPatterns).

Utilise les fichiers fournis dans le depot LSFALO (external/lsfalo/data/examples/
HSD11_delta_600) : link stream deja Delta-transforme (Delta = 600 s), verite
terrain (12 communautes : 3 classes x 4 jours) et cliques maximales calculees
par M. Waffo Kemgne.  Section 7.3 de son article.

    python experiences/hsd11.py                       # resolutions 3600 et 600 s
    python experiences/hsd11.py --resolutions 3600    # plus rapide
"""

import argparse
import os
import sys
import time

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "src"))
sys.path.insert(0, os.path.join(RACINE, "experiences"))

from mosaic_piste_a import arrondir, ecrire_csv                                         # noqa: E402
from ricci_ls.baselines import baseline_agrege, baseline_snapshots, louvain_evenementiel  # noqa: E402
from ricci_ls.figures import figure_vxt                                                 # noqa: E402
from ricci_ls.graphe_evenementiel import resume                                         # noqa: E402
from ricci_ls.lsfalo import lsfalo                                                      # noqa: E402
from ricci_ls.metriques import evaluer                                                  # noqa: E402
from ricci_ls.pipeline import piste_a                                                   # noqa: E402
from ricci_ls.sociopatterns import charger_liens, charger_verite                        # noqa: E402

DOSSIER = os.path.join(RACINE, "external", "lsfalo", "data", "examples", "HSD11_delta_600")
LIENS = os.path.join(DOSSIER, "HSD11_Delta_600_interval_increasing_without_loop_normalized.edges")
CLIQUES = os.path.join(DOSSIER, "HSD11_Delta_600_interval_increasing_without_loop_normalized.txt")
VERITE = os.path.join(DOSSIER, "HSD11_Delta_600_GT_interval_communities.txt")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--resolutions", nargs="+", type=float, default=[3600.0, 600.0],
                    help="resolutions delta de la piste A, en secondes (lambda = 1 / delta)")
    ap.add_argument("--iterations", type=int, default=15)
    ap.add_argument("--processus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--sortie", default=os.path.join(RACINE, "sorties", "resultats"))
    ap.add_argument("--figures", default=os.path.join(RACINE, "sorties", "figures"))
    args = ap.parse_args()
    os.makedirs(args.sortie, exist_ok=True)
    os.makedirs(args.figures, exist_ok=True)

    L = charger_liens(LIENS)
    V = charger_verite(VERITE)
    print(f"HSD11 : {L} ; verite terrain : {len(V)} communautes ; {args.processus} processus", flush=True)
    lignes, montrer = [], []

    def noter(methode, communautes, duree, extra=None):
        r = evaluer(communautes, V, L)
        r.update(jeu="HSD11", methode=methode, duree_s=round(duree, 1), **(extra or {}))
        lignes.append(arrondir(r))
        print(f"    {methode:<28} F1_LS={r['f1_ls']:.3f}  NMI_LS={r['nmi_ls']:.3f}  "
              f"Q_CM={r['q_cm']:.3f}  Q_CM_loc={r['q_cm_locale']:.3f}  "
              f"({r['nb_detectees']} communautes, {duree:.0f} s)", flush=True)
        ecrire_csv(lignes, os.path.join(args.sortie, "hsd11.csv"))
        return communautes

    noter("verite_terrain", V, 0.0)

    for delta in args.resolutions:
        t = time.perf_counter()
        r = piste_a(L, representation="cases", resolution=delta, lam=1 / delta, p=2,
                    iterations=args.iterations, regle="modularite", processus=args.processus)
        C = noter(f"piste_A_delta{int(delta)}", r["communautes"], time.perf_counter() - t,
                  {"seuil": round(r["seuil"], 4), **{f"graphe_{k}": v for k, v in resume(r["graphe"]).items()}})
        montrer.append((f"Piste A (delta = {int(delta)} s)", C))
        t = time.perf_counter()
        C = noter(f"louvain_evenementiel_delta{int(delta)}",
                  louvain_evenementiel(L, lam=1 / delta, resolution=delta), time.perf_counter() - t)
        if delta == args.resolutions[0]:
            montrer.append((f"Louvain evenementiel (delta = {int(delta)} s)", C))

    t = time.perf_counter()
    rl = lsfalo(L, verite=V, fichier_cliques=CLIQUES)
    C = noter("lsfalo", rl["communautes"], time.perf_counter() - t, {"lsfalo_couche": rl["couche"]})
    montrer.append(("LSFALO (couche par modularite)", C))
    ro = lsfalo(L, verite=V, fichier_cliques=CLIQUES, choix_couche="oracle_f1")
    noter("lsfalo_oracle", ro["communautes"], 0.0, {"lsfalo_couche": ro["couche"]})

    t = time.perf_counter()
    noter("ricci_agrege", baseline_agrege(L, p=2, processus=args.processus), time.perf_counter() - t)
    t = time.perf_counter()
    noter("ricci_snapshots_3600", baseline_snapshots(L, 3600, p=2, processus=args.processus),
          time.perf_counter() - t)

    noeuds = sorted(L.V)
    figure_vxt([("Verite terrain", V)] + montrer[:3], (L.T[0], L.T[1]), noeuds,
               os.path.join(args.figures, "hsd11_communautes_vxt.png"), titre="HSD11 : communautes dans V x T")
    print("\nResultats :", os.path.join(args.sortie, "hsd11.csv"))


if __name__ == "__main__":
    main()
