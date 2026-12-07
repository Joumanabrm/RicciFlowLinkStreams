"""Donnees reelles SocioPatterns (section 7.3 de l'article) a partir des fichiers bruts.

Les fichiers sont a placer dans donnees/sociopatterns/ (voir son LISEZMOI.md).
Construction du link stream et de la verite terrain : ricci_ls.sociopatterns
(reproduit exactement les fichiers HSD11 de M. Waffo Kemgne).

    python experiences/sociopatterns_reels.py --jeux HSD12 InVS13 InVS15
    python experiences/sociopatterns_reels.py --jeux HSD13 --delta 600
    python experiences/sociopatterns_reels.py --jeux HSD13 --methodes ricci_agrege ricci_snapshots
"""

METHODES = ["piste_A", "piste_B", "louvain_evenementiel", "lsfalo", "lscpm", "ricci_agrege", "ricci_snapshots"]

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
from ricci_ls.lscpm import lscpm_meilleur_k                                             # noqa: E402
from ricci_ls.metriques import evaluer, modularite_ls_cm                                # noqa: E402
from ricci_ls.pipeline import piste_a                                                   # noqa: E402
from ricci_ls.piste_b import piste_b                                                    # noqa: E402
from ricci_ls.sociopatterns import JEUX, construire_jeu                                 # noqa: E402


def evaluer_sans_verite(communautes, L):
    return {"nb_detectees": len(communautes),
            "q_cm": modularite_ls_cm(L, communautes),
            "q_cm_locale": modularite_ls_cm(L, communautes, "locale")}


def un_jeu(nom, args, lignes):
    L, V, infos = construire_jeu(nom, args.donnees, delta=args.delta)
    print(f"== {nom} : {infos}", flush=True)

    def noter(methode, communautes, duree, extra=None):
        r = evaluer(communautes, V, L) if V is not None else evaluer_sans_verite(communautes, L)
        r.update(jeu=nom, delta=args.delta, methode=methode, duree_s=round(duree, 1), **(extra or {}))
        lignes.append(arrondir(r))
        sup = f"F1_LS={r['f1_ls']:.3f}  NMI_LS={r['nmi_ls']:.3f}  " if V is not None else ""
        print(f"    {methode:<26} {sup}Q_CM={r['q_cm']:.3f}  Q_CM_loc={r['q_cm_locale']:.3f}  "
              f"({r['nb_detectees']} communautes, {duree:.0f} s)", flush=True)
        ecrire_csv(lignes, os.path.join(args.sortie, "sociopatterns.csv"))
        return communautes

    if V is not None:
        noter("verite_terrain", V, 0.0)
    montrer = []
    d = args.resolution
    if "piste_A" in args.methodes:
        t = time.perf_counter()
        r = piste_a(L, representation="cases", resolution=d, lam=1 / d, p=2,
                    iterations=args.iterations, processus=args.processus)
        montrer.append((f"Piste A (delta = {int(d)} s)",
                        noter("piste_A", r["communautes"], time.perf_counter() - t,
                              {f"graphe_{k}": v for k, v in resume(r["graphe"]).items()})))
    if "piste_B" in args.methodes:
        # base validee : memes etats que la piste A, omega = 0,5, tau_h = 5 tau
        t = time.perf_counter()
        rb = piste_b(L, representation="cases", resolution=d, omega=0.5, k=5.0,
                     iterations=args.iterations)
        montrer.append((f"Piste B (delta = {int(d)} s)",
                        noter("piste_B", rb["communautes"], time.perf_counter() - t,
                              {f"echelle_{k}": round(v, 2) for k, v in rb["echelles"].items()})))
    if "louvain_evenementiel" in args.methodes:
        t = time.perf_counter()
        montrer.append(("Louvain evenementiel",
                        noter("louvain_evenementiel", louvain_evenementiel(L, lam=1 / d, resolution=d),
                              time.perf_counter() - t)))
    if "lsfalo" in args.methodes and not args.sans_lsfalo:
        t = time.perf_counter()
        rl = lsfalo(L, verite=V)
        noter("lsfalo", rl["communautes"], time.perf_counter() - t,
              {"lsfalo_couche": rl["couche"], "lsfalo_cliques": rl["nb_cliques"]})
    if "lscpm" in args.methodes:
        t = time.perf_counter()
        rc = lscpm_meilleur_k(L)
        noter("lscpm", rc["communautes"], time.perf_counter() - t, {"lscpm_k": rc["k"]})
        for k, comms in rc["par_k"].items():     # l'article rapporte chaque k
            noter(f"lscpm_k{k}", comms, 0.0)
    if "ricci_agrege" in args.methodes:
        t = time.perf_counter()
        noter("ricci_agrege", baseline_agrege(L, p=2, processus=args.processus), time.perf_counter() - t)
    if "ricci_snapshots" in args.methodes:
        t = time.perf_counter()
        noter("ricci_snapshots_3600", baseline_snapshots(L, 3600, p=2, processus=args.processus),
              time.perf_counter() - t)

    paires = ([("Verite terrain", V)] if V is not None else []) + montrer
    if len(paires) > 1:
        figure_vxt(paires, L.T, sorted(L.V), os.path.join(args.figures, f"{nom}_communautes_vxt.png"),
                   titre=f"{nom} : communautes dans V x T")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jeux", nargs="+", default=list(JEUX), choices=list(JEUX))
    ap.add_argument("--delta", type=int, default=600, help="Delta-transformation (s), 600 comme dans l'article")
    ap.add_argument("--resolution", type=float, default=3600.0, help="resolution de la piste A (s)")
    ap.add_argument("--iterations", type=int, default=15)
    ap.add_argument("--processus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--sans-lsfalo", action="store_true")
    ap.add_argument("--methodes", nargs="+", default=METHODES, choices=METHODES,
                    help="methodes a lancer (par defaut : toutes)")
    ap.add_argument("--donnees", default=os.path.join(RACINE, "donnees", "sociopatterns"))
    ap.add_argument("--sortie", default=os.path.join(RACINE, "sorties", "resultats"))
    ap.add_argument("--figures", default=os.path.join(RACINE, "sorties", "figures"))
    args = ap.parse_args()
    os.makedirs(args.sortie, exist_ok=True)
    os.makedirs(args.figures, exist_ok=True)
    lignes = []
    for nom in args.jeux:
        un_jeu(nom, args, lignes)


if __name__ == "__main__":
    main()
