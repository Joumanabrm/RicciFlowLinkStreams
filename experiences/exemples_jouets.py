"""Petits link streams (donnees/) : figures lisibles de courbure, poids, chirurgie,
communautes.  Memes reglages que le depot d'origine (p = 0, 100 iterations, regle 3 sigma)."""

import argparse
import os
import sys

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "src"))

from ricci_ls.chirurgie import couper, seuil_ecart_type, vers_communautes   # noqa: E402
from ricci_ls.courbure import calculer_courbures                            # noqa: E402
from ricci_ls.figures import figure_chirurgie, figure_courbures, figure_vxt  # noqa: E402
from ricci_ls.flot import flot_ricci                                        # noqa: E402
from ricci_ls.graphe_evenementiel import construire_graphe_evenementiel     # noqa: E402
from ricci_ls.linkstream import LinkStream                                  # noqa: E402


def main(dossier=os.path.join(RACINE, "sorties", "figures")):
    os.makedirs(dossier, exist_ok=True)
    for nom in ["exemple_groupes", "exemple_chirurgie"]:
        L = LinkStream().charger(os.path.join(RACINE, "donnees", nom + ".txt"))
        for rep in ["instants", "segments"]:
            G = construire_graphe_evenementiel(L, representation=rep)
            calculer_courbures(G)
            k0 = {(x, y): d["courbure"] for x, y, d in G.edges(data=True)}
            types = {(x, y): d["type"] for x, y, d in G.edges(data=True)}
            flot_ricci(G, iterations=100)
            calculer_courbures(G)
            kf = {(x, y): d["courbure"] for x, y, d in G.edges(data=True)}
            seuil = seuil_ecart_type(G)
            H, coupees = couper(G, seuil)
            comms = vers_communautes(H)
            prefixe = os.path.join(dossier, f"jouet_{nom}_{rep}")
            figure_courbures(k0, kf, types, prefixe + "_courbures.png")
            figure_chirurgie(G, seuil, types, prefixe + "_chirurgie.png")
            figure_vxt([(f"{nom} ({rep})", comms)], L.T, sorted(L.V), prefixe + "_communautes.png", L)
            print(f"{nom:<18} {rep:<9} {len(comms)} communautes, aretes coupees : {coupees}")
            for C in comms:
                C.afficher()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--figures", default=os.path.join(RACINE, "sorties", "figures"),
                    help="dossier des figures (defaut : sorties/figures, ignore par git)")
    main(ap.parse_args().figures)
