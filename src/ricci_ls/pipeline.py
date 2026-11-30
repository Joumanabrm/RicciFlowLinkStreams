"""Methode complete de la Piste A : link stream -> communautes temporelles."""

import time

from .chirurgie import choisir_seuil, couper, vers_communautes
from .flot import flot_ricci
from .graphe_evenementiel import construire_graphe_evenementiel


def piste_a(L, lam=1.0, resolution=None, representation=None, alpha=0.5, iterations=20, pas=1.0,
            tolerance=1e-2, p=0, regle="modularite", options_regle=None,
            min_noeuds=2, garder_courbures=False, verbeux=False, processus=1):
    """Parametres (notations du sujet) :
        lam         lambda de d_lambda = cS + lambda |t' - t| (persistance)
        resolution  largeur des cases si representation = "cases"
        alpha       oisivete de la mesure locale ; p : mesure en exp(-w^p)
        iterations, pas (eta), tolerance : flot de Ricci
        regle       regle de chirurgie ("modularite", "ecart_type", "quantile")
        processus   nombre de processus pour la courbure (resultat identique)
    Renvoie un dictionnaire :
        communautes, graphe (apres flot), graphe_coupe, seuil, coupees,
        historique, duree (s).
    """
    debut = time.perf_counter()
    G = construire_graphe_evenementiel(L, lam=lam, resolution=resolution,
                                       representation=representation)
    historique = flot_ricci(G, iterations=iterations, pas=pas, alpha=alpha,
                            tolerance=tolerance, p=p,
                            garder_courbures=garder_courbures, verbeux=verbeux,
                            processus=processus)
    seuil = choisir_seuil(G, regle, **(options_regle or {}))
    H, coupees = couper(G, seuil)
    communautes = vers_communautes(H, min_noeuds=min_noeuds)
    return {
        "communautes": communautes,
        "graphe": G,
        "graphe_coupe": H,
        "seuil": seuil,
        "coupees": coupees,
        "historique": historique,
        "duree": time.perf_counter() - debut,
    }
