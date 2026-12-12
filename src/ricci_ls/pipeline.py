"""Methode complete de la Piste A : link stream -> communautes temporelles."""

import time

from .chirurgie import choisir_seuil, couper, vers_communautes
from .flot import flot_ricci
from .graphe_evenementiel import construire_graphe_evenementiel


def piste_a(L, lam=1.0, resolution=None, representation=None, alpha=0.5, iterations=20, pas=1.0,
            tolerance=1e-2, p=0, regle="modularite", options_regle=None,
            min_noeuds=2, garder_courbures=False, verbeux=False, processus=1, cS=1.0,
            lam_convexe=None, lam_normalise=None, optim=()):
    """Parametres (notations du sujet) :
        lam         lambda de d_lambda = cS + lambda |t' - t| (persistance)
        cS          longueur d'une arete d'interaction (1 par defaut)
        lam_convexe forme de l'encadrant, d = lam*cS + (1 - lam)|t' - t| avec lam
                    dans ]0, 1[ : aretes d'interaction de longueur lam_convexe,
                    persistance (1 - lam_convexe)|t' - t|. Remplace lam ; cS
                    (1 par defaut) multiplie le terme d'interaction.
                    Equivalente a cS + lam'|t' - t| avec lam' = (1 - lam)/lam, a un
                    facteur d'echelle lam pres (sans effet si p = 0).
        lam_normalise forme normalisee de l'encadrant,
                    d = lam*cS + (1 - lam)|t' - t|/|T|, |T| = duree du link stream,
                    lam dans ]0, 1[ : les deux termes sont dans [0, 1] et la
                    distance ne depend plus de l'unite de temps. Remplace lam ;
                    cS (1 par defaut) multiplie le terme d'interaction.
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
    if lam_convexe is not None and lam_normalise is not None:
        raise ValueError("lam_convexe et lam_normalise ne se combinent pas")
    if lam_convexe is not None:
        if not 0 < lam_convexe < 1:
            raise ValueError("lam_convexe doit etre dans ]0, 1[")
        cS, lam = lam_convexe * cS, 1.0 - lam_convexe
    if lam_normalise is not None:
        if not 0 < lam_normalise < 1:
            raise ValueError("lam_normalise doit etre dans ]0, 1[")
        duree = float(L.T[1] - L.T[0])
        if duree <= 0:
            raise ValueError("Link stream de duree nulle : |T| doit etre > 0")
        cS, lam = lam_normalise * cS, (1.0 - lam_normalise) / duree
    G = construire_graphe_evenementiel(L, lam=lam, resolution=resolution, cS=cS,
                                       representation=representation)
    historique = flot_ricci(G, iterations=iterations, pas=pas, alpha=alpha,
                            tolerance=tolerance, p=p,
                            garder_courbures=garder_courbures, verbeux=verbeux,
                            processus=processus, optim=optim)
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
