"""Adaptateur vers LSCPM (A. Baudin, L. Tabourier, C. Magnien, TIME 2023).

Code officiel (licence MIT) embarque tel quel dans external/lscpm
(https://gitlab.lip6.fr/baudin/lscpm).  LSCPM etend la percolation de cliques
(CPM) aux link streams : deux k-cliques maximales (C_k, I) sont adjacentes si
elles partagent k - 1 noeuds pendant une duree non nulle, et une communaute est
l'ensemble des noeuds temporels d'une classe de k-cliques reliees.

Ce module ecrit le link stream au format attendu (`b e u v`, temps entiers,
tries par debut, sans chevauchement pour une meme paire), lance les deux scripts
comme `lscpm.sh` (sans passer par bash, pour fonctionner aussi sous Windows) et
relit les communautes en objets Communaute.
"""

import os
import subprocess
import sys
import tempfile

from .communaute import Communaute
from .metriques import fusionner_intervalles, modularite_ls_cm

_ICI = os.path.dirname(os.path.abspath(__file__))
_RACINE_LSCPM = os.path.normpath(os.path.join(_ICI, "..", "..", "external", "lscpm"))


def _entier(t, echelle):
    return int(round(t * echelle))


def ecrire_linkstream(L, fichier, echelle=1, t0=None):
    """Ecrit L au format LSCPM ; les liens d'une meme paire qui se chevauchent sont fusionnes."""
    t0 = L.T[0] if t0 is None else t0
    paires = {}
    for d, f, u, v in L.E:
        paires.setdefault((min(u, v), max(u, v)), []).append((_entier(d - t0, echelle),
                                                             _entier(f - t0, echelle)))
    liens = sorted((b, e, u, v) for (u, v), I in paires.items() for b, e in fusionner_intervalles(I))
    with open(fichier, "w") as f:
        for b, e, u, v in liens:
            f.write(f"{b} {e} {u} {v}\n")
    return len(liens)


def lire_communautes(texte, echelle=1, t0=0.0, prefixe="lscpm"):
    """Sortie de LS_CPM.py : `id : u - b e, b e ; v - b e ; ...`."""
    communautes = []
    for ligne in texte.splitlines():
        if ":" not in ligne:
            continue
        ident, reste = ligne.split(":", 1)
        C = Communaute(f"{prefixe}{ident.strip()}")
        for partie in reste.split(";"):
            if "-" not in partie:
                continue
            u, intervalles = partie.split("-", 1)
            for iv in intervalles.split(","):
                p = iv.split()
                if len(p) == 2:
                    b, e = int(p[0]), int(p[1])
                    C.ajouter_membre(int(u), b / echelle + t0, e / echelle + t0)
        if C.membres:
            communautes.append(C)
    return communautes


def _kcliques(fichier, k):
    return subprocess.run([sys.executable, os.path.join(_RACINE_LSCPM, "LS_kCliques.py"), fichier, str(k)],
                          check=True, capture_output=True, text=True).stdout


def lscpm(L, k=3, echelle=1):
    """Communautes LSCPM de L pour une taille de clique k >= 3.

    L doit etre un link stream intervalle (Delta-transformer un flot instantane).
    echelle : facteur applique aux temps avant arrondi a l'entier (Mosaic : 100).
    """
    if k < 3:
        raise ValueError("LSCPM demande k >= 3")
    t0 = L.T[0]
    with tempfile.TemporaryDirectory() as dossier:
        fichier = os.path.join(dossier, "linkstream.txt")
        ecrire_linkstream(L, fichier, echelle, t0)
        entree = _kcliques(fichier, k - 1) + "X\n" + _kcliques(fichier, k)
        sortie = subprocess.run([sys.executable, os.path.join(_RACINE_LSCPM, "LS_CPM.py"), str(k)],
                                input=entree, check=True, capture_output=True, text=True).stdout
    return lire_communautes(sortie, echelle, t0, prefixe=f"lscpm{k}_")


def lscpm_meilleur_k(L, ks=(3, 4, 5, 6, 7), echelle=1, verite=None, critere=None):
    """Lance LSCPM pour chaque k et choisit k sans verite terrain (max de Q_LS^CM).

    critere : fonction communautes -> score, a la place de Q_LS^CM (par exemple
    la modularite longitudinale, pour un critere commun a toutes les methodes).

    Renvoie {"communautes", "k", "par_k": {k: communautes}, "Q_par_k": {k: Q}}.
    L'article compare LSCPM pour chaque k ; on garde aussi le choix par Q pour
    une comparaison equitable avec les methodes sans parametre.
    """
    par_k, Q = {}, {}
    for k in ks:
        par_k[k] = lscpm(L, k, echelle)
        if not par_k[k]:
            Q[k] = float("-inf")
        else:
            Q[k] = critere(par_k[k]) if critere else modularite_ls_cm(L, par_k[k])
            if Q[k] != Q[k]:            # nan
                Q[k] = float("-inf")
    meilleur = max(ks, key=lambda k: Q[k])
    return {"communautes": par_k[meilleur], "k": meilleur, "par_k": par_k, "Q_par_k": Q}
