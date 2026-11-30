"""Integration de LSCPM (external/lscpm, code officiel non modifie)."""

import os
import subprocess
import sys

from conftest import DONNEES, RACINE
from test_lsfalo import exemple_groupes_numerote
from ricci_ls.linkstream import LinkStream
from ricci_ls.lscpm import lire_communautes, lscpm, lscpm_meilleur_k

LSCPM = os.path.join(RACINE, "external", "lscpm")


def test_lscpm_exemple_groupes():
    comms = {tuple(sorted((u, tuple(I)) for u, I in C.membres.items()))
             for C in lscpm(exemple_groupes_numerote(), k=3)}
    assert comms == {((1, ((0.0, 4.0),)), (2, ((0.0, 4.0),)), (3, ((0.0, 4.0),))),
                     ((3, ((6.0, 10.0),)), (4, ((0.0, 10.0),)), (5, ((0.0, 10.0),)), (6, ((0.0, 10.0),)))}


def test_lscpm_identique_au_script_officiel():
    # meme resultat que la commande de lscpm.sh sur l'exemple des auteurs
    fichier = os.path.join(LSCPM, "data-example", "contacts_1.ls")
    py = [sys.executable]
    k1 = subprocess.run(py + [os.path.join(LSCPM, "LS_kCliques.py"), fichier, "2"],
                        capture_output=True, text=True, check=True).stdout
    k2 = subprocess.run(py + [os.path.join(LSCPM, "LS_kCliques.py"), fichier, "3"],
                        capture_output=True, text=True, check=True).stdout
    ref = subprocess.run(py + [os.path.join(LSCPM, "LS_CPM.py"), "3"], input=k1 + "X\n" + k2,
                         capture_output=True, text=True, check=True).stdout
    E = [tuple(map(int, l.split())) for l in open(fichier)]
    L = LinkStream(min(e[0] for e in E), max(e[1] for e in E))
    for b, e, u, v in E:
        L.ajouter_lien(u, v, b, e)
    norm = lambda cs: sorted(sorted((u, tuple(I)) for u, I in C.membres.items()) for C in cs)
    assert norm(lscpm(L, 3)) == norm(lire_communautes(ref, t0=0))


def test_lscpm_choix_de_k_sans_verite():
    r = lscpm_meilleur_k(exemple_groupes_numerote(), ks=(3, 4))
    assert r["k"] in (3, 4) and set(r["par_k"]) == {3, 4}
