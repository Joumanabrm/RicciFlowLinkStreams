"""Lecture des donnees SocioPatterns au format de LSFALO (exemple HSD11 du depot).

* liens : `b e u v` (secondes, entiers, eventuellement avec des zeros devant) ;
* verite terrain : `id : u - b e, b e ; v - b e ; ...`.
"""

from .communaute import Communaute
from .linkstream import LinkStream


def charger_liens(fichier, debut=0):
    """Link stream intervalle.  T commence a `debut` (0 par defaut, comme LSFALO,
    dont la modularite prend |T| = derniere fin de lien)."""
    liens = []
    with open(fichier) as f:
        for ligne in f:
            if ligne.strip():
                b, e, u, v = ligne.split()[:4]
                liens.append((int(b), int(e), int(u), int(v)))
    L = LinkStream(debut, max(e for b, e, u, v in liens))
    for b, e, u, v in liens:
        if u != v:
            L.ajouter_lien(u, v, b, e)
    return L


def charger_verite(fichier):
    communautes = []
    with open(fichier) as f:
        for ligne in f:
            if ":" not in ligne:
                continue
            ident, reste = ligne.split(":", 1)
            C = Communaute(int(ident))
            for partie in reste.split(";"):
                if "-" not in partie:
                    continue
                u, intervalles = partie.split("-", 1)
                for iv in intervalles.split(","):
                    if iv.strip():
                        b, e = iv.split()
                        C.ajouter_membre(int(u), int(b), int(e))
            communautes.append(C)
    return communautes
