"""Lecture des instances Mosaic fournies par Martin (dossier datasets/MOSAIC).

Chaque instance MOSAIC_phi0pX_runYY contient :
  - <nom>_instant_uvt.edges : un lien instantane par ligne, "t u v" ;
  - <nom>_GT_interval_communities.txt : une communaute par ligne,
    "id : u - a b, c d ; v - a b ; ...".
Les fichiers Delta_* sont les versions Delta-transformees qu'il a utilisees
pour LSCPM et LSFALO (avec le Delta du nom multiplie par 100, voir verifier_delta).
"""

import os
import re

from .communaute import Communaute
from .linkstream import LinkStream


def lire_communautes(chemin):
    communautes = []
    with open(chemin, encoding="utf-8") as f:
        for ligne in f:
            if ":" not in ligne:
                continue
            cid, reste = ligne.split(":", 1)
            C = Communaute(cid.strip())
            for morceau in reste.split(";"):
                morceau = morceau.strip()
                if not morceau:
                    continue
                u, intervalles = morceau.split("-", 1)
                nombres = [float(x) for x in re.findall(r"[-\d.]+", intervalles)]
                for a, b in zip(nombres[0::2], nombres[1::2]):
                    C.ajouter_membre(int(u), a, b)
            if C.membres:
                communautes.append(C)
    return communautes


def charger_instance(dossier, debut=0.0, fin=1000.0, noeuds=100):
    """Renvoie (L, verite, infos) pour un dossier MOSAIC_phi0pX_runYY."""
    nom = os.path.basename(os.path.normpath(dossier))
    L = LinkStream(debut, fin)
    for u in range(noeuds):
        L.ajouter_noeud(u)
    with open(os.path.join(dossier, f"{nom}_instant_uvt.edges"), encoding="utf-8") as f:
        for ligne in f:
            p = ligne.split()
            if len(p) < 3:
                continue
            t, u, v = float(p[0]), int(p[1]), int(p[2])
            if u != v:
                L.ajouter_lien(u, v, t)
    verite = lire_communautes(os.path.join(dossier, f"{nom}_GT_interval_communities.txt"))
    m = re.search(r"phi(\d)p(\d+)_run(\d+)", nom)
    infos = {"instance": nom, "phi": float(f"{m.group(1)}.{m.group(2)}") if m else None,
             "run": int(m.group(3)) if m else None, "nb_liens": len(L.E),
             "communautes_verite": len(verite)}
    return L, verite, infos


def lister_instances(racine):
    return sorted(os.path.join(racine, d) for d in os.listdir(racine)
                  if d.startswith("MOSAIC_phi") and os.path.isdir(os.path.join(racine, d)))
