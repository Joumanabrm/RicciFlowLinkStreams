"""Chirurgie et reconstruction des communautes temporelles {(u, I_u)}.

1. choisir un seuil (plusieurs regles, comme demande par le sujet) ;
2. couper les aretes de poids > seuil ;
3. chaque composante connexe de nœuds temporels devient une communaute ;
4. les etats successifs d'un meme noeud encore relies par une arete de
   persistance sont fusionnes en un intervalle I_u.
"""

import networkx as nx
import numpy as np

from .communaute import Communaute


# ---------------------------------------------------------------- regles de seuil

def seuil_fixe(G, valeur):
    return valeur


def seuil_ecart_type(G, k=3):
    """moyenne + k * ecart-type des poids (regle « 3 sigma », regle par defaut d'origine)."""
    w = np.array([d["weight"] for _, _, d in G.edges(data=True)])
    return float(w.mean() + k * w.std())


def seuil_quantile(G, q=0.95):
    w = np.array([d["weight"] for _, _, d in G.edges(data=True)])
    return float(np.quantile(w, q))


def seuil_modularite(G, nb_candidats=60, poids_modularite=None):
    """Regle de Ni et al. 2019 : le seuil qui maximise la modularite de la coupe.

    Les candidats sont des quantiles des poids (au lieu de tous les poids
    distincts, ce qui etait quadratique).  Aucune verite terrain n'est utilisee.
    """
    w = np.array([d["weight"] for _, _, d in G.edges(data=True)])
    candidats = np.unique(np.quantile(w, np.linspace(0.5, 1.0, nb_candidats)))
    meilleur, meilleure_q = float(w.max()), -1.0
    for s in candidats:
        H, _ = couper(G, s)
        q = nx.community.modularity(G, nx.connected_components(H), weight=poids_modularite)
        if q > meilleure_q:
            meilleur, meilleure_q = float(s), q
    return meilleur


REGLES = {
    "ecart_type": seuil_ecart_type,
    "quantile": seuil_quantile,
    "modularite": seuil_modularite,
}


def choisir_seuil(G, regle="modularite", **options):
    if callable(regle):
        return regle(G, **options)
    if regle not in REGLES:
        raise ValueError(f"Regle inconnue : {regle} (choix : {sorted(REGLES)})")
    return REGLES[regle](G, **options)


# ---------------------------------------------------------------- coupe

def couper(G, seuil):
    H = G.copy()
    coupees = [(x, y) for x, y, d in G.edges(data=True) if d["weight"] > seuil]
    H.remove_edges_from(coupees)
    return H, coupees


# ---------------------------------------------------------------- reconstruction

def _intervalle(G, etat):
    I = G.nodes[etat].get("intervalle")
    return I if I is not None else (etat[1], etat[1])


def groupes_vers_communautes(H, groupes, min_noeuds=2):
    """Transforme des groupes de nœuds temporels en communautes {(u, I_u)}.

    Deux etats successifs de u dans le meme groupe sont dans le meme intervalle
    si l'arete de persistance qui les relie existe encore dans H.
    `min_noeuds` : nombre minimal de noeuds distincts (un « groupe » ne
    contenant qu'une seule personne n'est pas une communaute).
    """
    communautes = []
    for groupe in groupes:
        par_noeud = {}
        for u, t in groupe:
            par_noeud.setdefault(u, []).append((u, t))
        if len(par_noeud) < min_noeuds:
            continue
        C = Communaute(len(communautes) + 1)
        for u, etats in par_noeud.items():
            etats.sort(key=lambda e: e[1])
            debut = _intervalle(H, etats[0])[0]
            for e1, e2 in zip(etats, etats[1:]):
                if not H.has_edge(e1, e2):
                    C.ajouter_membre(u, debut, _intervalle(H, e1)[1])
                    debut = _intervalle(H, e2)[0]
            C.ajouter_membre(u, debut, _intervalle(H, etats[-1])[1])
        communautes.append(C)
    return communautes


def vers_communautes(H, min_noeuds=2):
    return groupes_vers_communautes(H, nx.connected_components(H), min_noeuds)
