"""Baselines du protocole (sujet, point 6) :

1. graphe agrege   : flot de Ricci sur un seul graphe de personnes pour toute la periode ;
2. snapshots       : flot de Ricci sur chaque fenetre reguliere, independamment ;
3. louvain_evenementiel : Louvain (modularite) sur le meme graphe evenementiel
   que la Piste A, sans flot de Ricci.  Ce n'est pas une methode propre aux link
   streams (LSFALO / LSCPM restent a ajouter), mais c'est le controle direct
   de la question « le flot de Ricci apporte-t-il quelque chose ? ».

Toutes renvoient une liste de Communaute, comme la Piste A.
"""

import networkx as nx

from .chirurgie import choisir_seuil, couper, groupes_vers_communautes
from .communaute import Communaute
from .flot import flot_ricci
from .graphe_evenementiel import construire_graphe_evenementiel


def graphe_agrege(L, debut, fin, ponderer=False):
    """Personnes reliees si elles ont interagi entre debut et fin.

    ponderer=True : poids = 1 / nombre d'interactions (une paire tres active est
    « proche ») ; par defaut poids 1, comme dans le depot d'origine.
    """
    G = nx.Graph()
    compte = {}
    for d, f, u, v in L.E:
        if d <= fin and f >= debut:
            cle = frozenset((u, v))
            compte[cle] = compte.get(cle, 0) + 1
    for cle, n in compte.items():
        u, v = tuple(cle)
        G.add_edge(u, v, weight=(1.0 / n) if ponderer else 1.0, nb=n)
    return G


def groupes_par_ricci(G, iterations=20, regle="modularite", alpha=0.5, pas=1.0, p=0, processus=1):
    if G.number_of_edges() == 0:
        return []
    flot_ricci(G, iterations=iterations, alpha=alpha, pas=pas, p=p, processus=processus)
    H, _ = couper(G, choisir_seuil(G, regle))
    return [m for m in nx.connected_components(H) if len(m) >= 2]


def _activite(L, u, debut, fin):
    instants = []
    for d, f, v in L.liens_du_noeud(u):
        if d <= fin and f >= debut:
            instants += [max(d, debut), min(f, fin)]
    return min(instants), max(instants)


def baseline_agrege(L, **options):
    debut, fin = L.T
    communautes = []
    for groupe in groupes_par_ricci(graphe_agrege(L, debut, fin), **options):
        C = Communaute(len(communautes) + 1)
        for u in groupe:
            C.ajouter_membre(u, *_activite(L, u, debut, fin))
        communautes.append(C)
    return communautes


def baseline_snapshots(L, largeur, fenetre_entiere=True, **options):
    """fenetre_entiere=True : un membre l'est pendant toute la fenetre
    (lecture classique des snapshots) ; False : de sa 1re a sa derniere
    interaction dans la fenetre (comportement du depot d'origine)."""
    debut, fin = L.T
    communautes = []
    t = debut
    while t < fin:
        t_fin = min(t + largeur, fin)
        for groupe in groupes_par_ricci(graphe_agrege(L, t, t_fin), **options):
            C = Communaute(len(communautes) + 1)
            for u in groupe:
                I = (t, t_fin) if fenetre_entiere else _activite(L, u, t, t_fin)
                C.ajouter_membre(u, *I)
            communautes.append(C)
        t += largeur
    return communautes


def louvain_evenementiel(L, lam=1.0, resolution=None, representation=None, seed=0, min_noeuds=2):
    G = construire_graphe_evenementiel(L, lam=lam, resolution=resolution,
                                       representation=representation)
    # Louvain maximise la modularite avec des poids de similarite :
    # on convertit les longueurs en similarites 1 / w.
    for _, _, d in G.edges(data=True):
        d["similarite"] = 1.0 / d["weight"]
    groupes = nx.community.louvain_communities(G, weight="similarite", seed=seed)
    # deux etats successifs d'un noeud ne sont relies que s'ils sont dans le meme groupe
    H = G.copy()
    ou = {x: i for i, g in enumerate(groupes) for x in g}
    H.remove_edges_from([(x, y) for x, y in G.edges() if ou[x] != ou[y]])
    return groupes_vers_communautes(H, groupes, min_noeuds=min_noeuds)
