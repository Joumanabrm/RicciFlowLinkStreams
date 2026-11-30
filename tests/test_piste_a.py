"""Tests repris du depot Link_Stream_Community (memes exemples, memes attentes),
plus les nouvelles representations et les proprietes de l'objectif 5."""

import os

import networkx as nx
import pytest

from conftest import DONNEES
from ricci_ls.chirurgie import couper, seuil_ecart_type, vers_communautes
from ricci_ls.courbure import calculer_courbures, calculer_courbures_reference
from ricci_ls.flot import flot_ricci
from ricci_ls.graphe_evenementiel import construire_graphe_evenementiel
from ricci_ls.linkstream import LinkStream


def charger(nom):
    return LinkStream().charger(os.path.join(DONNEES, nom))


def communautes_de(L, lam=1.0, **options):
    """Reglages du depot d'origine : 100 iterations, regle 3 sigma."""
    G = construire_graphe_evenementiel(L, lam=lam, **options)
    flot_ricci(G, iterations=100)
    H, coupees = couper(G, seuil_ecart_type(G))
    return coupees, vers_communautes(H)


def groupe_de(communautes, u, t):
    for C in communautes:
        if C.contient(u, t):
            return C.id
    return None


# ------------------------------------------------------------------ link stream

def test_lecture():
    L = charger("linkstream.txt")
    assert L.T == (1.0, 8.0)
    assert len(L.E) == 4
    assert L.V == {"a", "b", "c"}
    assert L.voisins("a", 2) == {"b", "c"}
    assert L.degre("a", 2) == 2


def test_instants_actifs_identiques_a_la_boucle_d_origine():
    L = charger("exemple_chirurgie.txt")
    ev = L.instants_evenements()
    for u in L.V:
        assert L.instants_actifs(u, ev) == [t for t in ev if L.degre(u, t) > 0]


def test_delta_transformation():
    L = LinkStream.depuis_liste([("a", "b", 1.0), ("b", "c", 9.5)], 0, 10)
    LD = L.delta_transformation(1.0)
    assert sorted(LD.E) == [(1.0, 2.0, "a", "b"), (9.5, 10, "b", "c")]


# ------------------------------------------------------------------ graphe evenementiel

def test_graphe_instants_comme_avant():
    G = construire_graphe_evenementiel(charger("linkstream.txt"))
    assert G.number_of_nodes() == 18
    assert G.number_of_edges() == 26
    assert G[("a", 1.0)][("b", 1.0)]["weight"] == 1.0
    assert G[("a", 5.0)][("a", 8.0)]["weight"] == 3.0
    G2 = construire_graphe_evenementiel(charger("linkstream.txt"), lam=2.0)
    assert G2[("a", 5.0)][("a", 8.0)]["weight"] == 6.0


def test_graphe_segments_exemple_groupes():
    G = construire_graphe_evenementiel(charger("exemple_groupes.txt"), representation="segments")
    # c : un etat avec a, b sur [0, 4), un etat avec d, e, f sur [6, 10)
    assert G.nodes[("c", 0.0)]["intervalle"] == (0.0, 4.0)
    assert G.nodes[("c", 6.0)]["intervalle"] == (6.0, 10.0)
    assert G.has_edge(("c", 0.0), ("a", 0.0))
    assert G.has_edge(("c", 6.0), ("d", 6.0))
    assert not G.has_edge(("c", 6.0), ("a", 4.0))
    assert G.number_of_nodes() == 12


def test_graphe_cases():
    L = LinkStream.depuis_liste([("a", "b", 0.2), ("a", "b", 0.7), ("b", "c", 1.5), ("a", "c", 3.1)], 0, 4)
    G = construire_graphe_evenementiel(L, resolution=1.0, lam=1.0)
    assert set(G.nodes) == {("a", 0.0), ("b", 0.0), ("b", 1.0), ("c", 1.0), ("a", 3.0), ("c", 3.0)}
    assert G[("a", 0.0)][("b", 0.0)]["nb"] == 2
    assert G[("a", 0.0)][("a", 3.0)]["weight"] == 3.0
    assert G.nodes[("c", 3.0)]["intervalle"] == (3.0, 4.0)


def test_reduction_au_cas_statique():
    # tous les liens actifs pendant toute la periode : un seul etat par noeud,
    # et le graphe evenementiel est exactement le graphe statique
    statique = nx.karate_club_graph()
    L = LinkStream(0, 10)
    for u, v in statique.edges():
        L.ajouter_lien(u, v, 0, 10)
    G = construire_graphe_evenementiel(L, representation="segments")
    assert G.number_of_nodes() == statique.number_of_nodes()
    assert nx.is_isomorphic(G, statique)
    # et donc meme courbure qu'en statique
    calculer_courbures(G)
    S = statique.copy()
    nx.set_edge_attributes(S, 1.0, "weight")
    calculer_courbures(S)
    for u, v in statique.edges():
        assert abs(G[(u, 0)][(v, 0)]["courbure"] - S[u][v]["courbure"]) < 1e-9


# ------------------------------------------------------------------ courbure

def test_courbure_deux_triangles():
    G = nx.Graph()
    G.add_edges_from([(1, 2), (2, 3), (1, 3), (4, 5), (5, 6), (4, 6), (3, 4)], weight=1)
    calculer_courbures(G)
    assert G[3][4]["courbure"] < 0
    assert G[1][2]["courbure"] > 0 and G[5][6]["courbure"] > 0


def test_courbure_a_la_main():
    G = construire_graphe_evenementiel(charger("linkstream.txt"))
    calculer_courbures(G)
    assert round(G[("a", 1.0)][("b", 1.0)]["courbure"], 3) == 0.5


@pytest.mark.parametrize("p", [0, 2])
def test_courbure_locale_egale_courbure_toutes_paires(p):
    # la version rapide (Dijkstra local) donne exactement la version d'origine,
    # y compris apres quelques iterations (poids heterogenes)
    for nom in ["exemple_groupes.txt", "exemple_chirurgie.txt"]:
        G = construire_graphe_evenementiel(charger(nom))
        flot_ricci(G, iterations=3, p=p)
        A, B = G.copy(), G.copy()
        calculer_courbures(A, p=p)
        calculer_courbures_reference(B, p=p)
        for x, y in G.edges():
            assert abs(A[x][y]["courbure"] - B[x][y]["courbure"]) < 1e-7


# ------------------------------------------------------------------ flot

def test_flot_conserve_la_somme_des_poids():
    G = construire_graphe_evenementiel(charger("exemple_groupes.txt"))
    avant = G.size(weight="weight")
    flot_ricci(G, iterations=100)
    assert round(avant, 3) == round(G.size(weight="weight"), 3)


def test_flot_arete_la_plus_longue():
    G = construire_graphe_evenementiel(charger("exemple_groupes.txt"))
    flot_ricci(G, iterations=100)
    x, y, d = max(G.edges(data=True), key=lambda e: e[2]["weight"])
    assert {x, y} == {("c", 4.0), ("c", 6.0)}


# ------------------------------------------------------------------ methode complete

def test_exemple_groupes():
    coupees, communautes = communautes_de(charger("exemple_groupes.txt"))
    assert len(communautes) == 2
    assert groupe_de(communautes, "c", 2) == groupe_de(communautes, "a", 2)
    assert groupe_de(communautes, "c", 8) == groupe_de(communautes, "d", 8)
    assert groupe_de(communautes, "a", 2) != groupe_de(communautes, "d", 2)


def test_exemple_chirurgie():
    coupees, communautes = communautes_de(charger("exemple_chirurgie.txt"))
    assert (("b", 5.0), ("d", 5.0)) in coupees or (("d", 5.0), ("b", 5.0)) in coupees
    assert len(communautes) == 2
    g1, g2 = groupe_de(communautes, "a", 1), groupe_de(communautes, "d", 4)
    assert g1 != g2
    assert groupe_de(communautes, "b", 5) == g1
    assert groupe_de(communautes, "c", 3) == g1
    assert groupe_de(communautes, "c", 10) == g2
    assert groupe_de(communautes, "g", 14) == g1


def test_exemple_groupes_en_segments():
    coupees, communautes = communautes_de(charger("exemple_groupes.txt"), representation="segments")
    assert groupe_de(communautes, "c", 2) == groupe_de(communautes, "a", 2)
    assert groupe_de(communautes, "c", 8) == groupe_de(communautes, "d", 8)
    assert groupe_de(communautes, "a", 2) != groupe_de(communautes, "d", 2)


# ------------------------------------------------------------------ objectif 5

def test_translation_du_temps():
    L = charger("exemple_groupes.txt").transformer_temps(decalage=100)
    _, communautes = communautes_de(L)
    assert len(communautes) == 2
    assert groupe_de(communautes, "c", 102) == groupe_de(communautes, "a", 102)
    assert groupe_de(communautes, "c", 108) == groupe_de(communautes, "d", 108)


def test_changement_d_echelle():
    # temps x 2 et lambda / 2 : memes poids, donc memes communautes
    L = charger("exemple_groupes.txt").transformer_temps(facteur=2)
    _, communautes = communautes_de(L, lam=0.5)
    assert len(communautes) == 2
    assert groupe_de(communautes, "c", 4) == groupe_de(communautes, "a", 4)
    assert groupe_de(communautes, "c", 16) == groupe_de(communautes, "d", 16)


def test_ordre_temporel_respecte():
    # aucune arete ne relie deux etats de noeuds differents a des instants differents
    # en representation "instants" et "cases"
    L = charger("exemple_chirurgie.txt")
    for opts in [{}, {"resolution": 2.0}]:
        G = construire_graphe_evenementiel(L, **opts)
        for (u, t), (v, s), d in G.edges(data=True):
            if d["type"] == "interaction":
                assert t == s and u != v
            else:
                assert u == v and t != s


def test_courbure_parallele_identique():
    # le calcul en parallele donne les memes courbures que le calcul sequentiel
    from ricci_ls.mosaic import generer_mosaic
    L, _, _, _ = generer_mosaic(seed=0, nodes=30, t_end=30.0, communities=3)
    G = construire_graphe_evenementiel(L, resolution=3.0, lam=1 / 3)
    assert G.number_of_edges() >= 200
    A, B = G.copy(), G.copy()
    calculer_courbures(A, p=2)
    calculer_courbures(B, p=2, processus=2)
    for x, y in G.edges():
        assert abs(A[x][y]["courbure"] - B[x][y]["courbure"]) < 1e-6
