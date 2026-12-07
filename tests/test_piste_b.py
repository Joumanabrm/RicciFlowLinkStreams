"""Piste B : mesure temporelle, proprietes de l'objectif 5 du sujet."""

import os

import networkx as nx

from conftest import DONNEES
from ricci_ls.courbure import calculer_courbures
from ricci_ls.graphe_evenementiel import construire_graphe_evenementiel
from ricci_ls.linkstream import LinkStream
from ricci_ls.piste_b import (appliquer_longueurs, calculer_courbures_b, echelles,
                              mesures_temporelles, piste_b)


def charger(nom):
    return LinkStream().charger(os.path.join(DONNEES, nom))


def groupe_de(communautes, u, t):
    for C in communautes:
        if C.contient(u, t):
            return C.id
    return None


def test_mesure_respecte_l_horizon_et_somme_a_un():
    L = charger("exemple_chirurgie.txt")
    G = construire_graphe_evenementiel(L)
    ech = echelles(G, k=2.0)
    mesures = mesures_temporelles(G, 0.5, ech["sigma"], ech["tau"], ech["tau_h"], alpha=0.5)
    for (u, t), m in mesures.items():
        assert abs(sum(m.values()) - 1) < 1e-9
        assert abs(m[(u, t)] - 0.5) < 1e-9 or len(m) == 1
        for (v, tp) in m:
            assert t <= tp <= t + ech["tau_h"]          # uniquement l'avenir proche


def test_contacts_proches_recoivent_plus_de_masse():
    # u voit v tout de suite et w plus tard : v doit recevoir plus que w
    L = LinkStream.depuis_liste([("u", "v", 0.0), ("u", "w", 4.0), ("v", "w", 8.0)], 0, 10)
    G = construire_graphe_evenementiel(L)
    mesures = mesures_temporelles(G, 0.5, 1.0, 1.0, tau_h=10.0)
    m = mesures[("u", 0.0)]
    assert m[("v", 0.0)] > m[("w", 4.0)] > 0


def test_reduction_au_cas_statique():
    # liens actifs sur tout T : un etat par noeud, mesure uniforme sur les voisins,
    # longueurs toutes egales -> meme courbure que le graphe statique
    S = nx.karate_club_graph()
    L = LinkStream(0, 10)
    for u, v in S.edges():
        L.ajouter_lien(u, v, 0, 10)
    G = construire_graphe_evenementiel(L, representation="segments")
    ech = echelles(G)
    appliquer_longueurs(G, 0.5, ech["sigma"], ech["tau"])
    mesures = mesures_temporelles(G, 0.5, ech["sigma"], ech["tau"], ech["tau_h"])
    calculer_courbures_b(G, mesures)
    R = S.copy()
    nx.set_edge_attributes(R, 1.0, "weight")
    calculer_courbures(R)          # p = 0 : alpha sur x, le reste uniforme sur les voisins
    for u, v in S.edges():
        assert abs(G[(u, 0)][(v, 0)]["courbure"] - R[u][v]["courbure"]) < 1e-7


def test_exemple_groupes():
    # L'exemple est parfaitement symetrique (a et b, d, e et f jouent le meme role) :
    # plusieurs aretes ont exactement le meme poids et deux seuils de coupe ont une
    # modularite quasi egale. Le sort de c avant son changement (avec a, ou seul)
    # depend alors du solveur de transport (POT ou HiGHS) a 1e-12 pres : il n'est
    # donc pas teste. Seuls les faits qui ne dependent pas de ces egalites le sont.
    r = piste_b(charger("exemple_groupes.txt"), iterations=30)
    C = r["communautes"]
    assert groupe_de(C, "c", 8) == groupe_de(C, "d", 8)
    assert groupe_de(C, "a", 2) != groupe_de(C, "d", 2)


def test_courbure_au_changement_de_groupe():
    # a r = 0 : la persistance de c au moment ou il change de groupe est negative,
    # celle d'un membre du groupe stable (d) reste positive
    G = construire_graphe_evenementiel(charger("exemple_groupes.txt"), lam=1.0)
    ech = echelles(G)
    appliquer_longueurs(G, 0.5, ech["sigma"], ech["tau"])
    calculer_courbures_b(G, mesures_temporelles(G, 0.5, ech["sigma"], ech["tau"], ech["tau_h"]))
    assert G[("c", 4.0)][("c", 6.0)]["courbure"] < 0
    assert G[("d", 4.0)][("d", 6.0)]["courbure"] > 0
    assert G[("c", 4.0)][("c", 6.0)]["courbure"] < G[("c", 0.0)][("c", 4.0)]["courbure"]


def test_translation_et_changement_d_echelle():
    # tau et tau_h sont calcules sur les donnees : ils suivent la translation et
    # le changement d'unite du temps, donc les communautes aussi
    L = charger("exemple_groupes.txt")
    ref = piste_b(L, iterations=30)
    for decalage, facteur in [(100.0, 1.0), (0.0, 2.0)]:
        r = piste_b(L.transformer_temps(decalage=decalage, facteur=facteur), iterations=30)
        assert len(r["communautes"]) == len(ref["communautes"])
        assert abs(r["echelles"]["tau"] - facteur * ref["echelles"]["tau"]) < 1e-9
        for C in ref["communautes"]:
            for u, I in C.membres.items():
                d, f = I[0]
                m = facteur * (d + f) / 2 + decalage
                assert groupe_de(r["communautes"], u, m) is not None


def test_coupe_auto():
    # seuil tres bas : toujours la coupe directe ; tres haut : toujours le flot
    L = charger("exemple_groupes.txt")
    direct = piste_b(L, coupe="auto", seuil_auto=-10.0)
    flot = piste_b(L, coupe="auto", seuil_auto=10.0, iterations=3)
    assert direct["choix"] == "coupe_directe" and direct["historique"] == []
    assert flot["choix"] == "flot" and len(flot["historique"]) > 0
    ref = piste_b(L, coupe="courbure")
    assert sorted(len(C.membres) for C in direct["communautes"]) == \
        sorted(len(C.membres) for C in ref["communautes"])
