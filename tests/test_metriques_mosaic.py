"""Metriques (depot d'origine + article de M. Waffo Kemgne) et adaptateur Mosaic."""

import networkx as nx
import pytest

from ricci_ls.communaute import Communaute
from ricci_ls.linkstream import LinkStream
from ricci_ls.metriques import (
    a_chevauchement, ari_temporel, duree_intervalles, evaluer, f1_ls, f1_temporel,
    fusionner_intervalles, intersection_intervalles, modularite_ls_cm, nmi_ls,
    nmi_temporelle, similarite_communautes,
)
from ricci_ls.mosaic import generer_mosaic, proportion_liens_internes


def comm(id_, **membres):
    C = Communaute(id_)
    for u, I in membres.items():
        C.ajouter_membre(u, *I)
    return C


# ------------------------------------------------------------------ intervalles (origine)

def test_intervalles():
    assert fusionner_intervalles([(1, 3), (2, 5), (7, 9)]) == [(1, 5), (7, 9)]
    assert duree_intervalles([(1, 5), (7, 9)]) == 6
    assert intersection_intervalles([(1, 5)], [(3, 7)]) == 2


def test_similarite():
    assert similarite_communautes(comm(1, a=(1, 5), b=(2, 6)), comm(2, a=(1, 5), b=(2, 6))) == 1.0
    assert abs(similarite_communautes(comm(1, a=(1, 5)), comm(2, a=(3, 7))) - 1 / 3) < 1e-9


def test_f1_temporel_origine():
    r = f1_temporel([comm(1, a=(1, 5))], [comm(2, a=(2, 6))])
    assert abs(r["f1"] - 0.75) < 1e-9
    assert f1_temporel([], [])["f1"] == 1.0


def test_ari_nmi_partition():
    D = [comm(1, a=(1, 5), b=(1, 5)), comm(2, c=(1, 5), d=(1, 5))]
    R = [comm(10, a=(1, 5), b=(1, 5)), comm(20, c=(1, 5), d=(1, 5))]
    assert ari_temporel(D, R) == 1.0
    assert nmi_temporelle(D, R) == 1.0
    with pytest.raises(ValueError):
        ari_temporel([comm(1, a=(1, 5)), comm(2, a=(2, 6))], [])


# ------------------------------------------------------------------ metriques de l'article

def test_f1_ls_et_nmi_ls_identiques():
    R = [comm(1, a=(0, 4), b=(0, 4)), comm(2, b=(2, 8), c=(2, 8))]   # chevauchement
    assert a_chevauchement(R)
    assert f1_ls(R, R) == 1.0
    assert abs(nmi_ls(R, R) - 1.0) < 1e-12


def test_f1_ls_tolere_la_fragmentation():
    R = [comm(1, a=(0, 10), b=(0, 10))]
    D = [comm(1, a=(0, 5), b=(0, 5)), comm(2, a=(5, 10), b=(5, 10))]
    # 1-1 : un seul morceau est apparie (F1 = 1/2) ; F~1 : chaque morceau vaut 2/3
    assert abs(f1_temporel(D, R)["f1"] - 0.5) < 1e-9
    assert abs(f1_ls(D, R) - 2 / 3) < 1e-9


def test_nmi_ls_baisse_quand_on_se_trompe():
    R = [comm(1, a=(0, 10), b=(0, 10)), comm(2, c=(0, 10), d=(0, 10))]
    bon = nmi_ls(R, R)
    moyen = nmi_ls([comm(1, a=(0, 10), b=(0, 10), c=(0, 5)), comm(2, c=(5, 10), d=(0, 10))], R)
    mauvais = nmi_ls([comm(1, a=(0, 10), c=(0, 10)), comm(2, b=(0, 10), d=(0, 10))], R)
    assert bon > moyen > mauvais


def test_modularite_cm_se_reduit_a_newman_girvan():
    # article, section 5.1 : liens actifs sur tout T -> modularite statique.
    # La somme de l'article porte sur u != v : il manque les termes diagonaux
    # -k_u^2 / (2m)^2 de Newman-Girvan.  On verifie l'egalite a ce terme pres.
    G = nx.karate_club_graph()
    parts = nx.community.louvain_communities(G, seed=1)
    L = LinkStream(0, 10)
    for u, v in G.edges():
        L.ajouter_lien(u, v, 0, 10)
    comms = []
    for i, p in enumerate(parts):
        C = Communaute(i)
        for u in p:
            C.ajouter_membre(u, 0, 10)
        comms.append(C)
    m = G.number_of_edges()
    diagonale = sum(k * k for _, k in G.degree()) / (2 * m) ** 2
    q_ng = nx.community.modularity(G, parts, weight=None)
    assert abs(modularite_ls_cm(L, comms) - (q_ng + diagonale)) < 1e-9


# ------------------------------------------------------------------ Mosaic

def test_mosaic_reproductible_et_sans_boucle():
    L1, V1, _, i1 = generer_mosaic(seed=3, on_frac=0.2, ot_frac=0.2)
    L2, V2, _, i2 = generer_mosaic(seed=3, on_frac=0.2, ot_frac=0.2)
    assert L1.E == L2.E
    assert all(u != v for d, f, u, v in L1.E)
    assert i1["nb_communautes_non_vides"] == len(V1) > 0
    assert L1.est_instantane()


def test_mosaic_verite_terrain():
    L, V, M, infos = generer_mosaic(seed=0)
    for C in V:
        c = M.communities[C.id]
        assert set(C.membres) == set(c.nodes)
        assert all(I == [c.t_interval] for I in C.membres.values())
    assert proportion_liens_internes(L, V) > 0.8


def test_evaluer_mosaic_verite_parfaite():
    L, V, _, _ = generer_mosaic(seed=1, ot_frac=0.2, on_frac=0.2)
    r = evaluer(V, V, L.delta_transformation(1.0))
    assert abs(r["f1_ls"] - 1.0) < 1e-12 and abs(r["nmi_ls"] - 1.0) < 1e-12
    assert r["q_cm"] == r["q_cm"]   # pas nan


# ------------------------------------------------------------------ SocioPatterns

def test_reproduction_hsd11():
    """Les fichiers bruts SocioPatterns redonnent exactement le link stream et la
    verite terrain preparees par M. Waffo Kemgne pour HSD11 (Delta = 600 s)."""
    import os
    from conftest import RACINE
    from ricci_ls.sociopatterns import charger_liens, charger_verite, construire_jeu
    brut = os.path.join(RACINE, "donnees", "sociopatterns")
    if not os.path.exists(os.path.join(brut, "highschool_2011.csv")):
        pytest.skip("donnees brutes SocioPatterns absentes (voir donnees/sociopatterns/LISEZMOI.md)")
    ex = os.path.join(RACINE, "external", "lsfalo", "data", "examples", "HSD11_delta_600")
    L_m = charger_liens(os.path.join(ex, "HSD11_Delta_600_interval_increasing_without_loop_normalized.edges"))
    V_m = charger_verite(os.path.join(ex, "HSD11_Delta_600_GT_interval_communities.txt"))
    L, V, infos = construire_jeu("HSD11", brut, delta=600)
    norm = lambda E: sorted((d, f, min(u, v), max(u, v)) for d, f, u, v in E)
    assert norm(L.E) == norm(L_m.E)
    cle = lambda C: tuple(sorted((u, tuple(fusionner_intervalles(I))) for u, I in C.membres.items()))
    assert sorted(map(cle, V)) == sorted(map(cle, V_m))
