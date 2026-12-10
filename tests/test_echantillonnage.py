"""Passage link stream a durees -> instantane (LinkStream.echantillonner)."""

import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))

from ricci_ls.linkstream import LinkStream  # noqa: E402


def test_longue_duree_devient_plusieurs_contacts():
    # Alice-Bob de 10 a 12,5 avec un pas de 1 : contacts a 10, 11 et 12
    L = LinkStream(0, 24)
    L.ajouter_lien("alice", "bob", 10, 12.5)
    I = L.echantillonner(1)
    assert I.est_instantane()
    assert sorted(d for d, f, u, v in I.E) == [10, 11, 12]


def test_duree_courte_et_lien_instantane():
    L = LinkStream(0, 10)
    L.ajouter_lien("a", "b", 2, 2.3)      # plus court qu'un pas : un seul contact, au debut
    L.ajouter_lien("a", "c", 5)           # deja instantane : garde tel quel
    I = L.echantillonner(1)
    assert sorted((d, v) for d, f, u, v in I.E) == [(2, "b"), (5, "c")]


def test_pas_de_doublon():
    # deux intervalles qui se chevauchent pour la meme paire : chaque instant une seule fois
    L = LinkStream(0, 10)
    L.ajouter_lien("a", "b", 0, 3)
    L.ajouter_lien("b", "a", 2, 4)
    assert sorted(d for d, f, u, v in L.echantillonner(1).E) == [0, 1, 2, 3]


def test_aller_retour_avec_delta_transformation():
    # contacts sur une grille de pas 1, Delta = 1 : l'aller-retour redonne les contacts
    L = LinkStream(0, 20)
    for u, v, t in [("a", "b", 0), ("a", "b", 1), ("b", "c", 5), ("a", "c", 9)]:
        L.ajouter_lien(u, v, t)
    retour = L.delta_transformation(1).echantillonner(1)
    assert sorted((d, u, v) for d, f, u, v in retour.E) == sorted((d, u, v) for d, f, u, v in L.E)


def test_pas_invalide():
    with pytest.raises(ValueError):
        LinkStream(0, 1).echantillonner(0)


def test_forme_convexe_de_la_distance_piste_a():
    # d = lam*cS + (1-lam)|dt| (forme de l'encadrant) est cS + lam'|dt| a un facteur
    # d'echelle pres, lam' = (1-lam)/lam : meme resultat quand la mesure est uniforme (p = 0)
    from ricci_ls.mosaic import generer_mosaic
    from ricci_ls.pipeline import piste_a
    L, _, _, _ = generer_mosaic(seed=0, nodes=30, t_end=20.0)
    lp = 1 / 3
    sig = lambda r: sorted(sorted((u, tuple(map(tuple, I))) for u, I in C.membres.items())  # noqa: E731
                           for C in r["communautes"])
    a = piste_a(L, representation="cases", resolution=2.0, lam=lp, p=0, iterations=3)
    b = piste_a(L, representation="cases", resolution=2.0, lam_convexe=1 / (1 + lp), p=0, iterations=3)
    assert sig(a) == sig(b)
    with pytest.raises(ValueError):
        piste_a(L, representation="cases", resolution=2.0, lam_convexe=1.5, iterations=1)


def test_forme_normalisee_piste_a():
    # d = lam*cS + (1-lam)|dt|/|T| : longueurs dans [0, 1], independantes de l'unite de temps
    from ricci_ls.mosaic import generer_mosaic
    from ricci_ls.pipeline import piste_a
    L, _, _, _ = generer_mosaic(seed=1, nodes=30, t_end=20.0)
    r = piste_a(L, representation="cases", resolution=2.0, lam_normalise=0.5, p=2, iterations=0)
    G = r["graphe"]
    inter = [d["weight"] for x, y, d in G.edges(data=True) if d["type"] == "interaction"]
    pers = [d["weight"] for x, y, d in G.edges(data=True) if d["type"] == "persistance"]
    assert set(inter) == {0.5}
    assert all(0 < w <= 0.5 for w in pers)
    # meme link stream avec des temps multiplies par 1000 : memes communautes
    L2 = LinkStream(L.T[0] * 1000, L.T[1] * 1000)
    for d, f, u, v in L.E:
        L2.ajouter_lien(u, v, d * 1000)
    sig = lambda r: sorted(sorted(C.membres) for C in r["communautes"])  # noqa: E731
    a = piste_a(L, representation="cases", resolution=2.0, lam_normalise=0.5, p=2, iterations=3)
    b = piste_a(L2, representation="cases", resolution=2000.0, lam_normalise=0.5, p=2, iterations=3)
    assert sig(a) == sig(b)
    with pytest.raises(ValueError):
        piste_a(L, representation="cases", resolution=2.0, lam_normalise=1.0, iterations=1)
