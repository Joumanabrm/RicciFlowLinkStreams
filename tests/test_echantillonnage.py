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
