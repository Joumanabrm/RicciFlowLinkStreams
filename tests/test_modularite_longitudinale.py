"""Conversion de nos communautes en noeuds temporels pour la modularite longitudinale
(la bibliotheque dcd-lago n'est pas necessaire pour ces tests)."""

import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))

from ricci_ls.communaute import Communaute  # noqa: E402
from ricci_ls.linkstream import LinkStream  # noqa: E402
from ricci_ls.modularite_longitudinale import (liens_entiers, modularite_longitudinale,  # noqa: E402
                                               noeuds_temporels)


def test_instants_communs_aux_liens_et_aux_communautes():
    L = LinkStream(0, 100)
    for u, v, t in [("a", "b", 20), ("b", "c", 40), ("a", "c", 60)]:
        L.ajouter_lien(u, v, t)
    liens = liens_entiers(L, 20.0)
    assert [t for _, _, t in liens] == [1, 2, 3]
    C = Communaute(0)
    C.ajouter_membre("a", 20, 60)          # [20, 60) -> instants 1 et 2
    C.ajouter_membre("c", 40, 40)          # ponctuel -> instant 2
    m = noeuds_temporels([C], 20.0, 0.0, 1, 3)
    assert m[0] == {("a", 1), ("a", 2), ("c", 2)}


def test_mauvaise_origine_detectee():
    # cas du bug HSD12 / HSD13 : origine absolue alors que le link stream commence a 0
    pytest.importorskip("lago")
    L = LinkStream(0, 100)
    L.ajouter_lien("a", "b", 20)
    L.ajouter_lien("b", "c", 40)
    C = Communaute(0)
    C.ajouter_membre("a", 0, 100)
    C.ajouter_membre("b", 0, 100)
    with pytest.raises(ValueError):
        modularite_longitudinale(L, [C], 20.0, origine=1353283200)
