"""Integration de LSFALO (external/lsfalo, non modifie)."""

import os

from conftest import DONNEES
from ricci_ls.communaute import Communaute
from ricci_ls.linkstream import LinkStream
from ricci_ls.lsfalo import _module, cliques_temporelles_maximales, lsfalo, vers_format_lsfalo
from ricci_ls.metriques import f1_ls, nmi_ls

NUM = {"a": 1, "b": 2, "c": 3, "d": 4, "e": 5, "f": 6}


def exemple_groupes_numerote():
    L = LinkStream().charger(os.path.join(DONNEES, "exemple_groupes.txt"))
    L2 = LinkStream(0, 10)
    for d, f, u, v in L.E:
        L2.ajouter_lien(NUM[u], NUM[v], d, f)
    return L2


def test_cliques_maximales_exemple_groupes():
    cliques = {(d, f, tuple(C)) for d, f, C in cliques_temporelles_maximales(exemple_groupes_numerote())}
    assert cliques == {(0, 4, (1, 2, 3)), (0, 10, (4, 5, 6)), (6, 10, (3, 4, 5, 6))}


def test_lsfalo_retrouve_le_changement_de_groupe():
    r = lsfalo(exemple_groupes_numerote())
    comms = r["communautes"]
    assert len(comms) == 2
    de_c = sorted(I for C in comms for I in C.membres.get(3, []))
    assert de_c == [(0.0, 4.0), (6.0, 10.0)]


def test_nos_metriques_egalent_celles_de_lsfalo():
    m_f1, m_nmi = _module("metrics_f1"), _module("metrics_nmi")

    def comm(id_, **m):
        C = Communaute(id_)
        for u, I in m.items():
            C.ajouter_membre(int(u[1:]), *I)
        return C

    R = [comm(1, n1=(0, 10), n2=(0, 10), n3=(0, 4)), comm(2, n3=(6, 10), n4=(0, 10), n5=(2, 9))]
    D = [comm(1, n1=(0, 8), n2=(1, 10)), comm(2, n3=(0, 10), n4=(0, 10)), comm(3, n5=(0, 3), n1=(0, 3))]
    a, b = vers_format_lsfalo(R), vers_format_lsfalo(D)
    assert abs(f1_ls(D, R) - m_f1.tilde_f1_ls(a, b)) < 1e-12
    assert abs(nmi_ls(D, R) - m_nmi.nmi_max_temporal_LSNMI(a, b)[0]) < 1e-12
