"""Accelerations du transport optimal : memes courbures que le calcul de base."""
import os
import sys

import networkx as nx
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ricci_ls.courbure import Transport, _transport_ferme, wasserstein  # noqa: E402
from ricci_ls.flot import flot_ricci  # noqa: E402


def test_forme_fermee_egale_solveur():
    rng = np.random.default_rng(0)
    for n, m in [(1, 4), (4, 1), (2, 5), (5, 2), (2, 2)]:
        for _ in range(20):
            a = rng.random(n); a /= a.sum()
            b = rng.random(m); b /= b.sum()
            M = rng.random((n, m)) * 3
            assert abs(_transport_ferme(a, b, M) - wasserstein(a, b, M)) < 1e-9


def test_depart_a_chaud_exact():
    rng = np.random.default_rng(1)
    t = Transport(["chaud"])
    a = rng.random(4); a /= a.sum()
    b = rng.random(5); b /= b.sum()
    M = rng.random((4, 5))
    for _ in range(30):                      # petites perturbations successives
        M = M * (1 + 0.02 * rng.standard_normal(M.shape))
        a2 = a * (1 + 0.02 * rng.random(4)); a2 /= a2.sum()
        W = t.w1("e", (0, 1, 2, 3), (0, 1, 2, 3, 4), a2, b, M)
        assert abs(W - wasserstein(a2, b, M)) < 1e-9
    assert t.compte["chaud"] > 0


def _graphe():
    G = nx.connected_watts_strogatz_graph(40, 4, 0.2, seed=3)
    for x, y in G.edges():
        G[x][y]["weight"] = 1.0
    return G


def test_flot_identique_avec_options_exactes():
    ref = _graphe()
    flot_ricci(ref, iterations=5, p=2)
    for opts in (["ferme"], ["chaud"], ["distances"], ["ferme", "chaud", "distances"]):
        G = _graphe()
        flot_ricci(G, iterations=5, p=2, optim=opts)
        ecart = max(abs(G[x][y]["weight"] - ref[x][y]["weight"]) for x, y in ref.edges())
        assert ecart < 1e-6, (opts, ecart)
