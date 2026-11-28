"""Courbure d'Ollivier-Ricci : kappa(x, y) = 1 - W1(mu_x, mu_y) / d(x, y).

Mesure locale (Ni et al. 2019) : x garde alpha, le reste est reparti entre ses
voisins proportionnellement a exp(-w^p) (p = 0 : repartition uniforme).

Difference avec Courbure.py d'origine : on ne calcule plus toutes les distances
entre toutes les paires de sommets (memoire et temps en O(n^2), impossible sur
Mosaic).  Pour une arete x -- y, le transport ne fait intervenir que des
paires (a, b) avec a voisin de x et b voisin de y, et
    d(a, b) <= w(a, x) + w(x, y) + w(y, b).
Un Dijkstra local borne par cette quantite donne donc exactement les memes
distances.  `calculer_courbures_reference` garde l'ancienne version pour les
tests d'equivalence.
"""

import math

import networkx as nx
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

try:                     # POT, si installe, est plus rapide que linprog
    import ot as _ot
except ImportError:      # pragma: no cover
    _ot = None


def mesure(G, x, alpha=0.5, p=0):
    voisins = list(G.neighbors(x))
    if not voisins:
        return {x: 1.0}
    # exp(-w^p) normalise ; on retire le minimum pour eviter le sous-depassement
    # (exp(-30^2) vaut 0 en flottant) sans changer la mesure obtenue
    expo = {v: G[x][v]["weight"] ** p for v in voisins}
    ref = min(expo.values())
    importance = {v: math.exp(-(e - ref)) for v, e in expo.items()}
    total = sum(importance.values())
    m = {x: alpha}
    for v in voisins:
        m[v] = m.get(v, 0.0) + (1 - alpha) * importance[v] / total
    return m


def wasserstein(mu, nu, couts):
    """W1 entre deux mesures discretes ; couts[i][j] = d(source i, cible j)."""
    a = np.fromiter(mu, dtype=float)
    b = np.fromiter(nu, dtype=float)
    M = np.asarray(couts, dtype=float)
    if _ot is not None:
        return float(_ot.emd2(a, b, M))
    # masses negligeables retirees, puis les deux mesures ramenees exactement a 1 :
    # sinon HiGHS peut declarer infaisable un probleme dont les sommes different de 1e-16
    gardes_a, gardes_b = a > 1e-12, b > 1e-12
    a, b, M = a[gardes_a], b[gardes_b], M[np.ix_(gardes_a, gardes_b)]
    a, b = a / a.sum(), b / b.sum()
    n, m = M.shape
    # la derniere contrainte de colonne est redondante (somme des masses = 1) : on la retire
    lignes = np.concatenate([np.repeat(np.arange(n), m), n + np.tile(np.arange(m), n)])
    colonnes = np.concatenate([np.arange(n * m), np.arange(n * m)])
    garder = lignes < n + m - 1
    A = coo_matrix((np.ones(garder.sum()), (lignes[garder], colonnes[garder])),
                   shape=(n + m - 1, n * m))
    c, b_eq = M.ravel(), np.concatenate([a, b[:-1]])
    res = linprog(c, A_eq=A, b_eq=b_eq, bounds=(0, None), method="highs")
    if res.status != 0:
        # le presolve de HiGHS declare parfois infaisable un transport avec des
        # masses de l'ordre de 1e-8 (observe avec p = 2) : on relance sans presolve
        res = linprog(c, A_eq=A, b_eq=b_eq, bounds=(0, None), method="highs",
                      options={"presolve": False})
    if res.status != 0:
        raise RuntimeError(f"Transport optimal non resolu : {res.message}")
    return float(res.fun)


class _Distances:
    """Cache de Dijkstra locaux pour une iteration du flot."""

    def __init__(self, G):
        self.G = G
        self.cache = {}

    def depuis(self, a, rayon):
        deja = self.cache.get(a)
        if deja is not None and deja[0] >= rayon:
            return deja[1]
        d = nx.single_source_dijkstra_path_length(self.G, a, cutoff=rayon, weight="weight")
        self.cache[a] = (rayon, d)
        return d


def courbure_arete(G, x, y, alpha=0.5, p=0, distances=None):
    if distances is None:
        distances = _Distances(G)
    mu = mesure(G, x, alpha, p)
    nu = mesure(G, y, alpha, p)
    wx = max(G[x][v]["weight"] for v in G.neighbors(x))
    wy = max(G[y][v]["weight"] for v in G.neighbors(y))
    rayon = wx + G[x][y]["weight"] + wy

    sources, cibles = list(mu), list(nu)
    couts = []
    for a in sources:
        da = distances.depuis(a, rayon)
        couts.append([da.get(b, rayon) for b in cibles])
    d_xy = distances.depuis(x, rayon)[y]
    W = wasserstein([mu[a] for a in sources], [nu[b] for b in cibles], couts)
    return 1 - W / d_xy, d_xy


def calculer_courbures(G, alpha=0.5, p=0):
    """Range la courbure dans G[x][y]["courbure"] et d(x, y) dans "distance"."""
    distances = _Distances(G)
    for x, y in G.edges():
        k, d = courbure_arete(G, x, y, alpha, p, distances)
        G[x][y]["courbure"] = k
        G[x][y]["distance"] = d


def calculer_courbures_reference(G, alpha=0.5, p=0):
    """Version d'origine (toutes les paires) : a n'utiliser que sur de petits graphes."""
    dist = dict(nx.all_pairs_dijkstra_path_length(G, weight="weight"))
    for x, y in G.edges():
        mu, nu = mesure(G, x, alpha, p), mesure(G, y, alpha, p)
        couts = [[dist[a][b] for b in nu] for a in mu]
        W = wasserstein(list(mu.values()), list(nu.values()), couts)
        G[x][y]["courbure"] = 1 - W / dist[x][y]
        G[x][y]["distance"] = dist[x][y]


def afficher_courbures(G):
    for x, y, d in sorted(G.edges(data=True), key=lambda e: e[2]["courbure"]):
        print(d.get("type", ""), x, y, "courbure =", round(d["courbure"], 3))
