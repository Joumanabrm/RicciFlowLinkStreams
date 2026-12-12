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


def wasserstein(mu, nu, couts, plan=False):
    """W1 entre deux mesures discretes ; couts[i][j] = d(source i, cible j).
    plan=True : renvoie (W1, plan de transport optimal)."""
    a = np.fromiter(mu, dtype=float)
    b = np.fromiter(nu, dtype=float)
    M = np.asarray(couts, dtype=float)
    if _ot is not None:
        if plan:
            P = _ot.emd(a, b, M)
            return float((P * M).sum()), P
        return float(_ot.emd2(a, b, M))
    n0, m0 = M.shape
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
    if plan:
        P = np.zeros((n0, m0))
        P[np.ix_(gardes_a, gardes_b)] = res.x.reshape(n, m)
        return float(res.fun), P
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


SEUIL_MASSE = 1e-12


def _elaguer(m):
    """Retire les masses negligeables (< SEUIL_MASSE) et renormalise.

    Avec p > 0, un voisin tres eloigne (ex. persistance a travers une nuit, poids
    17 au lieu de 1) recoit exp(-w^p) ~ 1e-126 : sa contribution au transport est
    nulle en pratique, mais sa distance obligerait le Dijkstra borne a explorer
    presque tout le graphe.  L'ecart sur la courbure est inferieur a 1e-11.
    """
    gardes = {a: v for a, v in m.items() if v >= SEUIL_MASSE}
    total = sum(gardes.values())
    return {a: v / total for a, v in gardes.items()}


def courbure_arete(G, x, y, alpha=0.5, p=0, distances=None, transport=None, mesures=None):
    if distances is None:
        distances = _Distances(G)
    if mesures is not None:
        mu, nu = mesures[x], mesures[y]
    else:
        mu = _elaguer(mesure(G, x, alpha, p))
        nu = _elaguer(mesure(G, y, alpha, p))
    # borne d(a, b) <= w(a, x) + w(x, y) + w(y, b) sur les supports gardes
    wx = max((G[x][a]["weight"] for a in mu if a != x), default=0.0)
    wy = max((G[y][b]["weight"] for b in nu if b != y), default=0.0)
    rayon = wx + G[x][y]["weight"] + wy

    sources, cibles = list(mu), list(nu)
    couts = []
    for a in sources:
        da = distances.depuis(a, rayon)
        couts.append([da.get(b, rayon) for b in cibles])
    d_xy = distances.depuis(x, rayon)[y]
    if transport is None:
        W = wasserstein([mu[a] for a in sources], [nu[b] for b in cibles], couts)
    else:
        W = transport.w1((x, y), tuple(sources), tuple(cibles),
                         [mu[a] for a in sources], [nu[b] for b in cibles], couts)
    return 1 - W / d_xy, d_xy


def _courbures_bloc(aretes_ponderees, bloc, alpha, p):
    """Travail d'un processus : reconstruit G et calcule la courbure d'un bloc d'aretes."""
    G = nx.Graph()
    G.add_weighted_edges_from(aretes_ponderees)
    distances = _Distances(G)
    return [courbure_arete(G, x, y, alpha, p, distances) for x, y in bloc]


def _courbures_optimisees(G, alpha, p, transport):
    """Calcul sequentiel avec les options de `transport` (voir OPTIONS_TRANSPORT)."""
    opts = transport.options
    aretes = list(G.edges())
    mesures = None
    distances = _Distances(G)
    if "distances" in opts or "paresseux" in opts:
        mesures = {z: _elaguer(mesure(G, z, alpha, p)) for z in G.nodes}
    if "distances" in opts:
        # rayon maximal necessaire pour chaque source, puis un seul Dijkstra par sommet
        besoin = {}
        for x, y in aretes:
            mu, nu = mesures[x], mesures[y]
            wx = max((G[x][a]["weight"] for a in mu if a != x), default=0.0)
            wy = max((G[y][b]["weight"] for b in nu if b != y), default=0.0)
            r = wx + G[x][y]["weight"] + wy
            for a in list(mu) + [x]:
                besoin[a] = max(besoin.get(a, 0.0), r)
        for a, r in besoin.items():
            distances.depuis(a, r)
    for x, y in aretes:
        noeuds = None
        if "paresseux" in opts:
            noeuds = set(mesures[x]) | set(mesures[y])
            if transport.inchange(G, (x, y), noeuds):
                transport.compte["total"] += 1
                transport.compte["paresseux"] += 1
                d_xy = distances.depuis(x, G[x][y]["weight"]).get(y, G[x][y]["weight"])
                G[x][y]["courbure"] = transport.courbures[(x, y)]
                G[x][y]["distance"] = d_xy
                continue
        k, d = courbure_arete(G, x, y, alpha, p, distances, transport, mesures)
        G[x][y]["courbure"] = k
        G[x][y]["distance"] = d
        if noeuds is not None:
            transport.memoriser(G, (x, y), noeuds, k)


def calculer_courbures(G, alpha=0.5, p=0, processus=1, executeur=None, transport=None):
    """Range la courbure dans G[x][y]["courbure"] et d(x, y) dans "distance".

    processus > 1 (ou un executeur concurrent.futures fourni) : les aretes sont
    reparties en blocs contigus entre plusieurs processus.  Resultat identique au
    calcul sequentiel ; sous Windows, le script appelant doit etre protege par
    `if __name__ == "__main__":`.
    """
    if transport is not None and transport.options and executeur is None and processus <= 1:
        _courbures_optimisees(G, alpha, p, transport)
        return
    aretes = list(G.edges())
    if (executeur is None and processus <= 1) or len(aretes) < 200:
        distances = _Distances(G)
        for x, y in aretes:
            k, d = courbure_arete(G, x, y, alpha, p, distances)
            G[x][y]["courbure"] = k
            G[x][y]["distance"] = d
        return

    from concurrent.futures import ProcessPoolExecutor
    ponderees = [(x, y, d["weight"]) for x, y, d in G.edges(data=True)]
    # blocs contigus d'aretes triees : des aretes voisines partagent leurs Dijkstra
    aretes.sort(key=lambda e: (str(e[0]), str(e[1])))
    nb = executeur._max_workers if executeur is not None else processus
    taille = -(-len(aretes) // (4 * nb))
    blocs = [aretes[i:i + taille] for i in range(0, len(aretes), taille)]

    def lancer(ex):
        futurs = [ex.submit(_courbures_bloc, ponderees, b, alpha, p) for b in blocs]
        for bloc, futur in zip(blocs, futurs):
            for (x, y), (k, d) in zip(bloc, futur.result()):
                G[x][y]["courbure"] = k
                G[x][y]["distance"] = d

    if executeur is not None:
        lancer(executeur)
    else:
        with ProcessPoolExecutor(max_workers=processus) as ex:
            lancer(ex)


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


# ------------------------------------------------------------------ accelerations
# Options du transport (combinables), passees sous forme d'ensemble de noms :
#   "paresseux" : ne recalcule pas la courbure d'une arete si aucune longueur de
#                 son voisinage (aretes touchant les supports des deux mesures)
#                 n'a bouge de plus de TOL_PARESSEUX en relatif depuis le dernier
#                 calcul ; la courbure precedente est reprise (approximation).
#   "chaud"     : repart de la base optimale de l'iteration precedente (meme
#                 support) : flux recalcules sur cette base pour les nouvelles
#                 masses, potentiels pour les nouveaux couts ; si la base reste
#                 realisable et optimale, le resultat est exact sans resoudre.
#   "distances" : piste A : mesures et Dijkstra calcules une seule fois par
#                 sommet et par iteration (rayon maximal necessaire), au lieu
#                 d'une fois par arete (exact).
#   "ferme"     : formule directe quand une des deux mesures a au plus deux
#                 points (tri des colonnes), sans solveur (exact).
OPTIONS_TRANSPORT = ("paresseux", "chaud", "distances", "ferme")
TOL_PARESSEUX = 1e-3


def _transport_ferme(a, b, M):
    """W1 exact quand min(len(a), len(b)) <= 2 ; None sinon."""
    n, m = M.shape
    if n == 1:
        return float(b @ M[0])
    if m == 1:
        return float(a @ M[:, 0])
    if n == 2:
        # deux sources : les cibles vont a la source 0 par ordre de M0j - M1j croissant
        reste, W = a[0], 0.0
        for j in np.argsort(M[0] - M[1], kind="stable"):
            x = min(reste, b[j])
            W += x * M[0, j] + (b[j] - x) * M[1, j]
            reste -= x
        return float(W)
    if m == 2:
        return _transport_ferme(b, a, M.T)
    return None


def _base_arbre(support, n, m):
    """Verifie que le support (liste de (i, j)) est un arbre couvrant du graphe
    biparti lignes/colonnes (base non degeneree) ; renvoie les listes d'adjacence."""
    if len(support) != n + m - 1:
        return None
    adj = [[] for _ in range(n + m)]
    for i, j in support:
        adj[i].append(n + j)
        adj[n + j].append(i)
    vus, pile = {0}, [0]
    while pile:
        u = pile.pop()
        for v in adj[u]:
            if v not in vus:
                vus.add(v)
                pile.append(v)
    return adj if len(vus) == n + m else None


def _completer_base(base, n, m, M):
    """Base degeneree (support plus petit que n + m - 1) : on la complete en arbre
    couvrant avec des arcs de flux nul, les moins couteux d'abord."""
    if len(base) >= n + m - 1:
        return base
    parent = list(range(n + m))

    def racine(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u

    for i, j in base:
        parent[racine(i)] = racine(n + j)
    complet = list(base)
    for k in np.argsort(M, axis=None, kind="stable"):
        i, j = divmod(int(k), m)
        ri, rj = racine(i), racine(n + j)
        if ri != rj:
            parent[ri] = rj
            complet.append((i, j))
            if len(complet) == n + m - 1:
                break
    return complet


def _essai_base(base, a, b, M, tol=1e-12):
    """Flux et potentiels sur une base connue ; W1 si elle reste optimale, sinon None."""
    n, m = M.shape
    base = _completer_base(base, n, m, M)
    adj = _base_arbre(base, n, m)
    if adj is None:
        return None
    # flux : on effeuille l'arbre (chaque feuille fixe le flux de son unique arete)
    reste = np.concatenate([a, b]).astype(float)
    degre = [len(v) for v in adj]
    actif = [set(v) for v in adj]
    flux = {}
    feuilles = [u for u in range(n + m) if degre[u] == 1]
    while feuilles:
        u = feuilles.pop()
        if degre[u] != 1:
            continue
        (v,) = actif[u]
        f = reste[u]
        i, j = (u, v - n) if u < n else (v, u - n)
        flux[(i, j)] = f
        reste[v] -= f
        reste[u] = 0.0
        actif[u].discard(v)
        actif[v].discard(u)
        degre[u] -= 1
        degre[v] -= 1
        if degre[v] == 1:
            feuilles.append(v)
    if len(flux) != n + m - 1 or min(flux.values()) < -tol:
        return None
    # potentiels : u_i + v_j = M_ij sur la base
    pot = [None] * (n + m)
    pot[0] = 0.0
    pile = [0]
    while pile:
        x = pile.pop()
        for y in adj[x]:
            if pot[y] is None:
                i, j = (x, y - n) if x < n else (y, x - n)
                pot[y] = M[i, j] - pot[x]
                pile.append(y)
    u = np.array(pot[:n])
    v = np.array(pot[n:])
    if (M - u[:, None] - v[None, :]).min() < -1e-10:
        return None
    return float(sum(f * M[i, j] for (i, j), f in flux.items()))


class Transport:
    """Calcul de W1 avec les options d'acceleration ; garde l'etat d'une
    iteration a l'autre (bases optimales, voisinages deja calcules)."""

    def __init__(self, options=()):
        inconnues = set(options) - set(OPTIONS_TRANSPORT)
        if inconnues:
            raise ValueError(f"Options inconnues : {sorted(inconnues)}")
        self.options = set(options)
        self.bases = {}           # cle -> (etiquettes sources, etiquettes cibles, support)
        self.voisinages = {}      # cle -> {arete: poids} au dernier calcul
        self.courbures = {}       # cle -> courbure au dernier calcul
        self.compte = {"total": 0, "paresseux": 0, "chaud": 0, "ferme": 0, "solveur": 0}

    # -- paresseux
    def inchange(self, G, cle, noeuds):
        if "paresseux" not in self.options or cle not in self.voisinages:
            return False
        ancien = self.voisinages[cle]
        for z in noeuds:
            for t, d in G[z].items():
                e = (z, t) if (z, t) in ancien else (t, z)
                w0 = ancien.get(e)
                if w0 is None or abs(d["weight"] - w0) > TOL_PARESSEUX * w0:
                    return False
        return True

    def memoriser(self, G, cle, noeuds, courbure):
        if "paresseux" in self.options:
            self.voisinages[cle] = {(z, t): d["weight"] for z in noeuds for t, d in G[z].items()}
            self.courbures[cle] = courbure

    # -- W1
    def w1(self, cle, sources, cibles, a, b, M):
        self.compte["total"] += 1
        a = np.asarray(a, dtype=float)
        b = np.asarray(b, dtype=float)
        M = np.asarray(M, dtype=float)
        if "ferme" in self.options:
            W = _transport_ferme(a, b, M)
            if W is not None:
                self.compte["ferme"] += 1
                return W
        if "chaud" in self.options:
            deja = self.bases.get(cle)
            if deja is not None and deja[0] == sources and deja[1] == cibles:
                W = _essai_base(deja[2], a, b, M)
                if W is not None:
                    self.compte["chaud"] += 1
                    return W
            self.compte["solveur"] += 1
            W, P = wasserstein(a, b, M, plan=True)
            support = list(zip(*np.nonzero(P > 1e-14)))
            self.bases[cle] = (sources, cibles, [(int(i), int(j)) for i, j in support])
            return W
        self.compte["solveur"] += 1
        return wasserstein(a, b, M)
