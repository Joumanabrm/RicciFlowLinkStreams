"""Piste A : graphe evenementiel augmente.

Sommets : etats temporels (u, t).
Aretes d'interaction : (u, t) -- (v, t) si u et v interagissent en t, poids cS.
Aretes de persistance : (u, t1) -- (u, t2) entre deux etats successifs de u,
poids lambda * (t2 - t1).  C'est d_lambda = cS + lambda |t' - t| du sujet.

Trois representations (parametre `representation`) :

* "instants" (mode du depot d'origine) : un etat par instant de debut / fin de
  lien (de n'importe quel lien) ou le noeud est actif.  Petits exemples.
* "segments" : un etat (u, I) par intervalle maximal I pendant lequel le
  voisinage instantane N_t(u) reste constant et non vide (« changements de
  voisinage » du sujet).  Deux etats (u, I) et (v, J) sont relies si I et J se
  chevauchent et que u et v sont lies pendant ce chevauchement.  Conventions de
  l'article de Waffo Kemgne et al. : liens [b, e) ; un lien instantane donne un
  etat ponctuel [t, t].  Representation fidele pour un link stream intervalle,
  par exemple Mosaic apres Delta-transformation (definition 1.c).
* "cases" (resolution=delta, « resolution evenementielle ») : le temps est decoupe
  en cases de largeur delta et un etat (u, t_k) existe seulement si u interagit
  dans la case k.  Les cases sans activite ne creent aucun etat : ce ne sont pas
  des snapshots (les noeuds ne sont pas agreges et les etats restent relies par
  la persistance).  Sur Mosaic les instants sont continus et tous distincts :
  sans ce parametre chaque interaction cree deux etats isoles, le graphe n'a
  presque aucun triangle et la courbure ne voit plus les groupes.  Quand delta
  tend vers 0 on retrouve le mode exact.

Chaque sommet porte l'attribut "intervalle" (a, b) : la portion de T qu'il
represente.  La reconstruction des communautes s'en sert.
"""

import math

import networkx as nx


def _ajouter_persistance(G, etats, lam, epsilon):
    for u, instants in etats.items():
        for t1, t2 in zip(instants, instants[1:]):
            poids = max(lam * (t2 - t1), epsilon)
            G.add_edge((u, t1), (u, t2), weight=poids, type="persistance")


def construire_graphe_evenementiel(L, lam=1.0, resolution=None, cS=1.0, epsilon=1e-3,
                                   representation=None):
    """representation : "instants", "segments" ou "cases".
    Par defaut : "cases" si une resolution est donnee, sinon "instants"."""
    if representation is None:
        representation = "instants" if resolution is None else "cases"
    if representation == "instants":
        return _graphe_exact(L, lam, cS, epsilon)
    if representation == "segments":
        return _graphe_segments(L, lam, cS, epsilon)
    if representation == "cases":
        if resolution is None:
            raise ValueError("La representation 'cases' demande une resolution")
        return _graphe_resolution(L, lam, resolution, cS, epsilon)
    raise ValueError(f"Representation inconnue : {representation}")


def _chevauche(I, J):
    a, b = I
    c, d = J
    if a == b and c == d:
        return a == c
    if a == b:
        return c <= a < d
    if c == d:
        return a <= c < b
    return max(a, c) < min(b, d)


def _etats_segments(liens):
    """liens : liste de (debut, fin, v) d'un noeud -> liste de (intervalle, voisins)."""
    longs = [(d, f, v) for d, f, v in liens if f > d]
    ponctuels = {}
    for d, f, v in liens:
        if f == d:
            ponctuels.setdefault(d, set()).add(v)

    bornes = sorted({b for d, f, v in longs for b in (d, f)})
    etats = []
    for a, b in zip(bornes, bornes[1:]):
        vois = frozenset(v for d, f, v in longs if d <= a and f >= b)
        if not vois:
            continue
        if etats and etats[-1][0][1] == a and etats[-1][1] == vois:
            etats[-1] = ((etats[-1][0][0], b), vois)      # meme voisinage : on prolonge
        else:
            etats.append(((a, b), vois))

    debuts = {I[0]: i for i, (I, _) in enumerate(etats)}
    for t, vois in ponctuels.items():
        vois = set(vois) | {v for d, f, v in longs if d <= t < f}
        if t in debuts:                                   # meme cle (u, t) : on fusionne
            i = debuts[t]
            etats[i] = (etats[i][0], frozenset(etats[i][1] | vois))
        else:
            etats.append(((t, t), frozenset(vois)))
    etats.sort(key=lambda e: (e[0][0], e[0][1]))
    return etats


def _graphe_segments(L, lam, cS, epsilon):
    G = nx.Graph(lam=lam, resolution=None, representation="segments")
    contient = {}                       # (u, v) -> etats de u dont le voisinage contient v
    etats = {}
    for u in L.V:
        liste = _etats_segments(L.liens_du_noeud(u))
        etats[u] = [I[0] for I, _ in liste]
        for I, vois in liste:
            G.add_node((u, I[0]), intervalle=I)
            for v in vois:
                contient.setdefault((u, v), []).append(I)

    for (u, v), Iu in contient.items():
        if str(u) > str(v):
            continue
        Jv = contient.get((v, u), [])
        j0 = 0
        for I in Iu:                    # les deux listes sont triees par debut
            while j0 < len(Jv) and max(Jv[j0]) < I[0]:
                j0 += 1
            j = j0
            while j < len(Jv) and Jv[j][0] <= I[1]:
                if _chevauche(I, Jv[j]):
                    G.add_edge((u, I[0]), (v, Jv[j][0]), weight=cS, type="interaction")
                j += 1

    _ajouter_persistance(G, etats, lam, epsilon)
    return G


def _graphe_exact(L, lam, cS, epsilon):
    G = nx.Graph(lam=lam, resolution=None)
    evenements = L.instants_evenements()

    etats = {}
    for u in L.V:
        etats[u] = L.instants_actifs(u, evenements)
        for t in etats[u]:
            G.add_node((u, t), intervalle=(t, t))

    for d, f, u, v in L.E:
        for t in etats[u]:
            if d <= t <= f:
                G.add_edge((u, t), (v, t), weight=cS, type="interaction")

    _ajouter_persistance(G, etats, lam, epsilon)
    return G


def _graphe_resolution(L, lam, delta, cS, epsilon):
    if delta <= 0:
        raise ValueError("La resolution doit etre > 0")
    T0, T1 = L.T
    nb_cases = max(1, math.ceil((T1 - T0) / delta - 1e-12))

    def case(t):
        return min(int((t - T0) // delta), nb_cases - 1)

    def debut_case(k):
        return round(T0 + k * delta, 10)

    G = nx.Graph(lam=lam, resolution=delta)
    actives = {}          # u -> ensemble de cases
    compte = {}           # (u, v, k) -> nombre d'interactions dans la case

    for d, f, u, v in L.E:
        for k in range(case(d), case(f) + 1):
            actives.setdefault(u, set()).add(k)
            actives.setdefault(v, set()).add(k)
            cle = (u, v, k) if str(u) <= str(v) else (v, u, k)
            compte[cle] = compte.get(cle, 0) + 1

    etats = {}
    for u, cases in actives.items():
        etats[u] = []
        for k in sorted(cases):
            t = debut_case(k)
            etats[u].append(t)
            G.add_node((u, t), intervalle=(t, min(round(T0 + (k + 1) * delta, 10), T1)))

    for (u, v, k), n in compte.items():
        t = debut_case(k)
        G.add_edge((u, t), (v, t), weight=cS, type="interaction", nb=n)

    _ajouter_persistance(G, etats, lam, epsilon)
    return G


def resume(G):
    types = nx.get_edge_attributes(G, "type")
    n_int = sum(1 for t in types.values() if t == "interaction")
    return {
        "etats": G.number_of_nodes(),
        "aretes": G.number_of_edges(),
        "interaction": n_int,
        "persistance": G.number_of_edges() - n_int,
        "composantes": nx.number_connected_components(G),
    }


def afficher_graphe(G):
    print(G.number_of_nodes(), "etats temporels,", G.number_of_edges(), "aretes")
    for x, y, d in G.edges(data=True):
        print(d["type"], x, y, "poids =", d["weight"])
