"""Flot de Ricci discret (iterations r, a ne pas confondre avec le temps physique t).

A chaque iteration r :
  1. courbure kappa_r(e) de chaque arete ;
  2. w_{r+1}(e) = (1 - eta * kappa_r(e)) * d_r(e)    (sujet, Ni et al. 2019) ;
  3. normalisation : la somme des poids reste celle de depart.
Arret quand plus aucun poids ne bouge de plus de `tolerance`, ou apres
`iterations` iterations.
"""

import time

from .courbure import calculer_courbures


def flot_ricci(G, iterations=20, pas=1.0, alpha=0.5, tolerance=1e-2, p=0,
               garder_courbures=False, verbeux=False):
    """Modifie G en place ; renvoie l'historique (une entree par iteration).

    historique[r] = {"poids": {arete: poids}, "courbures": {...} (option), "duree": s}
    """
    if G.number_of_edges() == 0:
        return []
    total_depart = G.size(weight="weight")
    historique = []

    for r in range(iterations):
        debut = time.perf_counter()
        anciens = {(x, y): d["weight"] for x, y, d in G.edges(data=True)}

        calculer_courbures(G, alpha, p)
        courbures = {(x, y): d["courbure"] for x, y, d in G.edges(data=True)} if garder_courbures else None

        for x, y, d in G.edges(data=True):
            d["weight"] = max(d["distance"] - pas * d["courbure"] * d["distance"], 1e-6)

        total = G.size(weight="weight")
        for x, y, d in G.edges(data=True):
            d["weight"] *= total_depart / total

        poids = {(x, y): d["weight"] for x, y, d in G.edges(data=True)}
        changement = max(abs(poids[e] - anciens[e]) for e in poids)
        historique.append({"poids": poids, "courbures": courbures,
                           "changement": changement, "duree": time.perf_counter() - debut})
        if verbeux:
            print(f"  iteration {r + 1}: variation max = {changement:.4f} "
                  f"({historique[-1]['duree']:.1f} s)")
        if changement < tolerance:
            break

    return historique
