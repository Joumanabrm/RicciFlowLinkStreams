"""Piste B : courbure d'Ollivier-Ricci definie sur les noeuds temporels.

Difference avec la piste A : seule la MESURE LOCALE change.  Les etats (u, t),
les aretes (interaction, persistance), le flot, la chirurgie et la
reconstruction {(u, I_u)} sont ceux de la piste A, ce qui isole l'effet de la
mesure dans la comparaison A / B (protocole du sujet, points iii et iv).

Geometrie espace-temps (docs : « Piste B : une geometrie espace-temps pour les
noeuds temporels », validee avec les M2) :

    D(a, b) = omega * ln(1 + d_S(u, v) / sigma) + (1 - omega) * ln(1 + |t' - t| / tau)
    q(a, b) = exp(-D(a, b))

* longueur initiale des aretes : w_0(e) = D(e) ;
* mesure locale de a = (u, t) :
      mu_a = alpha * delta_a + (1 - alpha) * sum_{b in N+(a)} q(a, b) / Z(a) * delta_b
  ou N+(a) = contacts directs de u dans [t, t + tau_h] : les etats (v, t')
  relies a (u, t') par une arete d'interaction, t <= t' <= t + tau_h ;
* echelles calculees une fois par jeu de donnees :
      sigma = diametre du graphe agrege (plus grande composante),
      tau   = ecart median entre deux etats successifs d'une meme personne
              (meme definition que « ecart median entre deux contacts », a la
              resolution de la representation : en cases de largeur delta, un
              ecart brut plus petit qu'une case n'aurait pas de sens),
      tau_h = k * tau (k = 5 par defaut ; k in {2, 5, 10} en ablation).

Les poids q ne dependent que des donnees : les mesures sont calculees une fois.
Seul le cout de transport (distance des plus courts chemins d_r) evolue avec le
flot.  Les distances sont calculees par scipy.sparse.csgraph (en C).
"""

import math
import time
from bisect import bisect_left, bisect_right

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from .chirurgie import choisir_seuil, couper, vers_communautes
from .courbure import SEUIL_MASSE, wasserstein
from .graphe_evenementiel import construire_graphe_evenementiel


# ------------------------------------------------------------------ echelles

def diametre_agrege(G):
    """Diametre (en sauts) du graphe agrege des personnes, plus grande composante."""
    H = nx.Graph()
    for x, y, d in G.edges(data=True):
        if d["type"] == "interaction":
            H.add_edge(x[0], y[0])
    if H.number_of_edges() == 0:
        return 1.0
    comp = max(nx.connected_components(H), key=len)
    return float(max(1, nx.diameter(H.subgraph(comp))))


def ecart_median(G):
    """Ecart median entre deux etats successifs d'une meme personne (aretes de persistance)."""
    ecarts = [abs(y[1] - x[1]) for x, y, d in G.edges(data=True)
              if d["type"] == "persistance" and y[1] != x[1]]
    return float(np.median(ecarts)) if ecarts else 1.0


def echelles(G, k=5.0, sigma=None, tau=None, tau_h=None):
    """sigma, tau et tau_h = k * tau (tau_h peut etre impose, ex. le cas extreme)."""
    sigma = diametre_agrege(G) if sigma is None else sigma
    tau = ecart_median(G) if tau is None else tau
    return {"sigma": sigma, "tau": tau, "tau_h": k * tau if tau_h is None else tau_h, "k": k}


# ------------------------------------------------------------------ geometrie

def longueur(d_s, ecart, omega, sigma, tau):
    return omega * math.log1p(d_s / sigma) + (1 - omega) * math.log1p(ecart / tau)


def appliquer_longueurs(G, omega, sigma, tau, epsilon=1e-9):
    """w_0(e) = D(e) : interaction (d_S = 1, ecart 0), persistance (d_S = 0, ecart t' - t)."""
    for x, y, d in G.edges(data=True):
        if d["type"] == "interaction":
            d["weight"] = max(longueur(1.0, 0.0, omega, sigma, tau), epsilon)
        else:
            d["weight"] = max(longueur(0.0, abs(y[1] - x[1]), omega, sigma, tau), epsilon)


def mesures_temporelles(G, omega, sigma, tau, tau_h, alpha=0.5):
    """mu_a pour chaque etat a : dictionnaire {etat: masse}.

    N+(a) = contacts directs de u entre t et t + tau_h (etats (v, t') relies a
    (u, t') par une interaction).  Un etat a toujours au moins un contact (le
    sien, a t' = t), car un etat n'existe que si u interagit.
    """
    # pour chaque personne u : liste triee des (t', [partenaires (v, t')])
    contacts = {}
    for x, y, d in G.edges(data=True):
        if d["type"] != "interaction":
            continue
        for a, b in ((x, y), (y, x)):
            contacts.setdefault(a[0], {}).setdefault(a[1], []).append(b)
    index = {u: (sorted(par_t), par_t) for u, par_t in contacts.items()}

    mesures = {}
    for a in G.nodes:
        u, t = a
        if u not in index:
            mesures[a] = {a: 1.0}
            continue
        instants, par_t = index[u]
        i, j = bisect_left(instants, t), bisect_right(instants, t + tau_h)
        poids = {}
        for tp in instants[i:j]:
            q = math.exp(-longueur(1.0, tp - t, omega, sigma, tau))
            for b in par_t[tp]:
                poids[b] = poids.get(b, 0.0) + q
        if not poids:
            mesures[a] = {a: 1.0}
            continue
        Z = sum(poids.values())
        m = {a: alpha}
        for b, q in poids.items():
            m[b] = m.get(b, 0.0) + (1 - alpha) * q / Z
        mesures[a] = {b: v for b, v in m.items() if v >= SEUIL_MASSE}
    return mesures


# ------------------------------------------------------------------ courbure

def _distances(G, noeuds, index, sources):
    """Lignes de la matrice des plus courts chemins pour les sources donnees (C, scipy)."""
    lignes, colonnes, poids = [], [], []
    for x, y, d in G.edges(data=True):
        i, j = index[x], index[y]
        lignes += [i, j]
        colonnes += [j, i]
        poids += [d["weight"], d["weight"]]
    A = csr_matrix((poids, (lignes, colonnes)), shape=(len(noeuds), len(noeuds)))
    return dijkstra(A, directed=False, indices=sources)


def calculer_courbures_b(G, mesures, aretes_par_paquet=400, echelle=None, transport=None):
    """Courbure de chaque arete avec les mesures temporelles ; d_r = plus courts chemins.

    Les aretes sont traitees par paquets (contigus dans l'ordre des etats, donc
    voisins dans le temps) : pour chaque paquet, on calcule en C les distances
    depuis toutes les sources necessaires (supports des mesures de ses extremites).
    La memoire reste bornee meme sur les gros graphes.

    echelle : si donnee, variante "normalisee" : kappa = (d - W) / max(d, echelle).
    Identique a 1 - W/d pour une arete plus longue que l'echelle, mais une arete
    courte devant l'horizon n'a plus une courbure enorme juste parce que la
    mesure regarde loin (voir le diagnostic dans docs/resultats.md).
    """
    noeuds = list(G.nodes)
    index = {x: i for i, x in enumerate(noeuds)}
    aretes = sorted(G.edges(), key=lambda e: (str(e[0][0]), e[0][1], str(e[1][0]), e[1][1]))
    supports = {z: [index[a] for a in m] for z, m in mesures.items()}

    for debut in range(0, len(aretes), aretes_par_paquet):
        paquet = aretes[debut:debut + aretes_par_paquet]
        sources = sorted({i for x, _ in paquet for i in supports[x]} | {index[x] for x, _ in paquet})
        pos = {i: k for k, i in enumerate(sources)}
        Dm = _distances(G, noeuds, index, sources)
        for x, y in paquet:
            sx, sy = supports[x], supports[y]
            couts = Dm[[pos[i] for i in sx]][:, sy]
            mx = [mesures[x][noeuds[i]] for i in sx]
            my = [mesures[y][noeuds[i]] for i in sy]
            d_xy = Dm[pos[index[x]], index[y]]
            voisinage = None
            if transport is not None and "paresseux" in transport.options:
                voisinage = set(mesures[x]) | set(mesures[y])
                if transport.inchange(G, (x, y), voisinage):
                    transport.compte["total"] += 1
                    transport.compte["paresseux"] += 1
                    G[x][y]["courbure"] = transport.courbures[(x, y)]
                    G[x][y]["distance"] = d_xy
                    continue
            if transport is None:
                W = wasserstein(mx, my, couts)
            else:
                W = transport.w1((x, y), tuple(sx), tuple(sy), mx, my, couts)
            if echelle is None:
                G[x][y]["courbure"] = 1 - W / d_xy
            else:
                G[x][y]["courbure"] = (d_xy - W) / max(d_xy, echelle)
            G[x][y]["distance"] = d_xy
            if voisinage is not None:
                transport.memoriser(G, (x, y), voisinage, G[x][y]["courbure"])


def flot_ricci_b(G, mesures, iterations=15, pas=1.0, tolerance=1e-2,
                 garder_courbures=False, verbeux=False, echelle=None, optim=()):
    """Meme flot que la piste A (w <- (1 - eta kappa) d, puis normalisation)."""
    from .courbure import Transport
    transport = Transport(optim) if optim else None
    total_depart = G.size(weight="weight")
    historique = []
    for r in range(iterations):
        debut = time.perf_counter()
        anciens = {(x, y): d["weight"] for x, y, d in G.edges(data=True)}
        calculer_courbures_b(G, mesures, echelle=echelle, transport=transport)
        courbures = ({(x, y): d["courbure"] for x, y, d in G.edges(data=True)}
                     if garder_courbures else None)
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
                  f"({historique[-1]['duree']:.1f} s)", flush=True)
        if changement < tolerance:
            break
    if transport is not None and historique:
        historique[-1]["transport"] = dict(transport.compte)
    return historique


# ------------------------------------------------------------------ methode complete

# Seuil de coupe="auto" sur la courbure moyenne du depart. Fixe sur les runs 1 a 3
# des instances Mosaic de l'article, verifie sur les runs 4 a 10 et sur nos
# instances (experiences/piste_b_indicateur.py, docs/resultats.md).
SEUIL_AUTO = -0.545

def piste_b(L, representation=None, resolution=None, omega=0.5, k=5.0, alpha=0.5,
            iterations=15, pas=1.0, tolerance=1e-2, regle="modularite",
            sigma=None, tau=None, tau_h=None, min_noeuds=2, garder_courbures=False,
            verbeux=False, normalisation=None, coupe="poids", seuil_auto=SEUIL_AUTO,
            optim=()):
    """Link stream -> communautes temporelles, avec la mesure de la piste B.

    tau_h : horizon impose (sinon k * tau), pour le cas extreme de l'etude de sensibilite.
    Renvoie le meme dictionnaire que piste_a, plus "echelles" (sigma, tau, tau_h).

    Variantes (par defaut : la base validee avec les M2) :
      normalisation="horizon" : courbure divisee par max(d, longueur d'un pas
          d'horizon) au lieu de d (voir calculer_courbures_b) ;
      coupe="courbure" : pas de flot, on coupe directement sur la courbure du
          depart (longueur de coupe = 1 - kappa), seuil choisi par modularite ;
      coupe="auto" : coupe directe si la courbure moyenne du depart depasse
          seuil_auto (structure nette), flot complet sinon (structure bruitee).
          Le resultat contient alors "choix" : "coupe_directe" ou "flot".
    """
    debut = time.perf_counter()
    G = construire_graphe_evenementiel(L, lam=1.0, resolution=resolution,
                                       representation=representation)
    ech = echelles(G, k=k, sigma=sigma, tau=tau, tau_h=tau_h)
    appliquer_longueurs(G, omega, ech["sigma"], ech["tau"])
    mesures = mesures_temporelles(G, omega, ech["sigma"], ech["tau"], ech["tau_h"], alpha)
    echelle = longueur(1.0, ech["tau_h"], omega, ech["sigma"], ech["tau"]) if normalisation else None
    choix = None
    if coupe == "auto":
        H0 = G.copy()
        calculer_courbures_b(H0, mesures, echelle=echelle)
        moyenne = float(np.mean([d["courbure"] for _, _, d in H0.edges(data=True)]))
        choix = "coupe_directe" if moyenne > seuil_auto else "flot"
        if choix == "coupe_directe":
            G = H0
    if coupe == "courbure" or choix == "coupe_directe":
        if choix is None:
            calculer_courbures_b(G, mesures, echelle=echelle)
        for x, y, d in G.edges(data=True):
            d["weight"] = 1.0 - d["courbure"]
        historique = []
    else:
        historique = flot_ricci_b(G, mesures, iterations=iterations, pas=pas, tolerance=tolerance,
                                  garder_courbures=garder_courbures, verbeux=verbeux,
                                  echelle=echelle, optim=optim)
    seuil = choisir_seuil(G, regle)
    H, coupees = couper(G, seuil)
    return {
        "communautes": vers_communautes(H, min_noeuds=min_noeuds),
        "graphe": G,
        "graphe_coupe": H,
        "seuil": seuil,
        "coupees": coupees,
        "historique": historique,
        "echelles": ech,
        "choix": choix,
        "taille_moyenne_support": float(np.mean([len(m) for m in mesures.values()])),
        "duree": time.perf_counter() - debut,
    }
