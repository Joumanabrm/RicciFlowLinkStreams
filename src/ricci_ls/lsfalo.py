"""Adaptateur vers LSFALO (M. Waffo Kemgne et al., L3i), variante Random-Based.

Le code de LSFALO est utilise tel quel depuis external/lsfalo (aucune
modification).  LSFALO ne lit pas un link stream brut mais trois fichiers :
  * le link stream intervalle (b e u v, temps entiers) ;
  * les cliques temporelles maximales (b e u1 u2 ... uk) ;
  * (optionnel) la verite terrain.
Le depot ne fournit pas l'outil qui calcule les cliques maximales : ce module
les calcule (`cliques_temporelles_maximales`), ecrit les fichiers, appelle les
fonctions de LSFALO, puis reconvertit ses communautes en objets Communaute.

Choix de la couche du treillis.  Les scripts de LSFALO rapportent, pour F1 et
NMI, la *meilleure couche selon la verite terrain* (choix oracle).  Pour une
comparaison equitable avec la piste A, on retient par defaut la couche qui
maximise la modularite Q_LS^CM (aucune verite terrain) ; la variante oracle est
disponible pour reference (`choix_couche="oracle_f1"`).
"""

import contextlib
import importlib
import io
import os
import sys
import tempfile
from itertools import combinations

import networkx as nx

from .communaute import Communaute

_ICI = os.path.dirname(os.path.abspath(__file__))
_RACINE_LSFALO = os.path.normpath(os.path.join(_ICI, "..", "..", "external", "lsfalo"))


def _module(nom):
    """Importe un module de LSFALO (paquet `src.random_based` de son depot)."""
    if _RACINE_LSFALO not in sys.path:
        sys.path.insert(0, _RACINE_LSFALO)
    return importlib.import_module(f"src.random_based.{nom}")


# ------------------------------------------------------------------ cliques maximales

def _fusionner(iv):
    iv = sorted(iv)
    res = []
    for d, f in iv:
        if res and d <= res[-1][1]:
            res[-1] = (res[-1][0], max(res[-1][1], f))
        else:
            res.append((d, f))
    return res


def _intersecter(A, B):
    i = j = 0
    res = []
    while i < len(A) and j < len(B):
        d, f = max(A[i][0], B[j][0]), min(A[i][1], B[j][1])
        if d < f:
            res.append((d, f))
        if A[i][1] < B[j][1]:
            i += 1
        else:
            j += 1
    return res


def cliques_temporelles_maximales(L, taille_min=3):
    """Cliques temporelles (C, [b, e]) d'un link stream intervalle (definition 8 de l'article).

    1. Les bornes des liens decoupent T en segments ou le graphe actif est constant.
    2. Sur chaque segment, les cliques maximales statiques (networkx.find_cliques)
       de taille >= taille_min sont les candidates.
    3. Pour chaque candidate C, les intervalles maximaux ou C est une clique sont
       l'intersection des presences de toutes ses paires (maximalite en temps exacte).
    4. On retire les (C, I) contenus dans un (C', I') avec C ⊂ C' et I ⊆ I'.

    Approximation : une clique maximale qui n'est clique maximale *statique* sur
    aucun segment (toujours incluse dans une clique plus grande qui change de
    sommet supplementaire) n'est pas enumeree.  Les meets du treillis de LSFALO
    reconstruisent de toute facon ces intersections.
    """
    presence = {}
    for d, f, u, v in L.E:
        if f > d:
            presence.setdefault(frozenset((u, v)), []).append((d, f))
    presence = {p: _fusionner(I) for p, I in presence.items()}

    bornes = sorted({b for I in presence.values() for iv in I for b in iv})
    debuts = sorted((iv[0], iv[1], tuple(p)) for p, I in presence.items() for iv in I)

    candidates = set()
    actifs = {}
    k = 0
    for a, b in zip(bornes, bornes[1:]):
        while k < len(debuts) and debuts[k][0] <= a:
            actifs[debuts[k][2]] = debuts[k][1]
            k += 1
        for p in [p for p, f in actifs.items() if f <= a]:
            del actifs[p]
        if len(actifs) < 3:
            continue
        G = nx.Graph(list(actifs))
        for C in nx.find_cliques(G):
            if len(C) >= taille_min:
                candidates.add(frozenset(C))

    cliques = []
    for C in candidates:
        I = None
        for u, v in combinations(C, 2):
            Iuv = presence.get(frozenset((u, v)), [])
            I = Iuv if I is None else _intersecter(I, Iuv)
            if not I:
                break
        for iv in I or []:
            cliques.append((C, iv))

    # maximalite en noeuds
    cliques.sort(key=lambda c: -len(c[0]))
    par_noeud = {}
    gardees = []
    for C, (d, f) in cliques:
        concurrentes = set.intersection(*(par_noeud.get(u, set()) for u in C)) if C else set()
        if any(gardees[i][0] > C and gardees[i][1][0] <= d and f <= gardees[i][1][1]
               for i in concurrentes):
            continue
        idx = len(gardees)
        gardees.append((C, (d, f)))
        for u in C:
            par_noeud.setdefault(u, set()).add(idx)
    return [(d, f, sorted(C)) for C, (d, f) in gardees]


# ------------------------------------------------------------------ fichiers au format LSFALO

def _entier(t, echelle):
    return int(round(t * echelle))


def ecrire_fichiers_lsfalo(L, cliques, dossier, echelle=100, verite=None, nom="mosaic"):
    """Ecrit .edges, cliques .txt et (option) verite terrain, temps * echelle en entiers.

    LSFALO suppose T = [0, max e] : on decale le temps pour que T commence a 0.
    """
    t0 = L.T[0]
    aretes = os.path.join(dossier, f"{nom}.edges")
    with open(aretes, "w") as f:
        for d, fi, u, v in sorted(L.E):
            b, e = _entier(d - t0, echelle), _entier(fi - t0, echelle)
            if e > b:
                f.write(f"{b} {e} {u} {v}\n")
    fcliques = os.path.join(dossier, f"{nom}.txt")
    with open(fcliques, "w") as f:
        for d, fi, C in sorted(cliques):
            f.write(f"{_entier(d - t0, echelle)} {_entier(fi - t0, echelle)} "
                    + " ".join(str(u) for u in C) + "\n")
    fverite = None
    if verite is not None:
        fverite = os.path.join(dossier, f"{nom}_GT.txt")
        with open(fverite, "w") as f:
            for i, C in enumerate(verite, start=1):
                parts = []
                for u, I in C.membres.items():
                    s = ", ".join(f"{_entier(d - t0, echelle)} {_entier(fi - t0, echelle)}" for d, fi in I)
                    parts.append(f"{u} - {s}")
                f.write(f"{i} : " + " ; ".join(parts) + "\n")
    return aretes, fcliques, fverite


def _vers_communautes(couche, echelle, t0, prefixe="lsfalo"):
    res = []
    for i, comm in enumerate(couche):
        C = Communaute(f"{prefixe}{i}")
        for u, I in comm.get("temporal_vertices", {}).items():
            for b, e in I:
                if e > b:
                    C.ajouter_membre(u, b / echelle + t0, e / echelle + t0)
        if C.membres:
            res.append(C)
    return res


def vers_format_lsfalo(communautes, echelle=100, t0=0.0):
    """Communaute -> dictionnaire LSFALO {"temporal_vertices": {u: [(b, e)]}} (tests)."""
    return [{"id": i, "nodes": list(C.membres),
             "temporal_vertices": {u: [(_entier(d - t0, echelle), _entier(f - t0, echelle))
                                       for d, f in I]
                                   for u, I in C.membres.items()}}
            for i, C in enumerate(communautes)]


# ------------------------------------------------------------------ methode complete

def lsfalo(L, verite=None, echelle=100, taille_min_clique=3, k_lsfalo=4, profondeur=None,
           c_overlap=2, taille_min_communaute=3, missing_mode="attach_Q", baseline_mode="cm",
           choix_couche="modularite", silencieux=True, fichier_cliques=None):
    """Lance LSFALO (Random-Based) sur un link stream intervalle.

    Parametres de LSFALO (valeurs par defaut de ses scripts) : k_lsfalo = 4 (son
    filtre de lecture des cliques garde en fait les cliques d'au moins 3 noeuds),
    profondeur du treillis = MAX_LATTICE_DEPTH de sa configuration (2), c = 2,
    taille minimale des communautes = 3, missing = attach_Q, baseline = cm.

    choix_couche : "modularite" (sans verite terrain) ou "oracle_f1" (meilleur F~1_LS,
    utilise la verite terrain comme dans les scripts de LSFALO).
    fichier_cliques : fichier de cliques maximales deja calcule (ex. celui fourni
    avec HSD11) ; les temps de L doivent alors etre ceux du fichier (echelle = 1).
    Renvoie un dictionnaire : communautes, couche, Q_par_couche, nb_cliques, infos.
    """
    io_utils = _module("io_utils")
    lattice = _module("lattice")
    communities = _module("communities")
    modularity = _module("modularity_random")
    missing = _module("missing_nodes")
    metrics_f1 = _module("metrics_f1")
    config = _module("config")
    if profondeur is None:
        profondeur = config.MAX_LATTICE_DEPTH

    if fichier_cliques is not None:
        echelle = 1
        with open(fichier_cliques) as f:
            cliques = [(int(l.split()[0]), int(l.split()[1]), [int(x) for x in l.split()[2:]])
                       for l in f if l.strip()]
    else:
        cliques = cliques_temporelles_maximales(L, taille_min=taille_min_clique)
    t0 = L.T[0]
    sortie = io.StringIO()
    with tempfile.TemporaryDirectory() as dossier, \
            (contextlib.redirect_stdout(sortie) if silencieux else contextlib.nullcontext()):
        aretes, fcliques, fverite = ecrire_fichiers_lsfalo(L, cliques, dossier, echelle, verite)
        L3 = io_utils.parse_cliques_with_min_size(fcliques, k=k_lsfalo, use_sampling=False)
        if not L3:
            return {"communautes": [], "couche": None, "Q_par_couche": [], "nb_cliques": 0}
        treillis, niveau_max, LS = lattice.build_galois_lattice_from_mcls(L3, max_depth=profondeur)
        couches = communities.detect_temporal_communities(treillis, niveau_max, LS, c=c_overlap)
        couches = communities.filter_small_communities(couches, min_size=taille_min_communaute)

        enrichies = [missing.enrich_layer_for_missing_mode_F1(
            c, aretes, missing_mode=missing_mode, baseline_mode_for_attach=baseline_mode)
            for c in couches]
        Q = [modularity.compute_modularity_random_degree(aretes, c, baseline_mode=baseline_mode,
                                                         missing_mode="none")
             for c in enrichies]
        f1_oracle = None
        if verite is not None:
            gt = io_utils.parse_lscpm_file_to_temporal_comms(fverite)
            f1_oracle = [metrics_f1.tilde_f1_ls(gt, metrics_f1.convert_layer_to_interval_format(c))
                         if c else 0.0 for c in enrichies]

    candidates = [i for i, c in enumerate(enrichies) if c]
    if not candidates:
        return {"communautes": [], "couche": None, "Q_par_couche": Q, "nb_cliques": len(cliques)}
    if choix_couche == "oracle_f1":
        if f1_oracle is None:
            raise ValueError("choix_couche='oracle_f1' demande la verite terrain")
        couche = max(candidates, key=lambda i: f1_oracle[i])
    else:
        couche = max(candidates, key=lambda i: Q[i])
    return {
        "communautes": _vers_communautes(enrichies[couche], echelle, t0),
        "couche": couche,
        "Q_par_couche": Q,
        "F1_oracle_par_couche": f1_oracle,
        "nb_cliques": len(cliques),
        "journal": sortie.getvalue(),
    }
