"""Adaptateur vers l'Overlapping Mosaic Benchmark (M. Waffo Kemgne et al., L3i).

Le generateur est utilise tel quel depuis external/OverlappingMosaicBenchmark
(aucune modification de son code).  Ce module :
  * appelle ses trois etapes (scenario geometrique, vidage gamma, aretes Poisson) ;
  * convertit ses aretes temporelles (u, v, t) en LinkStream instantane ;
  * convertit ses communautes (noeuds, intervalle) non vides en objets
    Communaute : chaque noeud est membre pendant tout l'intervalle.

Remarque : quand deux communautes partagent des noeuds (on_frac > 0), le
squelette externe du generateur peut tirer une paire (i, i) et produire une
boucle (u, u, t).  Un link stream n'a pas de boucle : on les retire et on les
compte dans infos["boucles_retirees"].
"""

import os
import sys
from dataclasses import dataclass, field, asdict

_ICI = os.path.dirname(os.path.abspath(__file__))
_SRC_MOSAIC = os.path.normpath(os.path.join(_ICI, "..", "..", "external",
                                            "OverlappingMosaicBenchmark", "src"))
if _SRC_MOSAIC not in sys.path:
    sys.path.insert(0, _SRC_MOSAIC)

from overlap_mosaic import ModularLinkStreamOverlappingV3Geom  # noqa: E402

from .communaute import Communaute   # noqa: E402
from .linkstream import LinkStream   # noqa: E402


@dataclass
class ParametresMosaic:
    """Parametres du generateur (memes noms que ses options en ligne de commande)."""
    nodes: int = 60
    t_start: float = 0.0
    t_end: float = 60.0
    communities: int = 6          # nombre approximatif de decoupes
    ot_frac: float = 0.0          # chevauchement en temps
    on_frac: float = 0.0          # chevauchement en noeuds
    min_size: int = 4
    min_duration: float = 5.0
    empty_prob: float = 0.3       # gamma
    jitter_prob: float = 0.0
    jitter_time: float = 2.5
    jitter_nodes: int = 2
    keep_contiguous: bool = True
    # parametres de generate_edges (valeurs de examples/demo_generate.py)
    alpha: float = 0.5
    beta: float = 0.5
    lambda_in: float = 0.4
    lambda_ext: float = 0.1
    seed: int = 0
    extra: dict = field(default_factory=dict)


def generer_mosaic(params=None, **kwargs):
    """Renvoie (L, verite, M, infos).

    L      : LinkStream instantane
    verite : liste de Communaute (communautes non vides du generateur)
    M      : l'objet du generateur (pour ses propres figures plot_gantt / plot_rectangles)
    """
    p = params or ParametresMosaic()
    for k, v in kwargs.items():
        if not hasattr(p, k):
            raise TypeError(f"Parametre Mosaic inconnu : {k}")
        setattr(p, k, v)

    M = ModularLinkStreamOverlappingV3Geom(p.nodes, p.t_start, p.t_end, seed=p.seed)
    M.random_scenario_overlapping_geom(
        approx_order_of_communities=p.communities,
        ot_frac=p.ot_frac, on_frac=p.on_frac,
        min_comm_size=p.min_size, min_duration=p.min_duration,
        random_pick=True, keep_contiguous=p.keep_contiguous,
        move_prob=p.jitter_prob, move_time_max=p.jitter_time,
        move_nodes_max=p.jitter_nodes,
    )
    M.empty_mosaics(gamma=p.empty_prob)
    M.generate_edges(p.alpha, p.beta, p.lambda_in, p.lambda_ext)

    liens, boucles = [], 0
    for u, v, t in M.temporal_edges:
        if u == v:
            boucles += 1
            continue
        liens.append((int(u), int(v), float(t)))

    L = LinkStream(p.t_start, p.t_end)
    for u in range(p.nodes):
        L.ajouter_noeud(u)
    for u, v, t in liens:
        L.ajouter_lien(u, v, t)

    verite = []
    for cid, c in M.communities.items():
        if c.empty:
            continue
        C = Communaute(cid)
        a, b = c.t_interval
        for u in sorted(c.nodes):
            C.ajouter_membre(int(u), float(a), float(b))
        verite.append(C)

    infos = {
        "parametres": {k: v for k, v in asdict(p).items() if k != "extra"},
        "nb_liens": len(L.E),
        "boucles_retirees": boucles,
        "nb_communautes_generees": len(M.communities),
        "nb_communautes_non_vides": len(verite),
        "noeuds_actifs": sum(1 for u in L.V if L.liens_du_noeud(u)),
    }
    return L, verite, M, infos


def proportion_liens_internes(L, verite):
    """Part des interactions (u, v, t) dont u et v sont dans une meme communaute en t."""
    if not L.E:
        return float("nan")
    n = 0
    for d, f, u, v in L.E:
        if any(C.contient(u, d) and C.contient(v, d) for C in verite):
            n += 1
    return n / len(L.E)



def verite_observable(L, verite):
    """Plafond de reference : chaque membre de la verite terrain, restreint a la
    periode entre sa 1re et sa derniere interaction avec un autre membre pendant
    la vie de la communaute.  Aucune methode fondee sur les interactions ne peut
    voir un membre qui n'interagit jamais : ce score borne ce qu'on peut esperer.
    """
    resultat = []
    for C in verite:
        a, b = C.etendue()
        O = Communaute(C.id)
        for u in C.membres:
            ts = [t for d, f, v in L.liens_du_noeud(u) if v in C.membres
                  for t in (d, f) if a <= t <= b]
            if ts:
                O.ajouter_membre(u, min(ts), max(ts))
        resultat.append(O)
    return resultat
