# Mosai Overlap and Jitter, Dec 12
# ================== V3 GEOMETRIC OVERLAP + JITTER + COLORS ==================

from dataclasses import dataclass
from typing import List, Tuple, Dict, Set, Optional
import itertools
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


# ---------- helpers ----------
def intervals_overlap(i1: Tuple[float, float], i2: Tuple[float, float]) -> Optional[Tuple[float, float]]:
    a1, b1 = i1
    a2, b2 = i2
    a, b = max(a1, a2), min(b1, b2)
    return (a, b) if b > a else None


def poisson_sample(mu: float) -> int:
    return np.random.poisson(mu)


def uniform_times(a: float, b: float, n: int) -> List[float]:
    if n <= 0:
        return []
    return (a + (b - a) * np.random.rand(n)).tolist()


@dataclass
class Community:
    id: str
    nodes: Set[int]
    t_interval: Tuple[float, float]
    empty: bool = False
    color: Optional[Tuple[float, float, float]] = None  # RGB

    def __repr__(self):
        a, b = self.t_interval
        return f'Mosiac "Nodes: {sorted(self.nodes)} Time:({a:.2f},{b:.2f})"'


class ModularLinkStreamOverlappingV3Geom:
    """
    Version géométrique :
      - Split (V,T) en 4 blocs disjoints : (VL,TL), (VL,TR), (VR,TL), (VR,TR)
      - EXTENSION déterministe :
          * Temps (X) : TL -> +ot_frac*|T|/2 vers la droite ; TR -> +ot_frac*|T|/2 vers la gauche
          * Nœuds (Y)  : haut (VL) -> +on_frac*|V| vers le bas ; bas (VR) -> +on_frac*|V| vers le haut
      - keep_contiguous=True  : segments Y contigus (rectangles exacts)
        keep_contiguous=False : extension Y par sélection aléatoire (non contigu)
      - JITTER optionnel (probabilité move_prob) :
          * déplace un bloc en temps de ±move_time_max (clip dans [T_s,T_e))
          * si keep_contiguous=True, déplace aussi la fenêtre de nœuds de ±move_nodes_max indices
    Backbones = ER ; activations = Poisson homogène.
    """

    def __init__(self, number_of_nodes: int, t_start: float, t_end: float, seed: Optional[int] = None):
        self.n = int(number_of_nodes)
        self.t_global = (float(t_start), float(t_end))
        if seed is not None:
            np.random.seed(seed)

        # état
        self.nodes = list(range(self.n))  # ordre Y = indices croissants
        self.communities: Dict[str, Community] = {}
        self._comm_counter = 0
        self.internal_backbone: Dict[str, Set[Tuple[int, int]]] = {}
        self.external_backbone: Dict[Tuple[str, str], Set[Tuple[int, int]]] = {}
        self.temporal_edges: List[Tuple[int, int, float]] = []

    # --------- 1) Scénario géométrique à chevauchement déterministe + options ---------
    def random_scenario_overlapping_geom(
        self,
        approx_order_of_communities: int,
        ot_frac: float = 0.25,    # chevauchement TEMPS par split (0..~0.5 recommandé)
        on_frac: float = 0.20,    # chevauchement NŒUDS par split (0..~0.5 recommandé)
        min_comm_size: int = 3,
        min_duration: float = 3.0,
        random_pick: bool = True,  # choisir au hasard la feuille à couper
        keep_contiguous: bool = True,      # True=rectangles exacts ; False=extension Y aléatoire
        move_prob: float = 0.0,            # probabilité de "jitter" d'une feuille
        move_time_max: float = 0.0,        # amplitude max du décalage en temps
        move_nodes_max: int = 0            # amplitude max du décalage en indices de nœuds (contigu)
    ):
        """
        Feuilles : (node_list (ordre hérité), t_interval).
        À chaque split :
          - V' -> VL_base, VR_base (moitiés contiguës) ; T' -> TL_base, TR_base (moitiés)
          - extension TL/TR sur X (ot_frac), extension haut/bas sur Y (on_frac)
          - keep_contiguous:
              True  : extension Y = segments contigus étendus
              False : extension Y = add-ons aléatoires (non contigus) de la bonne proportion
        Après construction de toutes les feuilles, JITTER (move_prob) :
          - décalage temps ∈ [-move_time_max, +move_time_max] (clipping)
          - si keep_contiguous=True : décalage indices (fenêtre Y) de [-move_nodes_max, +move_nodes_max]
        """
        leaves: List[Tuple[List[int], Tuple[float, float]]] = [(self.nodes[:], self.t_global)]

        for _ in range(approx_order_of_communities):
            if not leaves:
                break

            idx = np.random.randint(len(leaves)) if random_pick else 0
            Vp_list, Tp = leaves.pop(idx)
            a, b = Tp
            L = b - a
            m = len(Vp_list)

            if m < 2 * min_comm_size or L < 2 * min_duration:
                leaves.append((Vp_list, Tp))
                if len(leaves) >= 2 and all(
                    (len(V) <= min_comm_size or (T[1] - T[0]) <= min_duration) for V, T in leaves
                ):
                    break
                continue

            # --- split de base (disjoint) ---
            mid = m // 2
            VL_base = Vp_list[:mid]
            VR_base = Vp_list[mid:]
            TL_base = (a, (a + b) / 2.0)
            TR_base = ((a + b) / 2.0, b)

            # --- extension TEMPS (X) ---
            ov = max(0.0, min(ot_frac, 0.49)) * L
            TL = (TL_base[0], min(b, TL_base[1] + ov / 2.0))
            TR = (max(a, TR_base[0] - ov / 2.0), TR_base[1])

            # --- extension NŒUDS (Y) ---
            add = int(max(0, min(on_frac, 0.49) * m))
            if keep_contiguous:
                VL_end = min(m, mid + add)
                VR_start = max(0, mid - add)
                VL_ext = Vp_list[0:VL_end]
                VR_ext = Vp_list[VR_start:m]
            else:
                VL_ext = set(VL_base)
                VR_ext = set(VR_base)
                target_L = min(m, mid + add)
                target_R = min(m, (m - mid) + add)
                pool_L = set(VR_base)
                pool_R = set(VL_base)

                while len(VL_ext) < target_L and pool_L:
                    VL_ext.add(pool_L.pop() if np.random.rand() < 0.5 else np.random.choice(list(pool_L)))
                while len(VR_ext) < target_R and pool_R:
                    VR_ext.add(pool_R.pop() if np.random.rand() < 0.5 else np.random.choice(list(pool_R)))

                VL_ext = sorted(VL_ext)
                VR_ext = sorted(VR_ext)

            subcells = [(VL_ext, TL), (VL_ext, TR), (VR_ext, TL), (VR_ext, TR)]
            leaves.extend(subcells)

        # --------- JITTER ----------
        jittered_leaves: List[Tuple[List[int], Tuple[float, float]]] = []
        T0, T1 = self.t_global

        for Vc_list, Tc in leaves:
            a, b = Tc

            # time jitter
            if move_prob > 0 and np.random.rand() < move_prob and move_time_max > 0:
                delta_t = (2 * np.random.rand() - 1.0) * move_time_max
                a2, b2 = a + delta_t, b + delta_t
                L = b - a
                if a2 < T0:
                    a2, b2 = T0, T0 + L
                if b2 > T1:
                    b2, a2 = T1, T1 - L
                a, b = a2, b2

            # node jitter (contiguous only)
            if (
                move_prob > 0
                and np.random.rand() < move_prob
                and move_nodes_max > 0
                and len(Vc_list) > 0
                and keep_contiguous
            ):
                ys = Vc_list
                y_min, y_max = ys[0], ys[-1]
                width = y_max - y_min + 1
                off = np.random.randint(-move_nodes_max, move_nodes_max + 1)
                new_y_min = max(0, min(self.n - width, y_min + off))
                Vc_list = list(range(new_y_min, new_y_min + width))

            jittered_leaves.append((Vc_list, (a, b)))

        leaves = jittered_leaves

        # feuilles -> communautés
        self.communities = {}
        self._comm_counter = 0

        for Vc_list, Tc in leaves:
            if len(Vc_list) >= min_comm_size and (Tc[1] - Tc[0]) >= min_duration:
                Vset = set(int(x) for x in Vc_list if 0 <= x < self.n)
                if len(Vset) < min_comm_size:
                    continue
                cid = f"c{self._comm_counter}"
                self.communities[cid] = Community(
                    id=cid,
                    nodes=Vset,
                    t_interval=(float(Tc[0]), float(Tc[1])),
                    empty=False
                )
                self._comm_counter += 1

        self._assign_colors()

    # --------- 2) Vidage (gamma) ---------
    def empty_mosaics(self, gamma: float = 0.8):
        for c in self.communities.values():
            if np.random.rand() < gamma:
                c.empty = True

    # --------- 3) Backbones + 4) Poisson ---------
    def generate_edges(self, alpha: float, beta: float, lambda_in: float, lambda_ext: float):
        self.internal_backbone = {}

        for cid, comm in self.communities.items():
            if comm.empty:
                continue
            V = sorted(list(comm.nodes))
            p_in = (len(V) - 1) ** (alpha - 1.0) if len(V) > 1 else 0.0
            E_in = set()
            for i, j in itertools.combinations(V, 2):
                if np.random.rand() < p_in:
                    E_in.add((i, j))
            self.internal_backbone[cid] = E_in

        self.external_backbone = {}
        active = [cid for cid, c in self.communities.items() if not c.empty]

        for cid1, cid2 in itertools.combinations(active, 2):
            c1, c2 = self.communities[cid1], self.communities[cid2]
            I = intervals_overlap(c1.t_interval, c2.t_interval)
            if not I:
                continue
            p_ext = beta * (len(c1.nodes) + len(c2.nodes) - 1) ** (alpha - 1.0) if (len(c1.nodes) + len(c2.nodes)) > 1 else 0.0
            E_ext = set()
            for i in c1.nodes:
                for j in c2.nodes:
                    if np.random.rand() < p_ext:
                        E_ext.add((i, j))
            if E_ext:
                self.external_backbone[(cid1, cid2)] = E_ext

        self.temporal_edges = []

        # internes
        for cid, comm in self.communities.items():
            if comm.empty:
                continue
            a, b = comm.t_interval
            L = b - a
            if L <= 0:
                continue
            for (u, v) in self.internal_backbone.get(cid, set()):
                N = poisson_sample(lambda_in * L)
                for t in uniform_times(a, b, N):
                    self.temporal_edges.append((u, v, float(t)))

        # externes
        for (cid1, cid2), pairs in self.external_backbone.items():
            c1, c2 = self.communities[cid1], self.communities[cid2]
            I = intervals_overlap(c1.t_interval, c2.t_interval)
            if not I:
                continue
            a, b = I
            L = b - a
            if L <= 0:
                continue
            for (u, v) in pairs:
                N = poisson_sample(lambda_ext * L)
                for t in uniform_times(a, b, N):
                    self.temporal_edges.append((u, v, float(t)))

        self.temporal_edges.sort(key=lambda x: x[2])

    # --------- Colors ----------
    def _assign_colors(self):
        comms = [c for c in self.communities.values() if not c.empty]
        rects = []
        for c in comms:
            ys = sorted(c.nodes)
            y0, y1 = ys[0], ys[-1] + 1
            a, b = c.t_interval
            rects.append((c.id, a, b, y0, y1))

        G = {cid: set() for cid, *_ in rects}
        for i in range(len(rects)):
            cid_i, ai, bi, yi0, yi1 = rects[i]
            for j in range(i + 1, len(rects)):
                cid_j, aj, bj, yj0, yj1 = rects[j]
                if (min(bi, bj) > max(ai, aj)) and (min(yi1, yj1) > max(yi0, yj0)):
                    G[cid_i].add(cid_j)
                    G[cid_j].add(cid_i)

        palette = [
            (0.22, 0.49, 0.72), (0.30, 0.69, 0.29), (0.60, 0.31, 0.64),
            (1.00, 0.50, 0.05), (0.89, 0.10, 0.11), (0.65, 0.34, 0.16),
            (0.55, 0.63, 0.80), (0.70, 0.88, 0.54), (0.99, 0.75, 0.44)
        ]

        color_of = {}
        for cid in sorted(G.keys()):
            used = {color_of[n] for n in G[cid] if n in color_of}
            for col in palette:
                if col not in used:
                    color_of[cid] = col
                    break
            if cid not in color_of:
                color_of[cid] = (np.random.rand(), np.random.rand(), np.random.rand())

        for c in self.communities.values():
            c.color = color_of.get(c.id, (np.random.rand(), np.random.rand(), np.random.rand()))

    # --------- Plots ----------
    def plot_gantt(self, alpha_fill: float = 0.35):
        comms = [c for c in self.communities.values() if not c.empty]
        if not comms:
            print("No non-empty communities to plot.")
            return

        comms = sorted(comms, key=lambda c: (c.t_interval[0], -len(c.nodes)))
        fig, ax = plt.subplots(figsize=(10, max(3, len(comms) * 0.3)))

        y_ticks, y_labels = [], []
        for idx, c in enumerate(comms):
            a, b = c.t_interval
            col = c.color if c.color is not None else (0.2, 0.4, 0.7)
            ax.broken_barh([(a, b - a)], (idx - 0.35, 0.7), facecolors=(*col, alpha_fill), edgecolor=col, linewidth=1.2)
            y_ticks.append(idx)
            y_labels.append(f"{c.id} |V|={len(c.nodes)}")

        ax.set_ylim(-1, len(comms))
        ax.set_xlim(self.t_global[0], self.t_global[1])
        ax.set_yticks(y_ticks)
        ax.set_yticklabels(y_labels)
        ax.set_xlabel("time")
        ax.set_title("Overlapping Mosaic V3 (Gantt)")
        plt.tight_layout()
        plt.show()

    def plot_rectangles(self, alpha_fill: float = 0.25, warn_noncontig: bool = False):
        comms = [c for c in self.communities.values() if not c.empty]
        if not comms:
            print("No non-empty communities to plot.")
            return

        fig, ax = plt.subplots(figsize=(10, 6))
        for c in comms:
            ys = sorted(c.nodes)
            y0, y1 = ys[0], ys[-1] + 1
            a, b = c.t_interval
            col = c.color if c.color is not None else (0.2, 0.4, 0.7)

            rect = Rectangle((a, y0), b - a, y1 - y0, facecolor=(*col, alpha_fill), edgecolor=col, linewidth=1.2)
            ax.add_patch(rect)

            ax.text(
                a + 0.01 * (self.t_global[1] - self.t_global[0]),
                y0 + 0.3,
                f"{c.id} (|V|={len(ys)})",
                fontsize=8,
                color=(0, 0, 0)
            )

            if warn_noncontig and any(ys[k + 1] != ys[k] + 1 for k in range(len(ys) - 1)):
                ax.text(a, y1 + 0.2, "non-contigu", fontsize=7, color="red")

        ax.set_xlim(self.t_global[0], self.t_global[1])
        ax.set_ylim(-1, self.n + 1)
        ax.set_xlabel("time")
        ax.set_ylabel("node index (Y)")
        ax.set_title("Overlapping Mosaic V3 — rectangles")
        plt.tight_layout()
        plt.show()

