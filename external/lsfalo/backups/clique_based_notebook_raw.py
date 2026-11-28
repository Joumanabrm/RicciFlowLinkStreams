import random
import copy
import time
from collections import defaultdict
from subprocess import run, CalledProcessError
import numpy as np
import matplotlib.pyplot as plt
import os,re,math




lsfalo_total_start = time.perf_counter()

# ⚠️ Adapte ces chemins si besoin
linkstream_file = "mosaic_integer_format_uvt_Delta_38_Increasing_without_loop_normalized.edges"
file_path       = "mosaic_integer_format_uvt_Delta_38_Increasing_without_loop_normalized.txt"



# --- Flags pour contrôler ce qui s'exécute automatiquement ---
RUN_LSFALO_PIPELINE = False      # pipeline 8.x (Q hybride, best layer, écriture...)
RUN_LSFALO_PLOTS    = False      # gros plots multi-baselines/missing/norm
RUN_LSFALO_DELTA_EVAL = False    # la partie "evaluate_lsfalo_for_one_delta" etc.


# 🔧 Profondeur max du treillis (None = tout le treillis)
MAX_LATTICE_DEPTH = None   # ex: 3, 4, ... ou None

# 🔧 Paramètres de sampling des cliques
USE_CLIQUE_SAMPLING = True          # True = on fait du sampling de cliques, False = on prend tout
SAMPLING_MODE       = "uniform"     # "uniform" ou "covering"
#SAMPLE_RATIO        = 0.99          # ratio cible (pour uniform ou budget pour covering)
SAMPLE_RATIO        = 1.0          # ratio cible (pour uniform ou budget pour covering)

# (Optionnel) fichier de ground truth pour F1/NMI temporels (à adapter)
GROUND_TRUTH_FILE = "GroundTruthCommunities.txt"  # LSCPM-like format, si tu en as un


# ================== 1) Helpers de base ==================
def intervals_overlap(int1, int2):
    return max(int1[0], int2[0]) < min(int1[1], int2[1])

def merge_intervals(intervals):
    sorted_intervals = sorted(intervals)
    if not sorted_intervals:
        return []
    merged = [sorted_intervals[0]]
    for start, end in sorted_intervals[1:]:
        last_start, last_end = merged[-1]
        if start > last_end:
            merged.append((start, end))
        else:
            merged[-1] = (last_start, max(last_end, end))
    return merged

def drop_zero_length_intervals(tv_dict):
    out = {}
    for u, ivs in tv_dict.items():
        clean = [(b, e) for (b, e) in ivs if e > b]
        out[u] = merge_intervals(clean)
    return out

def intervals_total_length(intervals):
    return sum(e - b for b, e in intervals)

def intersect_two_interval_lists(A, B):
    i = j = 0
    out = []
    while i < len(A) and j < len(B):
        a1, a2 = A[i]
        b1, b2 = B[j]
        s = max(a1, b1)
        t = min(a2, b2)
        if s < t:
            out.append((s, t))
        if a2 <= b2:
            i += 1
        else:
            j += 1
    return out

# ================== 2) Parsers ==================
def parse_link_stream(linkstream_file):
    """
    Retourne matrice d’adjacence normalisée par |T| et ensemble des nœuds.
    (Version simple, sans renvoyer |T|.)
    """
    with open(linkstream_file, "r") as file:
        links = []
        nodes = set()
        total_time = 0
        for line in file:
            b, e, u, v = map(int, line.split())
            nodes.update([u, v])
            total_time = max(total_time, e)
            links.append((b, e, u, v))
        if not nodes:
            return np.zeros((0, 0)), set()
        n = max(nodes) + 1
        adjacency_matrix = np.zeros((n, n))
        for b, e, u, v in links:
            adjacency_matrix[u, v] += (e - b)
            adjacency_matrix[v, u] += (e - b)
        adjacency_matrix /= max(total_time, 1)
        return adjacency_matrix, nodes

def parse_link_stream_edges(linkstream_file):
    """
    Construit edges_by_pair[(u,v)] -> intervalles fusionnés (b,e),
    all_nodes (set), total_time (int).
    """
    edges_by_pair = defaultdict(list)
    all_nodes = set()
    total_time = 0
    with open(linkstream_file, "r") as f:
        for line in f:
            b, e, u, v = map(int, line.split())
            if u == v:
                continue
            a, d = (u, v) if u < v else (v, u)
            edges_by_pair[(a, d)].append((b, e))
            all_nodes.update([u, v])
            total_time = max(total_time, e)
    for key in list(edges_by_pair.keys()):
        edges_by_pair[key] = merge_intervals(
            [(b, e) for (b, e) in edges_by_pair[key] if e > b]
        )
    return edges_by_pair, all_nodes, total_time

def parse_cliques_with_min_size(
    file_path,
    k=3,
    use_sampling=None,
    sampling_mode=None,
    sample_ratio=None,
    seed=42
):
    """
    Lit toutes les cliques temporelles de taille >= k, puis applique
    éventuellement un sampling.

    - use_sampling : True / False / None (None => USE_CLIQUE_SAMPLING global)
    - sampling_mode : "uniform" ou "covering" (None => SAMPLING_MODE global)
    - sample_ratio : float dans (0,1] (None => SAMPLE_RATIO global)
    """
    # 1) Lire toutes les cliques
    L_all = []
    with open(file_path, "r") as file:
        for line in file:
            data = list(map(int, line.split()))
            if len(data) >= 3 + k - 2:
                interval = [data[0], data[1]]
                nodes = data[2:]
                L_all.append([interval, nodes])

    nb_cliques_total = len(L_all)
    if nb_cliques_total == 0:
        print("⚠️ Aucune clique trouvée dans le fichier.")
        return []

    # 2) Paramètres effectifs (si None, on prend les globals)
    if use_sampling is None:
        use_sampling = USE_CLIQUE_SAMPLING
    if sampling_mode is None:
        sampling_mode = SAMPLING_MODE
    if sample_ratio is None:
        sample_ratio = SAMPLE_RATIO

    if (not use_sampling) or sample_ratio >= 1.0 or sample_ratio <= 0.0:
        # Pas de sampling, on renvoie tout
        print(f"ℹ️ Aucune réduction par sampling (use_sampling={use_sampling}, sample_ratio={sample_ratio}). "
              f"|C| = {nb_cliques_total}.")
        return L_all

    # Taille cible (budget) selon le ratio
    B = int(nb_cliques_total * sample_ratio)
    B = max(B, 1)  # au moins 1 si possible

    # ============== MODE 1 : SAMPLING UNIFORME ==============
    if sampling_mode == "uniform":
        random.seed(seed)
        sample_size = min(B, nb_cliques_total)
        L_sample = random.sample(L_all, sample_size)
        print(f"🎯 Sampling UNIFORM : ratio={sample_ratio:.3f}, "
              f"B={B}, sample_size={sample_size} / {nb_cliques_total}")
        return L_sample

    # ============== MODE 2 : SAMPLING COVERING ==============
    if sampling_mode == "covering":
        random.seed(seed)

        # Ensemble de tous les nœuds présents dans les cliques
        all_nodes_from_cliques = set()
        for _, nodes in L_all:
            all_nodes_from_cliques.update(nodes)
        nb_nodes_total = len(all_nodes_from_cliques)

        # Couverture gloutonne
        uncovered = set(all_nodes_from_cliques)
        indices = list(range(nb_cliques_total))
        random.shuffle(indices)

        chosen_indices = []

        for idx in indices:
            _, nodes = L_all[idx]
            clique_nodes = set(nodes)
            new_nodes = clique_nodes & uncovered
            if new_nodes:
                chosen_indices.append(idx)
                uncovered -= new_nodes
            if not uncovered:
                break

        L_cover = [L_all[i] for i in chosen_indices]
        cover_size = len(L_cover)

        covered_nodes = all_nodes_from_cliques - uncovered
        coverage_ratio = (len(covered_nodes) / nb_nodes_total) if nb_nodes_total > 0 else 1.0

        print(f"🧩 Sampling COVERING :")
        print(f"    - |C_all| = {nb_cliques_total}, |V| (dans les cliques) = {nb_nodes_total}")
        print(f"    - Couverture gloutonne : |sample_cover| = {cover_size}, "
              f"coverage = {coverage_ratio*100:.2f}% des nœuds de cliques")
        print(f"    - Budget B = floor({sample_ratio} * {nb_cliques_total}) = {B}")

        if cover_size <= B:
            # On respecte le budget : on peut compléter avec quelques cliques au hasard
            remaining_indices = [i for i in indices if i not in chosen_indices]
            extra_needed = B - cover_size
            if extra_needed > 0 and remaining_indices:
                extra_to_take = min(extra_needed, len(remaining_indices))
                extra_indices = random.sample(remaining_indices, extra_to_take)
                chosen_indices.extend(extra_indices)
                L_sample = [L_all[i] for i in chosen_indices]
                print(f"    -> cover_size <= B, on ajoute {extra_to_take} cliques aléatoires (densification). "
                      f"Taille finale = {len(L_sample)}.")
            else:
                L_sample = L_cover
                print(f"    -> cover_size <= B, mais aucune clique supplémentaire ajoutée. "
                      f"Taille finale = {len(L_sample)}.")
        else:
            # On a besoin de plus de cliques que le budget pour couvrir les nœuds
            # => on garde tout L_cover (on "ignore" le ratio)
            L_sample = L_cover
            print(f"    -> cover_size > B : pour couvrir les nœuds, on a besoin de plus que B cliques.")
            print(f"       On ignore le ratio et on garde les {cover_size} cliques de la couverture gloutonne.")

        return L_sample

    # Si sampling_mode inconnu : fallback = uniform
    print(f"⚠️ sampling_mode='{sampling_mode}' inconnu, fallback vers 'uniform'.")
    random.seed(seed)
    sample_size = min(B, nb_cliques_total)
    L_sample = random.sample(L_all, sample_size)
    print(f"🎯 Sampling UNIFORM (fallback) : ratio={sample_ratio:.3f}, "
          f"B={B}, sample_size={sample_size} / {nb_cliques_total}")
    return L_sample

# ================== 3) Treillis & communautés ==================
def build_galois_lattice_from_mcls(cliques, max_depth=None):
    start = time.perf_counter()
    L = [[{"node_set": set(c[1]), "time_interval": (c[0][0], c[0][1])} for c in cliques]]
    LS = []
    k = 1
    while True:
        if max_depth is not None and k > max_depth:
            break
        current = L[k-1]
        new_layer = []
        seen = set()
        node_to_concepts = defaultdict(set)
        for idx, c in enumerate(current):
            for u in c["node_set"]:
                node_to_concepts[u].add(idx)
        already = set()
        for i, ci in enumerate(current):
            related = set()
            for u in ci["node_set"]:
                related.update(node_to_concepts[u])
            for j in related:
                if j <= i or (i, j) in already:
                    continue
                already.add((i, j))
                cj = current[j]
                t_start = max(ci["time_interval"][0], cj["time_interval"][0])
                t_end   = min(ci["time_interval"][1], cj["time_interval"][1])
                if t_start >= t_end:
                    continue
                nodes = ci["node_set"].intersection(cj["node_set"])
                if not nodes:
                    continue
                key = (frozenset(nodes), (t_start, t_end))
                if key in seen:
                    continue
                seen.add(key)
                new_layer.append({
                    "node_set": nodes,
                    "time_interval": (t_start, t_end)
                })
        # Filtrage des concepts inclus
        filtered = []
        sorted_layer = sorted(
            new_layer,
            key=lambda x: (len(x["node_set"]),
                           x["time_interval"][1] - x["time_interval"][0]),
            reverse=True
        )
        for ci in sorted_layer:
            keep = True
            for cj in filtered:
                if (ci["node_set"].issubset(cj["node_set"])
                    and ci["time_interval"][0] >= cj["time_interval"][0]
                    and ci["time_interval"][1] <= cj["time_interval"][1]):
                    keep = False
                    break
            if keep:
                filtered.append(ci)
        # Label sets
        U = set().union(*(c["node_set"] for c in filtered)) if filtered else set()
        label_set = []
        for concept in current:
            label = concept["node_set"] - U
            if label:
                label_set.append({
                    "node_set": concept["node_set"],
                    "time_interval": concept["time_interval"],
                    "label_set": label
                })
        LS.append(label_set)
        if not filtered:
            break
        L.append(filtered)
        k += 1
    print(f"✅ Treillis construit en {time.perf_counter()-start:.3f}s "
          f"(jusqu’au niveau {k-1}, max_depth={max_depth})")
    return L, k, LS

class UnionFind:
    def __init__(self, elements):
        self.parent = {e: e for e in elements}
        self.rank   = {e: 0 for e in elements}
    def find(self, e):
        if self.parent[e] != e:
            self.parent[e] = self.find(self.parent[e])
        return self.parent[e]
    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self.rank[ra] > self.rank[rb]:
            self.parent[rb] = ra
        elif self.rank[ra] < self.rank[rb]:
            self.parent[ra] = rb
        else:
            self.parent[rb] = ra
            self.rank[ra]  += 1

def ct_overlap(n_i, n_j, c):
    return (len(n_i["node_set"].intersection(n_j["node_set"])) >= c and
            n_i["time_interval"][0] < n_j["time_interval"][1] and
            n_j["time_interval"][0] < n_i["time_interval"][1])

def detect_temporal_communities(L, max_level, LS, c=2):
    communities = [[] for _ in range(max_level)]
    for i in range(max_level):
        L_i = L[i] + sum(LS[:i], [])
        elements = [
            (frozenset(concept["node_set"]), concept["time_interval"])
            for concept in L_i
        ]
        uf = UnionFind(elements)
        for idx, (set1, time1) in enumerate(elements):
            for jdx, (set2, time2) in enumerate(elements[idx+1:], start=idx+1):
                if ct_overlap({"node_set": set(set1), "time_interval": time1},
                              {"node_set": set(set2), "time_interval": time2}, c):
                    uf.union((set1, time1), (set2, time2))
        group = {}
        for element in elements:
            root = uf.find(element)
            if root not in group:
                group[root] = {"nodes": set(), "time_intervals": {}}
            group[root]["nodes"].update(element[0])
            for node in element[0]:
                group[root]["time_intervals"].setdefault(node, []).append(element[1])
        layer = []
        for g in group.values():
            tv = {}
            for node, ints in g["time_intervals"].items():
                tv[node] = merge_intervals([(b,e) for (b,e) in ints if e > b])
            layer.append({
                "nodes": list(g["nodes"]),
                "temporal_vertices": tv
            })
        communities[i] = layer
    return communities

def filter_small_communities(communities, min_size=3):
    filtered = []
    for level in communities:
        filtered.append([c for c in level if len(c["nodes"]) >= min_size])
    return filtered

# (Optionnel) enrichissement global par adjacency temporelle (indépendant de missing_mode)
def enrich_core_communities_by_temporal_adjacency(core_communities, linkstream_file, all_initial_nodes):
    temporal_edges = defaultdict(lambda: defaultdict(list))
    with open(linkstream_file, "r") as file:
        for line in file:
            b, e, u, v = map(int, line.split())
            temporal_edges[u][v].append((b, e))
            temporal_edges[v][u].append((b, e))

    detected_nodes = set()
    for layer in core_communities:
        for comm in layer:
            detected_nodes.update(comm["nodes"])
    missing_nodes = all_initial_nodes - detected_nodes
    print(f"🔍 Missing nodes to assign (global enrich): {len(missing_nodes)}")

    for x in missing_nodes:
        best_comm = None
        best_intervals = []
        for layer in core_communities:
            for comm in layer:
                intervals_for_x = []
                for y in comm["nodes"]:
                    if y in temporal_edges[x]:
                        for interval_y in comm["temporal_vertices"].get(y, []):
                            for (b, e) in temporal_edges[x][y]:
                                if intervals_overlap((b, e), interval_y):
                                    s = max(b, interval_y[0])
                                    t = min(e, interval_y[1])
                                    if s < t:
                                        intervals_for_x.append((s, t))
                if intervals_for_x:
                    merged = merge_intervals(intervals_for_x)
                    if intervals_total_length(merged) > intervals_total_length(best_intervals):
                        best_intervals = merged
                        best_comm = comm
        if best_comm:
            best_comm["nodes"].append(x)
            best_comm["temporal_vertices"][x] = best_intervals
    return core_communities

# ================== 4) Présence incidente (pour missing=incident) ==================
def compute_incident_presence_intervals_per_node(linkstream_file):
    intervals_by_node = defaultdict(list)
    with open(linkstream_file, "r") as f:
        for line in f:
            b, e, u, v = map(int, line.split())
            if u == v:
                continue
            intervals_by_node[u].append((b, e))
            intervals_by_node[v].append((b, e))
    out = {}
    for u, ivs in intervals_by_node.items():
        out[u] = merge_intervals([(b,e) for (b,e) in ivs if e > b])
    return out

# ================== 5) Conversion communautés -> format interne ==================
def convert_temporal_communities_to_format(temporal_communities):
    """
    temporal_communities : [ [ {nodes, temporal_vertices}, ... ], ... ]
    -> communities (liste de couches), node_community_map (O_u).
    """
    communities = []
    node_community_map = {}
    for layer in temporal_communities:
        formatted_layer = []
        for community in layer:
            formatted_community = []
            tv = drop_zero_length_intervals(dict(community.get("temporal_vertices", {})))
            for node, intervals in tv.items():
                formatted_community.append(
                    (int(node), [tuple(map(int, itv)) for itv in intervals])
                )
                node_community_map[node] = node_community_map.get(node, 0) + 1
            formatted_layer.append(formatted_community)
        communities.append(formatted_layer)
    return communities, node_community_map

# ================== 5bis) Helpers d'enrichissement locaux pour missing nodes ==================
def _compute_candidate_presence_for_node_in_comm(node, comm, edges_by_pair):
    """
    Pour 'adjacency'/'attach_Q' : Calcule les intervalles d'existence proposés pour 'node'
    dans une communauté 'comm', en intersectant les liens (node,y) avec les intervalles
    de présence de y dans la communauté.
    """
    intervals_for_node = []
    tv = comm.get("temporal_vertices", {})
    for y in comm["nodes"]:
        key = (node, y) if node < y else (y, node)
        link_ints = edges_by_pair.get(key, [])
        if not link_ints:
            continue
        y_ints = tv.get(y, [])
        for (b1, e1) in link_ints:
            for (b2, e2) in y_ints:
                s = max(b1, b2)
                t = min(e1, e2)
                if s < t:
                    intervals_for_node.append((s, t))
    return merge_intervals(intervals_for_node)

def enrich_missing_nodes_by_adjacency(layer_local, edges_by_pair, all_nodes):
    """
    missing_mode = 'adjacency' :
      Chaque nœud manquant est attaché à la communauté pour laquelle
      il a le plus grand temps total de co-présence (liens pendant la
      présence des membres de la communauté).
    """
    detected = {
        u
        for comm in layer_local
        for u in comm.get("temporal_vertices", {}).keys()
    }
    missing = all_nodes - detected
    print(f"🔧 adjacency : {len(missing)} nœuds manquants à affecter")

    for x in missing:
        best_comm = None
        best_intervals = []
        best_len = 0.0
        for comm in layer_local:
            cand = _compute_candidate_presence_for_node_in_comm(x, comm, edges_by_pair)
            if not cand:
                continue
            L = intervals_total_length(cand)
            if L > best_len:
                best_len = L
                best_comm = comm
                best_intervals = cand
        if best_comm is not None:
            best_comm["nodes"].append(x)
            best_comm["temporal_vertices"][x] = best_intervals
    return layer_local

def enrich_missing_nodes_by_weight(layer_local, edges_by_pair, all_nodes):
    """
    missing_mode = 'attach_weight' :
      Chaque nœud manquant est attaché à la communauté avec laquelle il a
      le plus grand poids d'interaction GLOBAL (somme des longueurs des
      intervalles de liens avec les nœuds de la communauté).
    """
    detected = {
        u
        for comm in layer_local
        for u in comm.get("temporal_vertices", {}).keys()
    }
    missing = all_nodes - detected
    print(f"🔧 attach_weight : {len(missing)} nœuds manquants à affecter")

    # Pré-calcul des poids globaux (non normalisés par |T|)
    global_weight = {}
    for (u, v), ivs in edges_by_pair.items():
        w = intervals_total_length(ivs)
        global_weight[(u, v)] = w
        global_weight[(v, u)] = w

    for x in missing:
        best_comm = None
        best_weight = 0.0
        best_intervals = []

        for comm in layer_local:
            w_xC = 0.0
            for y in comm["nodes"]:
                if x == y:
                    continue
                w_xy = global_weight.get((x, y), 0.0)
                w_xC += w_xy
            if w_xC <= 0:
                continue
            if w_xC > best_weight:
                best_weight = w_xC
                best_comm = comm

        if best_comm is not None:
            # Intervalles d'existence = union de tous les intervalles de lien (x,y) pour y dans la communauté choisie
            all_ints = []
            for y in best_comm["nodes"]:
                if x == y:
                    continue
                key = (x, y) if x < y else (y, x)
                all_ints.extend(edges_by_pair.get(key, []))
            best_intervals = merge_intervals(all_ints)
            best_comm["nodes"].append(x)
            best_comm["temporal_vertices"][x] = best_intervals

    return layer_local

def enrich_missing_nodes_by_Q(
    linkstream_file,
    layer_local,
    edges_by_pair,
    all_nodes,
    baseline_mode,
    normalization_mode
):
    """
    missing_mode = 'attach_Q' :
      Pour chaque nœud manquant x, on teste son ajout dans chaque communauté
      possible (via intervals candidats comme pour 'adjacency'),
      on calcule la modularité (avec missing_mode='none'), et
      on choisit la communauté qui maximise Q.
    """
    detected = {
        u
        for comm in layer_local
        for u in comm.get("temporal_vertices", {}).keys()
    }
    missing = all_nodes - detected
    print(f"🔧 attach_Q : {len(missing)} nœuds manquants à affecter (approche Q-globale)")

    from math import isfinite

    for x in missing:
        best_comm_idx = None
        best_intervals = []
        best_Q = -1e18

        for idx, comm in enumerate(layer_local):
            cand = _compute_candidate_presence_for_node_in_comm(x, comm, edges_by_pair)
            if not cand:
                continue

            layer_tmp = copy.deepcopy(layer_local)
            comm_tmp = layer_tmp[idx]
            comm_tmp["nodes"].append(x)
            comm_tmp["temporal_vertices"][x] = cand

            Q_tmp = compute_modularity_hybrid_partition_independentN(
                linkstream_file,
                layer_tmp,
                missing_mode='none',
                baseline_mode=baseline_mode,
                normalization_mode=normalization_mode
            )
            if isfinite(Q_tmp) and Q_tmp > best_Q:
                best_Q = Q_tmp
                best_comm_idx = idx
                best_intervals = cand

        if best_comm_idx is not None:
            layer_local[best_comm_idx]["nodes"].append(x)
            layer_local[best_comm_idx]["temporal_vertices"][x] = best_intervals

    return layer_local

# 👉 NOUVEAU : petite fonction pour enrichir UNE SEULE couche pour F1/NMI
# ======================================================
# ENRICHISSEMENT POUR F1 & NMI (version légère)
# ======================================================

def enrich_layer_for_missing_mode_F1(
    layer_local,
    linkstream_file,
    missing_mode='none',
    baseline_mode_for_attach='alpha',
    normalization_mode_for_attach='global'
):
    """
    Version simplifiée pour F1_LS et NMI.
    Elle applique exactement les 3 stratégies :
       - none
       - adjacency
       - attach_Q

    Elle retourne une COPIE enrichie de la couche.
    """
    layer_local = copy.deepcopy(layer_local)

    # Charger edges_by_pair
    edges_by_pair, all_nodes, total_time = parse_link_stream_edges(linkstream_file)

    # Détecter les noeuds présents
    detected = {
        u
        for comm in layer_local
        for u in comm.get("temporal_vertices", {}).keys()
    }
    missing = all_nodes - detected

    if missing_mode == 'none':
        return layer_local

    # =============== adjacency ===========================
    if missing_mode == 'adjacency':
        for x in missing:
            best_comm = None
            best_ints = []
            best_len = 0.0
            for comm in layer_local:
                cand = _compute_candidate_presence_for_node_in_comm(x, comm, edges_by_pair)
                L = intervals_total_length(cand)
                if L > best_len:
                    best_len = L
                    best_comm = comm
                    best_ints = cand
            if best_comm is not None:
                best_comm["nodes"].append(x)
                best_comm["temporal_vertices"][x] = best_ints
        return layer_local

    # =============== attach_Q ============================
    if missing_mode == 'attach_Q':
        for x in missing:
            best_comm_idx = None
            best_ints = []
            best_Q = -1e18

            for idx, comm in enumerate(layer_local):
                cand = _compute_candidate_presence_for_node_in_comm(x, comm, edges_by_pair)
                if not cand:
                    continue

                tmp_layer = copy.deepcopy(layer_local)
                tmp_layer[idx]["nodes"].append(x)
                tmp_layer[idx]["temporal_vertices"][x] = cand

                Q_tmp = compute_modularity_hybrid_partition_independentN(
                    linkstream_file,
                    tmp_layer,
                    missing_mode='none',
                    baseline_mode=baseline_mode_for_attach,
                    normalization_mode=normalization_mode_for_attach
                )
                if Q_tmp > best_Q:
                    best_Q = Q_tmp
                    best_comm_idx = idx
                    best_ints = cand

            if best_comm_idx is not None:
                layer_local[best_comm_idx]["nodes"].append(x)
                layer_local[best_comm_idx]["temporal_vertices"][x] = best_ints

        return layer_local

    # fallback (should not happen)
    return layer_local


# ================== 6) Modularity HYBRIDE ==================
def compute_modularity_hybrid_partition_independentN(
    linkstream_file,
    temporal_communities_layer,
    missing_mode='none',      # 'none' | 'empty' | 'incident' | 'adjacency' | 'attach_weight' | 'attach_Q'
    baseline_mode='alpha',    # 'alpha' | 'one' | 'alpha_max' | 'sqrt_pair'
    normalization_mode='partition'  # 'partition' | 'global'
):
    """
    Q = 1 + (1/(2 N_norm)) * S

    - N_norm = N_part = sum_C binom(|C|, 2)   si normalization_mode='partition'
             = N_glob = binom(|V|, 2)         si normalization_mode='global'

    - S = sum_C sum_{u!=v in C} (1/(O_u O_v)) * (A_uv(C) - B_uv(C))
    """
    # Liens globaux & temps total
    edges_by_pair, all_nodes, total_time = parse_link_stream_edges(linkstream_file)
    if total_time <= 0:
        return 1.0
    T_inv = 1.0 / float(total_time)

    # Copie locale de la couche
    layer_local = copy.deepcopy(temporal_communities_layer)

    # Gestion des missing nodes selon missing_mode
    if missing_mode in ('empty', 'incident'):
        detected = {
            u
            for comm in layer_local
            for u in comm.get("temporal_vertices", {}).keys()
        }
        missing = all_nodes - detected
        if missing:
            if missing_mode == 'empty':
                miss_tv = {u: [] for u in missing}
            else:  # incident
                node_presence = compute_incident_presence_intervals_per_node(linkstream_file)
                miss_tv = {u: node_presence.get(u, []) for u in missing}
            layer_local.append({
                "nodes": list(missing),
                "temporal_vertices": miss_tv
            })
    elif missing_mode == 'adjacency':
        layer_local = enrich_missing_nodes_by_adjacency(layer_local, edges_by_pair, all_nodes)
    elif missing_mode == 'attach_weight':
        layer_local = enrich_missing_nodes_by_weight(layer_local, edges_by_pair, all_nodes)
    elif missing_mode == 'attach_Q':
        layer_local = enrich_missing_nodes_by_Q(
            linkstream_file,
            layer_local,
            edges_by_pair,
            all_nodes,
            baseline_mode,
            normalization_mode
        )
    # sinon 'none' : ne rien faire

    # Conversion en format interne + O_u
    communities_wrapped, node_community_map = convert_temporal_communities_to_format([layer_local])
    layer_comm = communities_wrapped[0]

    # 1) N_part = sum_C binom(|C|, 2)
    N_part = 0
    for community in layer_comm:
        uniq_nodes = {u for u, _ in community}
        k = len(uniq_nodes)
        N_part += (k * (k - 1)) // 2

    # 2) N_glob = binom(|V|, 2)
    n_nodes = len(all_nodes)
    N_glob = (n_nodes * (n_nodes - 1)) // 2 if n_nodes >= 2 else 0

    # Choix du N_norm
    if normalization_mode == 'global':
        N_norm = N_glob
    else:
        N_norm = N_part

    if N_norm == 0:
        return 1.0

    # Si baseline_mode='alpha_max', on pré-calcule alpha_max
    alpha_max_layer = 0
    if baseline_mode == 'alpha_max':
        for community in layer_comm:
            all_ints_tmp = []
            for _, ints in community:
                all_ints_tmp.extend(ints)
            if all_ints_tmp:
                min_b = min(b for b, e in all_ints_tmp)
                max_e = max(e for b, e in all_ints_tmp)
                alpha_tmp = max_e - min_b
                if alpha_tmp > alpha_max_layer:
                    alpha_max_layer = alpha_tmp

    # Somme S
    S = 0.0
    for community in layer_comm:
        if not community:
            continue

        # alpha(C) via enveloppe temporelle
        all_ints = []
        for _, ints in community:
            all_ints.extend(ints)
        if not all_ints:
            continue
        min_b = min(b for b, e in all_ints)
        max_e = max(e for b, e in all_ints)
        alpha_cl = max_e - min_b
        if alpha_cl <= 0:
            continue

        # Présence fusionnée par nœud
        presence = {
            u: merge_intervals([(b, e) for (b, e) in ints if e > b])
            for (u, ints) in community
        }
        uniq_nodes = list({u for u, _ in community})

        # Paires (u,v)
        for u in uniq_nodes:
            O_u = node_community_map.get(u, 1)
            u_ints = presence.get(u, [])
            len_u  = intervals_total_length(u_ints)
            for v in uniq_nodes:
                if v == u:
                    continue
                O_v = node_community_map.get(v, 1)
                v_ints = presence.get(v, [])
                len_v  = intervals_total_length(v_ints)

                # A_uv(C)
                S_uv = intersect_two_interval_lists(u_ints, v_ints)
                if not S_uv:
                    A_uv = 0.0
                else:
                    key = (u, v) if u < v else (v, u)
                    link_ints = edges_by_pair.get(key, [])
                    if not link_ints:
                        A_uv = 0.0
                    else:
                        inter = []
                        for block in S_uv:
                            inter.extend(intersect_two_interval_lists([block], link_ints))
                        inter = merge_intervals(inter)
                        A_uv = intervals_total_length(inter) * T_inv

                # Baseline B_uv(C)
                if baseline_mode == 'alpha':
                    B_uv = alpha_cl * T_inv
                elif baseline_mode == 'one':
                    B_uv = 1.0
                elif baseline_mode == 'alpha_max':
                    B_uv = alpha_max_layer * T_inv if alpha_max_layer > 0 else 0.0
                elif baseline_mode == 'sqrt_pair':
                    B_uv = (np.sqrt(len_u * len_v) * T_inv) if (len_u > 0 and len_v > 0) else 0.0
                else:
                    B_uv = alpha_cl * T_inv  # fallback

                S += (1.0 / (O_u * O_v)) * (A_uv - B_uv)

    Q = 1.0 + (S / (2.0 * N_norm))
    return Q

def compute_modularity_for_all_layers_hybrid(
    linkstream_file,
    all_layers,
    missing_mode='none',
    baseline_mode='alpha',
    normalization_mode='partition'
):
    results = []
    for k, layer in enumerate(all_layers):
        Q = compute_modularity_hybrid_partition_independentN(
            linkstream_file,
            layer,
            missing_mode=missing_mode,
            baseline_mode=baseline_mode,
            normalization_mode=normalization_mode
        )
        results.append({'layer': k, 'community': layer, 'modularity': Q})
    best = max(results, key=lambda x: x['modularity']) if results else None
    return results, best

# ================== 7) Plot + runs multiples ==================
def plot_modularity_per_layer_with_std(layer_means, layer_stds, label="LSFALO", color="g", save_path=None):
    x = range(len(layer_means))
    plt.figure(figsize=(8, 5))
    plt.plot(x, layer_means, label=label, color=color)
    lower = [m - s for m, s in zip(layer_means, layer_stds)]
    upper = [m + s for m, s in zip(layer_means, layer_stds)]
    plt.fill_between(x, lower, upper, color=color, alpha=0.2)
    plt.xlabel("Layer")
    plt.ylabel("Modularity $Q_{LS}^{\\text{hyb}}$")
    plt.title("Evolution of hybrid modularity $Q_{LS}^{\\text{hyb}}$ per layer")
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    if save_path:
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path, dpi=300)
        print(f"✅ Plot saved to {save_path}")
    plt.show()

def run_lsfalo_get_modularities_hybrid(
    N=5,
    sample_ratio=None,          # si None => SAMPLE_RATIO global
    enrich=False,
    missing_mode='none',
    baseline_mode='alpha',
    normalization_mode='partition'
):
    """
    Exécute N fois LSFALO, recalcule les communautés et la modularité hybride,
    retourne moyenne et écart-type de Q par couche.
    """
    if sample_ratio is None:
        sample_ratio = SAMPLE_RATIO

    all_modularities = []
    for run in range(N):
        print(f"\n🎬 Run {run+1}/{N} (baseline={baseline_mode}, missing={missing_mode}, "
              f"norm={normalization_mode}, sampling_mode={SAMPLING_MODE}, "
              f"ratio={sample_ratio}, use_sampling={USE_CLIQUE_SAMPLING})")
        # 1) cliques avec sampling
        L3 = parse_cliques_with_min_size(
            file_path,
            k=4,
            use_sampling=USE_CLIQUE_SAMPLING,
            sampling_mode=SAMPLING_MODE,
            sample_ratio=sample_ratio,
            seed=None
        )
        # 2) treillis & communautés (avec profondeur max)
        Lattice, max_level, LS = build_galois_lattice_from_mcls(L3, max_depth=MAX_LATTICE_DEPTH)
        temporal_communities = detect_temporal_communities(Lattice, max_level, LS, c=2)
        temporal_communities_filtered = filter_small_communities(temporal_communities, min_size=3)

        if enrich:
            print("ℹ️ Enrichment enabled (old global adjacency version, indépendant de missing_mode).")
            _, all_nodes_from_stream = parse_link_stream(linkstream_file)
            temporal_communities_filtered = enrich_core_communities_by_temporal_adjacency(
                temporal_communities_filtered, linkstream_file, all_nodes_from_stream
            )
        else:
            print("🚫 Enrichment disabled.")

        modularities = []
        for k_layer in range(len(temporal_communities_filtered)):
            Q = compute_modularity_hybrid_partition_independentN(
                linkstream_file,
                temporal_communities_filtered[k_layer],
                missing_mode=missing_mode,
                baseline_mode=baseline_mode,
                normalization_mode=normalization_mode
            )
            modularities.append(Q)
        all_modularities.append(modularities)

    max_layers = max(len(m) for m in all_modularities)
    for mod in all_modularities:
        while len(mod) < max_layers:
            mod.append(0.0)

    all_mod_np = np.array(all_modularities)
    layer_means = np.mean(all_mod_np, axis=0)
    layer_stds  = np.std(all_mod_np, axis=0)

    for i, (mean, std) in enumerate(zip(layer_means, layer_stds)):
        print(f"📊 Layer {i}: Moyenne Q = {mean:.4f} ± {std:.4f}")

    return layer_means.tolist(), layer_stds.tolist()

# 🔥 helper pour Q(layer) d’un mode donné (sans répétition)
def compute_Q_per_layer_once(
    temporal_communities_filtered,
    linkstream_file,
    missing_mode,
    baseline_mode,
    normalization_mode='partition'
):
    Qs = []
    for k_layer in range(len(temporal_communities_filtered)):
        Q = compute_modularity_hybrid_partition_independentN(
            linkstream_file,
            temporal_communities_filtered[k_layer],
            missing_mode=missing_mode,
            baseline_mode=baseline_mode,
            normalization_mode=normalization_mode
        )
        Qs.append(Q)
    return Qs

# 🔥 nouveau : plot multi-baselines pour un missing_mode donné ET un mode de normalisation
def plot_hybrid_all_baselines_for_missing_mode(
    temporal_communities_filtered,
    linkstream_file,
    baseline_modes,
    missing_mode,
    normalization_mode='partition',
    save_path=None
):
    plt.figure(figsize=(8, 5))
    x = range(len(temporal_communities_filtered))
    colors = {
        'alpha': 'b',
        'one': 'g',
        'alpha_max': 'r',
        'sqrt_pair': 'm'
    }
    for bmode in baseline_modes:
        Qs = compute_Q_per_layer_once(
            temporal_communities_filtered,
            linkstream_file,
            missing_mode=missing_mode,
            baseline_mode=bmode,
            normalization_mode=normalization_mode
        )
        c = colors.get(bmode, None)
        plt.plot(x, Qs, marker='o', label=f"baseline={bmode}", color=c)

    plt.xlabel("Layer")
    plt.ylabel("Modularity $Q_{LS}^{\\text{hyb}}$")
    plt.title(f"Hybrid modularity – missing={missing_mode}, norm={normalization_mode}")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()

    if save_path:
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path, dpi=300)
        print(f"✅ Hybrid plot saved to {save_path}")

    plt.show()
    plt.close()



# 8.4 Écriture des communautés best en LSCPM
def write_communities_to_file(communities, output_file):
    with open(output_file, "w") as f:
        for community_id, community in enumerate(communities, start=1):
            f.write(f"{community_id} : ")
            parts = []
            for node, intervals in community["temporal_vertices"].items():
                iv = [(b,e) for (b,e) in intervals if e > b]
                intervals_str = ", ".join(f"{b} {e}" for b, e in iv) if iv else ""
                parts.append(f"{node} - {intervals_str}")
            f.write(" ; ".join(parts) + "\n")
    print(f"Communities have been written to {output_file}")


if RUN_LSFALO_PIPELINE:
    # ================== 8) Pipeline principal ==================
    # 8.1 Charger cliques -> treillis -> communautés
    L3 = parse_cliques_with_min_size(
        file_path,
        k=4,
        use_sampling=USE_CLIQUE_SAMPLING,
        sampling_mode=SAMPLING_MODE,
        sample_ratio=SAMPLE_RATIO,
        seed=None
    )
    Lattice, max_level, LS = build_galois_lattice_from_mcls(L3, max_depth=MAX_LATTICE_DEPTH)
    temporal_communities = detect_temporal_communities(Lattice, max_level, LS, c=2)
    temporal_communities_filtered = filter_small_communities(temporal_communities, min_size=3)

    # Descriptions textuelles des baselines pour les prints
    baseline_descriptions = {
        'alpha':     "B_ℓ^{uv} = α(C_ℓ)/|T| (baseline local, span temporel de la communauté)",
        'one':       "B_ℓ^{uv} = 1 (Potts uniforme, très exigeant)",
        'alpha_max': "B_ℓ^{uv} = α_max/|T| (même constante pour toutes les communautés du layer)",
        'sqrt_pair': "B_ℓ^{uv} = √(|I_u(C_ℓ)|·|I_v(C_ℓ)|)/|T| (baseline par paire)"
    }

    missing_descriptions = {
        'none':          "aucun ajout de nœuds manquants",
        'empty':         "nœuds manquants ajoutés avec intervalles vides",
        'incident':      "nœuds manquants ajoutés avec intervalles incidents (union des liens)",
        'adjacency':     "nœuds manquants attachés à la communauté où ils ont le plus de co-présence temporelle",
        'attach_weight': "nœuds manquants attachés à la communauté avec plus fort poids d'interaction global",
        'attach_Q':      "nœuds manquants attachés à la communauté la plus bénéfique pour Q (approx.)"
    }

    baseline_modes      = ['alpha', 'one', 'alpha_max', 'sqrt_pair']
    missing_modes       = ['none', 'empty', 'incident', 'adjacency', 'attach_weight', 'attach_Q']
    normalization_modes = ['partition', 'global']

    # 8.2 Afficher Q par couche pour TOUS les modes
    for norm_mode in normalization_modes:
        print("\n" + "#"*90)
        print(f"### NORMALISATION : {norm_mode}")
        print("#"*90)
        for bmode in baseline_modes:
            print("\n" + "="*80)
            print(f"BASELINE: {bmode}")
            print(f"   -> {baseline_descriptions[bmode]}")
            for mmode in missing_modes:
                print("\n" + "-"*60)
                print(f"missing_mode = {mmode} ({missing_descriptions[mmode]})")
                results_mode, best_mode = compute_modularity_for_all_layers_hybrid(
                    linkstream_file,
                    temporal_communities_filtered,
                    missing_mode=mmode,
                    baseline_mode=bmode,
                    normalization_mode=norm_mode
                )
                for entry in results_mode:
                    print(f"[norm={norm_mode}] Layer {entry['layer']}: Q = {entry['modularity']:.4f}")
                print(f"[norm={norm_mode}] Best layer: {best_mode['layer']} with Q = {best_mode['modularity']:.4f}")

    # 8.3 Choisir un mode pour écrire + F1 LSCPM classique etc. (si tu veux)
    chosen_missing_mode  = 'adjacency'
    chosen_baseline_mode = 'alpha'
    chosen_norm_mode     = 'global'

    results, best = compute_modularity_for_all_layers_hybrid(
        linkstream_file,
        temporal_communities_filtered,
        missing_mode=chosen_missing_mode,
        baseline_mode=chosen_baseline_mode,
        normalization_mode=chosen_norm_mode
    )

    print(f"\nAll Layers' Communities and Modularities "
          f"(HYBRID, missing_mode={chosen_missing_mode}, baseline_mode={chosen_baseline_mode}, "
          f"norm={chosen_norm_mode}):")
    for entry in results:
        print(f"Layer {entry['layer']}: Modularity: {entry['modularity']:.4f}")

    print("\nBest Community (HYBRID):")
    print(f"Layer: {best['layer']}")
    print(f"Modularity: {best['modularity']:.4f}")
    print("Community:", best['community'])

    # 8.4 Écriture des communautés best en LSCPM
    LSFALOCommunities = "LSFALOCommunities.txt"
    write_communities_to_file(best['community'], LSFALOCommunities)




# 8.5 F1 bidirectionnel (LSCPM classique, déjà existant)
def parse_lscpm_community_file(file_path):
    communities = []
    with open(file_path, 'r') as file:
        for line in file:
            line = line.strip()
            if not line:
                continue
            community_id, data = line.split(":", 1)
            community_data = data.split(";")
            community = {'id': int(community_id), 'nodes': {}}
            for segment in community_data:
                segment = segment.strip()
                m = re.match(r"(\d+)\s*-\s*((?:\d+\s+\d+)(?:,\s*\d+\s+\d+)*)?", segment)
                if not m:
                    continue
                node = int(m.group(1))
                if m.group(2):
                    intervals = [
                        tuple(map(int, iv.split()))
                        for iv in m.group(2).split(",")
                    ]
                else:
                    intervals = []
                community['nodes'][node] = intervals
            communities.append(community)
    return communities

def compute_temporal_cardinality(community):
    return sum(e - b for iv in community.values() for (b, e) in iv)

def compute_intersection_temporal_cardinality(c1, c2):
    inter = 0
    for node in c1:
        if node in c2:
            for (b1,e1) in c1[node]:
                for (b2,e2) in c2[node]:
                    s, t = max(b1,b2), min(e1,e2)
                    if s < t:
                        inter += (t - s)
    return inter

def compute_f1_score_ls(c1, c2):
    inter = compute_intersection_temporal_cardinality(c1, c2)
    if inter == 0:
        return 0.0
    p = inter / max(compute_temporal_cardinality(c2), 1)
    r = inter / max(compute_temporal_cardinality(c1), 1)
    return 2*p*r/(p+r)

def compute_bidirectional_f1_score_ls(ground_truth_file, detected_file):
    gt  = parse_lscpm_community_file(ground_truth_file)
    det = parse_lscpm_community_file(detected_file)
    if len(det) == 0:
        print(f"Aucune communauté détectée dans {detected_file}. F1-score fixé à 0.")
        return 0.0
    avg_gt2det = np.mean([
        max(compute_f1_score_ls(g['nodes'], d['nodes']) for d in det)
        for g in gt
    ])
    avg_det2gt = np.mean([
        max(compute_f1_score_ls(d['nodes'], g['nodes']) for g in gt)
        for d in det
    ])
    return 0.5*(avg_gt2det + avg_det2gt)

if RUN_LSFALO_PLOTS:
    output_dir = "/home/mwaffo01/Desktop/PythonProjects3/HS11_Modularity"
    os.makedirs(output_dir, exist_ok=True)

    for norm_mode in normalization_modes:
        for mmode in missing_modes:
            save_path = os.path.join(
                output_dir,
                f"hybrid_modularity_{mmode}_all_baselines_norm_{norm_mode}.png"
            )
            print(f"\n📈 Plot hybrid modularity for missing_mode={mmode}, norm={norm_mode} ...")
            plot_hybrid_all_baselines_for_missing_mode(
                temporal_communities_filtered,
                linkstream_file,
                baseline_modes=baseline_modes,
                missing_mode=mmode,
                normalization_mode=norm_mode,
                save_path=save_path
            )



# ======================================================
# 9) F1-score temporel (F1_LS) pour link streams
# ======================================================

def interval_length(interval):
    """Retourne la longueur d'un intervalle (b,e)."""
    b, e = interval
    return max(0, e - b)

def intersect_intervals(I, J):
    """
    Intersection de deux intervalles (b1,e1) et (b2,e2).
    Retourne la longueur de l'intersection.
    """
    b1, e1 = I
    b2, e2 = J
    b = max(b1, b2)
    e = min(e1, e2)
    return max(0, e - b)

def temporal_size(comm):
    """
    Taille temporelle |C|_T d'une communauté 'comm':
    comm["temporal_vertices"][u] = liste d'intervalles [(b,e),...]
    """
    size = 0
    for u, intervals in comm["temporal_vertices"].items():
        for (b, e) in intervals:
            size += interval_length((b, e))
    return size

def temporal_intersection(comm1, comm2):
    """
    Taille temporelle de l'intersection |C1 ∩ C2|_T.
    On somme, pour chaque u commun, les intersections des intervalles.
    """
    tv1 = comm1["temporal_vertices"]
    tv2 = comm2["temporal_vertices"]

    common_nodes = set(tv1.keys()) & set(tv2.keys())
    inter_size = 0

    for u in common_nodes:
        intervals1 = tv1[u]
        intervals2 = tv2[u]
        for I in intervals1:
            for J in intervals2:
                inter_size += intersect_intervals(I, J)
    return inter_size

def f1_ls_between_two(comm_gt, comm_det):
    """
    F1_{LS} entre deux communautés temporelles :
    - comm_gt : ground-truth community
    - comm_det : detected community
    """
    size_gt = temporal_size(comm_gt)
    size_det = temporal_size(comm_det)

    if size_gt == 0 or size_det == 0:
        return 0.0

    inter = temporal_intersection(comm_gt, comm_det)
    if inter == 0:
        return 0.0

    prec = inter / size_det
    rec  = inter / size_gt

    if prec + rec == 0:
        return 0.0

    return 2 * prec * rec / (prec + rec)

def tilde_f1_ls(ground_truth_comms, detected_comms):
    """
    Calcule \tilde{F1}_{LS}(C, C') entre :
      - ground_truth_comms : liste de communautés vraies
      - detected_comms     : liste de communautés détectées

    Chaque communauté est un dict {"id", "nodes", "temporal_vertices"}.
    """
    if not ground_truth_comms and not detected_comms:
        return 1.0  # trivial cas vide = parfait
    if not ground_truth_comms or not detected_comms:
        return 0.0

    # ----- alpha(C, C') : pour chaque C_i (GT), meilleur match dans Det -----
    alpha_sum = 0.0
    for C_i in ground_truth_comms:
        best = 0.0
        for Cj in detected_comms:
            f1 = f1_ls_between_two(C_i, Cj)
            if f1 > best:
                best = f1
        alpha_sum += best
    alpha = alpha_sum / len(ground_truth_comms)

    # ----- beta(C, C') : pour chaque C'_j (Det), meilleur match dans GT -----
    beta_sum = 0.0
    for Cj in detected_comms:
        best = 0.0
        for C_i in ground_truth_comms:
            f1 = f1_ls_between_two(C_i, Cj)
            if f1 > best:
                best = f1
        beta_sum += best
    beta = beta_sum / len(detected_comms)

    # ----- moyenne bidirectionnelle -----
    return 0.5 * (alpha + beta)

def convert_layer_to_interval_format(layer):
    """
    Convertit un layer de communautés détectées (format interne)
    en liste de communautés au format attendu par tilde_f1_ls.
    """
    converted = []
    for idx, comm in enumerate(layer):
        converted.append({
            "id": idx,
            "nodes": list(comm.get("nodes", [])),
            "temporal_vertices": {
                int(u): [(int(b), int(e)) for (b, e) in intervals]
                for u, intervals in comm.get("temporal_vertices", {}).items()
            }
        })
    return converted

def compute_f1_for_all_layers(
    all_layers,
    ground_truth_comms,
    linkstream_file,
    missing_mode='none',
    baseline_mode_for_attach='alpha',
    normalization_mode_for_attach='partition'
):
    """
    Calcule \tilde{F1}_{LS} pour chaque layer de communautés et retourne
    la liste des scores + le meilleur layer.

    missing_mode :
      - 'none'
      - 'empty'
      - 'incident'
      - 'adjacency'
      - 'attach_weight'
      - 'attach_Q'
    """
    results = []
    for k_layer, layer in enumerate(all_layers):
        # 1) enrichit la couche selon le missing_mode (comme pour Q)
        enriched_layer = enrich_layer_for_missing_mode_F1(
            layer,
            linkstream_file,
            missing_mode=missing_mode,
            baseline_mode_for_attach=baseline_mode_for_attach,
            normalization_mode_for_attach=normalization_mode_for_attach
        )

        # 2) conversion au format attendu par tilde_f1_ls
        detected_comms = convert_layer_to_interval_format(enriched_layer)

        # 3) F1 entre GT et communautés détectées (enrichies)
        score = tilde_f1_ls(ground_truth_comms, detected_comms)

        results.append({
            'layer': k_layer,
            'detected': enriched_layer,
            'f1': score
        })
    best = max(results, key=lambda x: x['f1']) if results else None
    return results, best

def plot_f1_per_layer_with_std(
    layer_means,
    layer_stds,
    title="Temporal F1-score",
    save_path=None
):
    x = range(len(layer_means))
    plt.figure(figsize=(8, 5))
    plt.plot(x, layer_means, label="F1_LS")
    lower = [m - s for m, s in zip(layer_means, layer_stds)]
    upper = [m + s for m, s in zip(layer_means, layer_stds)]
    plt.fill_between(x, lower, upper, alpha=0.2)

    plt.xlabel("Layer")
    plt.ylabel("$\\tilde{F1}_{LS}$")
    plt.title(title)
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    if save_path:
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path, dpi=300)
        print(f"✅ F1 plot saved to {save_path}")
    plt.show()
    plt.close()



def run_lsfalo_get_f1_random(
    ground_truth_comms,
    N=5,
    sample_ratio=None,
    missing_mode='none',
    baseline_mode_for_attach='alpha',
    normalization_mode_for_attach='partition',
    enrich=False
):
    """
    Exécute N fois LSFALO, recalcule les communautés et le F1_LS,
    retourne moyenne et écart-type du F1 par couche.
    """
    if sample_ratio is None:
        sample_ratio = SAMPLE_RATIO

    all_f1 = []
    for run in range(N):
        print(
            f"\n🎬 [F1] Run {run+1}/{N}  "
            f"(sample_ratio={sample_ratio}, sampling_mode={SAMPLING_MODE}, "
            f"missing_mode={missing_mode})"
        )

        # 1) cliques avec sampling global
        L3 = parse_cliques_with_min_size(
            file_path,
            k=4,
            use_sampling=USE_CLIQUE_SAMPLING,
            sampling_mode=SAMPLING_MODE,
            sample_ratio=sample_ratio,
            seed=None
        )

        # 2) treillis & communautés (profondeur limitée par MAX_LATTICE_DEPTH)
        Lattice, max_level, LS = build_galois_lattice_from_mcls(
            L3,
            max_depth=MAX_LATTICE_DEPTH
        )
        temporal_communities = detect_temporal_communities(Lattice, max_level, LS, c=2)
        temporal_communities_filtered = filter_small_communities(temporal_communities, min_size=3)

        if enrich:
            print("ℹ️ [F1] Enrichment enabled (core adjacency).")
            edges_by_pair, all_nodes, _ = parse_link_stream_edges(linkstream_file)
            temporal_communities_filtered = enrich_core_communities_by_temporal_adjacency(
                temporal_communities_filtered, linkstream_file, all_nodes
            )
        else:
            print("🚫 [F1] Enrichment disabled (core adjacency).")

        f1_values = []
        for k_layer in range(len(temporal_communities_filtered)):
            enriched_layer = enrich_layer_for_missing_mode_F1(
                temporal_communities_filtered[k_layer],
                linkstream_file,
                missing_mode=missing_mode,
                baseline_mode_for_attach=baseline_mode_for_attach,
                normalization_mode_for_attach=normalization_mode_for_attach
            )
            detected_comms = convert_layer_to_interval_format(enriched_layer)
            score = tilde_f1_ls(ground_truth_comms, detected_comms)
            f1_values.append(score)

        all_f1.append(f1_values)

    # padding si nombre de layers varie entre runs
    max_layers = max(len(v) for v in all_f1)
    for vals in all_f1:
        while len(vals) < max_layers:
            vals.append(0.0)

    all_f1_np = np.array(all_f1)
    layer_means = np.mean(all_f1_np, axis=0)
    layer_stds  = np.std(all_f1_np, axis=0)

    for i, (mean, std) in enumerate(zip(layer_means, layer_stds)):
        print(f"📊 [F1] Layer {i}: Moyenne F1 = {mean:.4f} ± {std:.4f}")

    return layer_means.tolist(), layer_stds.tolist()

# Petit helper : convertir un fichier LSCPM GT en format F1/NMI
def parse_lscpm_file_to_temporal_comms(file_path):
    """
    Utilise parse_lscpm_community_file et renvoie une liste de communautés
    au format {id, nodes, temporal_vertices}.
    """
    raw = parse_lscpm_community_file(file_path)
    out = []
    for c in raw:
        tv = {
            int(u): [(int(b), int(e)) for (b, e) in ivs]
            for u, ivs in c['nodes'].items()
        }
        out.append({
            "id": c['id'],
            "nodes": list(tv.keys()),
            "temporal_vertices": tv
        })
    return out


# ======================================================
# 10) NMI temporelle (NMI_max_LS) pour link streams
# ======================================================

def merge_intervals_LSNMI(intervals):
    """
    intervals : liste de (b,e)
    Retourne une liste d'intervalles disjoints fusionnés, triés.
    """
    if not intervals:
        return []
    intervals = sorted(intervals, key=lambda x: x[0])
    merged = []
    cur_b, cur_e = intervals[0]
    for b, e in intervals[1:]:
        if b <= cur_e:
            cur_e = max(cur_e, e)
        else:
            merged.append((cur_b, cur_e))
            cur_b, cur_e = b, e
    merged.append((cur_b, cur_e))
    return merged

def total_length_LSNMI(intervals):
    """Somme des longueurs |I| pour une liste d'intervalles (b,e)."""
    return sum(e - b for (b, e) in intervals)

def intersection_length(intervals1, intervals2):
    """
    Longueur totale de l'intersection entre deux listes d'intervalles.
    """
    if not intervals1 or not intervals2:
        return 0
    i, j = 0, 0
    inter = 0
    while i < len(intervals1) and j < len(intervals2):
        b1, e1 = intervals1[i]
        b2, e2 = intervals2[j]
        b = max(b1, b2)
        e = min(e1, e2)
        if e > b:
            inter += (e - b)
        if e1 < e2:
            i += 1
        else:
            j += 1
    return inter

def h_T_LSNMI(w, W):
    """
    Version temporelle de h(w,W) : - w log(w/W).
    Si w=0 → 0.
    """
    if w <= 0 or W <= 0:
        return 0.0
    p = w / W
    return - w * math.log(p)

def build_global_temporal_universe_LSNMI(cover1, cover2):
    """
    Construit l'univers temporel global :
    - pour chaque nœud u : union des intervalles où u est dans AU MOINS UNE communauté
      de cover1 OU cover2
    - retourne:
        all_intervals[u] : liste d'intervalles disjoints
        W_global          : somme_u |all_intervals[u]|
        all_nodes         : ensemble de tous les nœuds vus
    """
    per_node = defaultdict(list)

    for cover in (cover1, cover2):
        for comm in cover:
            tv = comm["temporal_vertices"]
            for u, ivals in tv.items():
                per_node[u].extend(ivals)

    all_intervals = {}
    W_global = 0
    for u, ivals in per_node.items():
        merged = merge_intervals_LSNMI(ivals)
        all_intervals[u] = merged
        W_global += total_length_LSNMI(merged)

    all_nodes = set(all_intervals.keys())
    return all_intervals, W_global, all_nodes

def pair_volumes_temporal_LSNMI(Ci, Cj, all_intervals, W_global):
    """
    Calcule les volumes temporels (w00,w01,w10,w11) pour une paire (Ci,Cj).

    Ci, Cj : communautés temporelles au format:
        {
          "id": ...,
          "nodes": [...],
          "temporal_vertices": {u: [(b,e), ...]}
        }
    """
    tv_i = Ci["temporal_vertices"]
    tv_j = Cj["temporal_vertices"]

    w00 = w01 = w10 = w11 = 0.0

    for u, A_u in all_intervals.items():
        I_u = tv_i.get(u, [])
        J_u = tv_j.get(u, [])

        lenA = total_length_LSNMI(A_u)
        lenI = total_length_LSNMI(I_u)
        lenJ = total_length_LSNMI(J_u)
        interIJ = intersection_length(I_u, J_u)

        w11 += interIJ
        w10 += max(0.0, lenI - interIJ)
        w01 += max(0.0, lenJ - interIJ)

        unionIJ = lenI + lenJ - interIJ
        w00 += max(0.0, lenA - unionIJ)

    return w00, w01, w10, w11

def conditional_entropy_temporal_LSNMI(a, b, c, d, W):
    """
    Retourne H_T^*(Ci|Cj) et H_T(Ci), avec:
      a = w00, b = w01, c = w10, d = w11

    H_T(Ci|Cj) = h(a)+h(b)+h(c)+h(d) - h(b+d) - h(a+c)
    Test anti-complément :
        si h(a)+h(d) >= h(b)+h(c) → on garde H_T(Ci|Cj)
        sinon → H_T^* = H_T(Ci) = h(c+d) + h(a+b)
    """
    term_all = h_T_LSNMI(a, W) + h_T_LSNMI(b, W) + h_T_LSNMI(c, W) + h_T_LSNMI(d, W)
    term_bd  = h_T_LSNMI(b + d, W)
    term_ac  = h_T_LSNMI(a + c, W)
    H_cond   = term_all - term_bd - term_ac

    vol_1 = c + d
    vol_0 = a + b
    H_ci  = h_T_LSNMI(vol_1, W) + h_T_LSNMI(vol_0, W)

    left  = h_T_LSNMI(a, W) + h_T_LSNMI(d, W)
    right = h_T_LSNMI(b, W) + h_T_LSNMI(c, W)

    if left >= right:
        return H_cond, H_ci
    else:
        return H_ci, H_ci

def compute_cover_entropies_LSNMI(cover, all_intervals, W_global):
    """
    Pour chaque communauté C_i dans cover, calcule son entropie H_T(C_i)
    (sans condition) et retourne :
      - H_cover = somme_i H_T(C_i)
      - vol_Ci   : dict {id_i : volume_total_1_i}   (pour info)
    """
    vol_Ci = {}
    H_cover = 0.0

    for comm in cover:
        cid = comm["id"]
        tv = comm["temporal_vertices"]

        vol_1 = 0.0
        for u, ivals in tv.items():
            vol_1 += total_length_LSNMI(ivals)
        vol_0 = max(0.0, W_global - vol_1)

        H_ci = h_T_LSNMI(vol_1, W_global) + h_T_LSNMI(vol_0, W_global)

        vol_Ci[cid] = vol_1
        H_cover += H_ci

    return H_cover, vol_Ci

def nmi_max_temporal_LSNMI(cover_true, cover_pred):
    """
    Calcule la NMI_max (version McDaid et al.) adaptée au cas des
    communautés temporelles à intervalles.
    """
    if not cover_true or not cover_pred:
        return 0.0, {"H_true": 0.0, "H_pred": 0.0, "I": 0.0}

    all_intervals, W_global, all_nodes = build_global_temporal_universe_LSNMI(
        cover_true, cover_pred
    )

    if W_global <= 0:
        return 0.0, {"H_true": 0.0, "H_pred": 0.0, "I": 0.0}

    H_true, _ = compute_cover_entropies_LSNMI(cover_true, all_intervals, W_global)
    H_pred, _ = compute_cover_entropies_LSNMI(cover_pred, all_intervals, W_global)

    # H_true_given_pred
    H_true_given_pred = 0.0
    for Ci in cover_true:
        best_H = None
        for Cj in cover_pred:
            a, b, c, d = pair_volumes_temporal_LSNMI(Ci, Cj, all_intervals, W_global)
            H_ij, _ = conditional_entropy_temporal_LSNMI(a, b, c, d, W_global)
            if best_H is None or H_ij < best_H:
                best_H = H_ij
        H_true_given_pred += (best_H if best_H is not None else 0.0)

    # H_pred_given_true
    H_pred_given_true = 0.0
    for Cj in cover_pred:
        best_H = None
        for Ci in cover_true:
            a, b, c, d = pair_volumes_temporal_LSNMI(Cj, Ci, all_intervals, W_global)
            H_ji, _ = conditional_entropy_temporal_LSNMI(a, b, c, d, W_global)
            if best_H is None or H_ji < best_H:
                best_H = H_ji
        H_pred_given_true += (best_H if best_H is not None else 0.0)

    I_val = 0.5 * ((H_true - H_true_given_pred) + (H_pred - H_pred_given_true))
    H_max = max(H_true, H_pred)
    if H_max <= 0:
        nmi = 0.0
    else:
        nmi = I_val / H_max

    info = {
        "H_true": H_true,
        "H_pred": H_pred,
        "H_true_given_pred": H_true_given_pred,
        "H_pred_given_true": H_pred_given_true,
        "I": I_val,
        "W_global": W_global,
    }

    return nmi, info

def compute_nmi_for_all_layers_LSNMI(
    all_layers,
    ground_truth_comms,
    linkstream_file,
    missing_mode='none',
    baseline_mode_for_attach='alpha',
    normalization_mode_for_attach='partition'
):
    """
    Calcule NMI_max_LS pour chaque layer et retourne la liste des scores + best layer.
    """
    results = []
    for k_layer, layer in enumerate(all_layers):
        enriched_layer = enrich_layer_for_missing_mode_F1(
            layer,
            linkstream_file,
            missing_mode=missing_mode,
            baseline_mode_for_attach=baseline_mode_for_attach,
            normalization_mode_for_attach=normalization_mode_for_attach
        )
        detected_cover = convert_layer_to_interval_format(enriched_layer)
        nmi_val, info = nmi_max_temporal_LSNMI(ground_truth_comms, detected_cover)
        results.append({
            'layer': k_layer,
            'detected': enriched_layer,
            'nmi': nmi_val,
            'info': info
        })
    best = max(results, key=lambda x: x['nmi']) if results else None
    return results, best

def plot_nmi_per_layer_with_std_LSNMI(
    layer_means,
    layer_stds,
    title="Temporal NMI_max",
    save_path=None
):
    x = range(len(layer_means))
    plt.figure(figsize=(8, 5))
    plt.plot(x, layer_means, label="NMI_max_LS")
    lower = [m - s for m, s in zip(layer_means, layer_stds)]
    upper = [m + s for m, s in zip(layer_means, layer_stds)]
    plt.fill_between(x, lower, upper, alpha=0.2)

    plt.xlabel("Layer")
    plt.ylabel("NMI_max (temporelle)")
    plt.title(title)
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    if save_path:
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path, dpi=300)
        print(f"✅ NMI plot saved to {save_path}")
    plt.show()
    plt.close()


#def run_lsfalo_get_nmi_random(
#    ground_truth_comms,
#    N=5,
#    sample_ratio=None,
#    missing_mode='none',
#    baseline_mode_for_attach='alpha',
#    normalization_mode_for_attach='partition',
#    enrich=False
#):
    
def run_lsfalo_get_nmi_random(
    ground_truth_comms,
    N=5,
    sample_ratio=SAMPLE_RATIO,
    missing_mode='none',
    baseline_mode_for_attach='alpha',
    normalization_mode_for_attach='global',
    enrich=False
):

    """
    Exécute N fois LSFALO, recalcule les communautés et la NMI_max_LS,
    retourne moyenne et écart-type de la NMI par couche.
    """
    if sample_ratio is None:
        sample_ratio = SAMPLE_RATIO

    all_nmi = []
    for run in range(N):
        print(
            f"\n🎬 [NMI] Run {run+1}/{N}  "
            f"(sample_ratio={sample_ratio}, sampling_mode={SAMPLING_MODE}, "
            f"missing_mode={missing_mode})"
        )

        # 1) cliques avec sampling global
        L3 = parse_cliques_with_min_size(
            file_path,
            k=4,
            use_sampling=USE_CLIQUE_SAMPLING,
            sampling_mode=SAMPLING_MODE,
            sample_ratio=sample_ratio,
            seed=None
        )

        # 2) treillis & communautés
        Lattice, max_level, LS = build_galois_lattice_from_mcls(
            L3,
            max_depth=MAX_LATTICE_DEPTH
        )
        temporal_communities = detect_temporal_communities(Lattice, max_level, LS, c=2)
        temporal_communities_filtered = filter_small_communities(temporal_communities, min_size=3)

        if enrich:
            print("ℹ️ [NMI] Enrichment enabled (core adjacency).")
            edges_by_pair, all_nodes, _ = parse_link_stream_edges(linkstream_file)
            temporal_communities_filtered = enrich_core_communities_by_temporal_adjacency(
                temporal_communities_filtered, linkstream_file, all_nodes
            )
        else:
            print("🚫 [NMI] Enrichment disabled (core adjacency).")

        nmi_values = []
        for k_layer in range(len(temporal_communities_filtered)):
            enriched_layer = enrich_layer_for_missing_mode_F1(
                temporal_communities_filtered[k_layer],
                linkstream_file,
                missing_mode=missing_mode,
                baseline_mode_for_attach=baseline_mode_for_attach,
                normalization_mode_for_attach=normalization_mode_for_attach
            )
            detected_cover = convert_layer_to_interval_format(enriched_layer)
            nmi_val, info = nmi_max_temporal_LSNMI(ground_truth_comms, detected_cover)
            nmi_values.append(nmi_val)

        all_nmi.append(nmi_values)

    max_layers = max(len(v) for v in all_nmi)
    for vals in all_nmi:
        while len(vals) < max_layers:
            vals.append(0.0)

    all_nmi_np = np.array(all_nmi)
    layer_means = np.mean(all_nmi_np, axis=0)
    layer_stds  = np.std(all_nmi_np, axis=0)

    for i, (mean, std) in enumerate(zip(layer_means, layer_stds)):
        print(f"📊 [NMI] Layer {i}: Moyenne NMI = {mean:.4f} ± {std:.4f}")

    return layer_means.tolist(), layer_stds.tolist()








###############################################################################
# A) LSFALO – évaluation pour UN Δ (UN LS + son fichier de cliques + GT)
###############################################################################


def evaluate_lsfalo_for_one_delta(
    clique_file,
    linkstream_file,
    ground_truth_comms,
    missing_mode='adjacency',
    baseline_mode='alpha',
    normalization_mode='global',
    min_clique_size=4,
    min_comm_size=3
):
    """
    Lance LSFALO pour UN Δ fixé (un fichier de cliques + un LS) et calcule :
      - Q_LS^hyb par layer
      - F1_LS par layer
      - NMI_max_LS par layer

    + mesure des temps :
      - time_lattice   : build_galois_lattice_from_mcls
      - time_comm_eval : détection communautés + Q + F1 + NMI
      - time_total     : tout le pipeline LSFALO
    """
    print(f"\n[LSFALO] Évaluation pour :")
    print(f"   LS    = {linkstream_file}")
    print(f"   CLIQ  = {clique_file}")

    t_all_start = time.perf_counter()

    # 0) cliques (on peut mesurer si tu veux, mais tu m'as surtout demandé treillis + eval)
    L3 = parse_cliques_with_min_size(
        clique_file,
        k=min_clique_size,
        use_sampling=USE_CLIQUE_SAMPLING,
        sampling_mode=SAMPLING_MODE,
        sample_ratio=SAMPLE_RATIO,
        seed=None
    )

    # 1) Treillis
    t_lattice_start = time.perf_counter()
    Lattice, max_level, LS = build_galois_lattice_from_mcls(
        L3,
        max_depth=MAX_LATTICE_DEPTH
    )
    time_lattice = time.perf_counter() - t_lattice_start

    # 2) Communautés + Q / F1 / NMI
    t_comm_eval_start = time.perf_counter()

    temporal_communities = detect_temporal_communities(
        Lattice,
        max_level,
        LS,
        c=2
    )
    temporal_communities_filtered = filter_small_communities(
        temporal_communities,
        min_size=min_comm_size
    )

    # 2.1) Modularity Q_LS^hyb
    mod_results, best_mod = compute_modularity_for_all_layers_hybrid(
        linkstream_file,
        temporal_communities_filtered,
        missing_mode=missing_mode,
        baseline_mode=baseline_mode,
        normalization_mode=normalization_mode
    )
    Q_per_layer = [entry["modularity"] for entry in mod_results]

    # 2.2) F1_LS
    if ground_truth_comms:
        f1_results, best_f1 = compute_f1_for_all_layers(
            temporal_communities_filtered,
            ground_truth_comms,
            linkstream_file,
            missing_mode=missing_mode,
            baseline_mode_for_attach=baseline_mode,
            normalization_mode_for_attach=normalization_mode
        )
        F1_per_layer   = [entry["f1"] for entry in f1_results]
        best_F1_layer  = best_f1["layer"]
        best_F1_val    = best_f1["f1"]
    else:
        F1_per_layer   = [0.0 for _ in Q_per_layer]
        best_F1_layer  = None
        best_F1_val    = 0.0

    # 2.3) NMI_max_LS
    if ground_truth_comms:
        nmi_results, best_nmi = compute_nmi_for_all_layers_LSNMI(
            temporal_communities_filtered,
            ground_truth_comms,
            linkstream_file,
            missing_mode=missing_mode,
            baseline_mode_for_attach=baseline_mode,
            normalization_mode_for_attach=normalization_mode
        )
        NMI_per_layer  = [entry["nmi"] for entry in nmi_results]
        best_NMI_layer = best_nmi["layer"]
        best_NMI_val   = best_nmi["nmi"]
    else:
        NMI_per_layer  = [0.0 for _ in Q_per_layer]
        best_NMI_layer = None
        best_NMI_val   = 0.0

    time_comm_eval = time.perf_counter() - t_comm_eval_start
    time_total     = time.perf_counter() - t_all_start

    print(f"[LSFALO] Temps treillis       = {time_lattice:.4f} s")
    print(f"[LSFALO] Temps comm+metrics   = {time_comm_eval:.4f} s")
    print(f"[LSFALO] Temps total pipeline = {time_total:.4f} s")

    out = {
        "Q_per_layer": Q_per_layer,
        "best_Q_layer": best_mod["layer"],
        "best_Q_val": best_mod["modularity"],
        "F1_per_layer": F1_per_layer,
        "best_F1_layer": best_F1_layer,
        "best_F1_val": best_F1_val,
        "NMI_per_layer": NMI_per_layer,
        "best_NMI_layer": best_NMI_layer,
        "best_NMI_val": best_NMI_val,
        # 🕒 timings
        "time_lattice": time_lattice,
        "time_comm_eval": time_comm_eval,
        "time_total": time_total,
    }
    return out



def write_lsfalo_results_for_delta(
    dataset_name,
    delta,
    linkstream_file,
    gt_file,
    clique_file,
    eval_res,
    output_dir
):
    """
    Écrit les résultats LSFALO (Q, F1, NMI par layer) dans :
        <dataset>_LSFALO_results_Delta_<delta>.txt
    """
    os.makedirs(output_dir, exist_ok=True)
    out_file = os.path.join(
        output_dir,
        f"{dataset_name}_LSFALO_results_Delta_{delta}.txt"
    )

    Q  = eval_res["Q_per_layer"]
    F1 = eval_res["F1_per_layer"]
    NMI = eval_res["NMI_per_layer"]

    with open(out_file, "w") as f:
        f.write(f"# Dataset      : {dataset_name}\n")
        f.write(f"# Delta        : {delta}\n")
        f.write(f"# Linkstream   : {linkstream_file}\n")
        f.write(f"# GT file      : {gt_file}\n")
        f.write(f"# Clique file  : {clique_file}\n")
        f.write("#\n")
        f.write("# LSFALO results per layer\n")
        f.write("# layer\tQ_LS_hyb\tF1_LS\tNMI_max_LS\n")
        for layer_idx in range(len(Q)):
            f.write(f"{layer_idx}\t{Q[layer_idx]:.6f}\t{F1[layer_idx]:.6f}\t{NMI[layer_idx]:.6f}\n")

        f.write("\n# Best layers:\n")
        f.write(f"# Q   : layer={eval_res['best_Q_layer']}   value={eval_res['best_Q_val']:.6f}\n")
        if eval_res["best_F1_layer"] is not None:
            f.write(f"# F1  : layer={eval_res['best_F1_layer']} value={eval_res['best_F1_val']:.6f}\n")
        if eval_res["best_NMI_layer"] is not None:
            f.write(f"# NMI : layer={eval_res['best_NMI_layer']} value={eval_res['best_NMI_val']:.6f}\n")

    print(f"[LSFALO] Résultats écrits dans : {out_file}")
    return out_file




print(f"\n⏱️ Total execution time of LSFALO: {time.perf_counter() - lsfalo_total_start:.3f} s")


#RUN_LSFALO_PIPELINE = True




def parse_lscpm_output_to_layers(output_file):
    """
    Parse un fichier de sortie LSCPM de la forme :

        i : u - b e ; u' - b' e' ; ...

    et le convertit en un format compatible avec les fonctions LSFALO :

        all_layers = [layer0]
    avec
        layer0 = [
            {
                "nodes": [...],
                "temporal_vertices": {u: [(b,e), ...]}
            },
            ...
        ]
    """
    from collections import defaultdict

    layer0 = []

    with open(output_file, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if ":" not in line:
                continue

            # "id_comm : ..."
            left, right = line.split(":", 1)
            # id_comm = int(left.strip())  # si tu veux garder l'ID plus tard
            comm_blocks = right.strip()

            tv = defaultdict(list)
            nodes_in_comm = set()

            for bloc in comm_blocks.split(";"):
                bloc = bloc.strip()
                if not bloc:
                    continue
                if "-" not in bloc:
                    continue

                node_part, time_part = bloc.split("-", 1)
                u_str = node_part.strip()
                time_tokens = time_part.strip().split()
                if len(time_tokens) < 2:
                    continue

                b_str, e_str = time_tokens[:2]

                try:
                    u = int(u_str)
                    b = int(b_str)
                    e = int(e_str)
                except ValueError:
                    continue

                if e > b:
                    tv[u].append((b, e))
                    nodes_in_comm.add(u)

            if not nodes_in_comm:
                continue

            temporal_vertices = {
                u: merge_intervals(tv[u])
                for u in nodes_in_comm
            }

            comm = {
                "nodes": sorted(nodes_in_comm),
                "temporal_vertices": temporal_vertices
            }
            layer0.append(comm)

    return [layer0]


def run_lscpm_for_k(linkstream_file, k, output_dir=None):
    """
    Exécute LSCPM pour une taille de clique k :
      - (k-1)-cliques et k-cliques via LS_kCliques.py
      - détection de communautés via LS_CPM.py
      - parse en format 'layers' compatible avec les métriques LSFALO

    Retour :
        all_layers_k  : [layer0]  (layer0 = liste de communautés LSCPM)
        output_file   : chemin du fichier texte de communautés
    """
    if output_dir is None:
        output_dir = "LSCPM_results"
    os.makedirs(output_dir, exist_ok=True)

    output_file = os.path.join(output_dir, f"communities_LSCPM_k{k}.txt")

    command = (
        f"(python3 LS_kCliques.py '{linkstream_file}' {k-1}; "
        f" echo 'X'; "
        f" python3 LS_kCliques.py '{linkstream_file}' {k}) "
        f"| python3 LS_CPM.py {k} > {output_file}"
    )

    print(f"\n🚀 [LSCPM] Lancement pour k = {k}")
    start_k = time.perf_counter()
    try:
        run(command, shell=True, check=True)
    except CalledProcessError as e:
        print(f"❌ Erreur LSCPM pour k={k} : {e}")
        return None, None

    dt_k = time.perf_counter() - start_k
    print(f"✅ [LSCPM] Terminé pour k={k} en {dt_k:.4f}s, output = {output_file}")

    all_layers_k = parse_lscpm_output_to_layers(output_file)
    if not all_layers_k or not all_layers_k[0]:
        print(f"⚠️ Aucune communauté détectée pour k={k} (LSCPM).")

    return all_layers_k, output_file


def lscpm_build_all_layers_for_k_values(
    k_values,
    linkstream_file,
    output_dir="LSCPM_results"
):
    """
    Exécute LSCPM pour chaque k dans k_values et renvoie un dict :
        k_to_layer0 = {k: layer0}
    où layer0 est la liste de communautés LSCPM pour ce k.
    """
    k_to_layer0 = {}
    total_start = time.perf_counter()

    for k in k_values:
        all_layers_k, _ = run_lscpm_for_k(linkstream_file, k, output_dir=output_dir)
        if all_layers_k is None or not all_layers_k[0]:
            print(f"⚠️ k={k} : aucune communauté, on stocke une couche vide.")
            k_to_layer0[k] = []
        else:
            k_to_layer0[k] = all_layers_k[0]

    total_dt = time.perf_counter() - total_start
    print(f"\n⏱️ Temps total LSCPM pour tous les k : {total_dt:.3f} s\n")

    return k_to_layer0


def plot_metric_over_k(k_values, curves_dict, title, ylabel, save_path=None):
    """
    Plot générique d'une ou plusieurs courbes métriques en fonction de k.

    curves_dict : {label: [values_per_k], ...}
    """
    import matplotlib.pyplot as plt

    plt.figure(figsize=(8, 5))
    for label, vals in curves_dict.items():
        plt.plot(k_values, vals, marker="o", label=label)

    plt.xlabel("Clique size $k$")
    plt.ylabel(ylabel)
    plt.title(title)
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    if save_path:
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path, dpi=300)
        print(f"✅ Plot saved to {save_path}")
    plt.show()


# ======================================================
# 11.1) Modularity random-degree (LSCPM) pour baseline_modes & missing_modes
#      (avec attach_Q)
# ======================================================

def lscpm_modularity_over_k_for_all_modes(
    k_values,
    k_to_layer0,
    linkstream_file,
    baseline_modes=('cm', 'jm', 'mm'),
    missing_modes=('none', 'adjacency', 'attach_Q')
):
    """
    Pour chaque combinaison (baseline_mode, missing_mode),
    calcule Q_rand(k) pour tous les k.

    Retour :
        results_Q[(bmode, mmode)] = [Q(k1), Q(k2), ...]
    """
    results_Q = {}

    for bmode in baseline_modes:
        if bmode == 'cm':
            print("\n======================================================================")
            print("LSCPM — Baseline cm (Co-membership : |T_{uv∈C}|)")
            print("======================================================================")
        elif bmode == 'jm':
            print("\n======================================================================")
            print("LSCPM — Baseline jm (Joint membership : |T_C|)")
            print("======================================================================")
        elif bmode == 'mm':
            print("\n======================================================================")
            print("LSCPM — Baseline mm (Mean membership : sqrt(|T_{u∈C}||T_{v∈C}|))")
            print("======================================================================")

        for mmode in missing_modes:
            key = (bmode, mmode)
            Q_vals = []
            print(
                f"\n--- [LSCPM] baseline_mode = {bmode}, missing_mode = {mmode} ---"
            )
            for k in k_values:
                layer0 = k_to_layer0.get(k, [])
                if not layer0:
                    Q_k = 0.0
                else:
                    Q_k = compute_modularity_random_degree(
                        linkstream_file,
                        layer0,
                        baseline_mode=bmode,
                        missing_mode=mmode
                    )
                Q_vals.append(Q_k)
                print(f"k = {k}: Q = {Q_k:.4f}")
            results_Q[key] = Q_vals

    return results_Q


def lscpm_plot_modularity_over_k(
    k_values,
    results_Q,
    output_dir
):
    """
    Pour chaque missing_mode, fait un plot Q(k) avec 3 courbes (cm, jm, mm).
    """
    missing_modes = sorted({mmode for (_, mmode) in results_Q.keys()})
    baseline_modes = sorted({bmode for (bmode, _) in results_Q.keys()})

    for mmode in missing_modes:
        curves = {}
        for bmode in baseline_modes:
            key = (bmode, mmode)
            if key in results_Q:
                label = bmode.upper()
                curves[label] = results_Q[key]

        save_path = os.path.join(
            output_dir,
            f"LSCPM_Q_vs_k_missing_{mmode}.png"
        )
        plot_metric_over_k(
            k_values,
            curves,
            title=(
                f"LSCPM — Random-degree modularity vs clique size $k$\n"
                f"(missing_mode = {mmode})"
            ),
            ylabel=r"$Q_{\mathrm{rand}}$",
            save_path=save_path
        )


# ======================================================
# 11.2) F1_LS (LSCPM) pour différents missing_modes (avec attach_Q)
# ======================================================

def lscpm_f1_over_k_for_missing_modes(
    k_values,
    k_to_layer0,
    linkstream_file,
    ground_truth_comms,
    missing_modes=('none', 'adjacency', 'attach_Q'),
    baseline_mode_for_attach='cm'
):
    """
    Pour chaque missing_mode, calcule F1_LS(k) pour tous les k.
    Retour :
        results_F1[mmode] = [F1(k1), F1(k2), ...]
    """
    results_F1 = {}

    for mmode in missing_modes:
        print(f"\n➡️ [LSCPM-F1] F1_LS vs k pour missing_mode = {mmode}\n")
        F1_vals = []
        for k in k_values:
            layer0 = k_to_layer0.get(k, [])
            if not layer0:
                F1_k = 0.0
            else:
                enriched_layer = enrich_layer_for_missing_mode_F1(
                    layer0,
                    linkstream_file,
                    missing_mode=mmode,
                    baseline_mode_for_attach=baseline_mode_for_attach
                )
                detected_comms = convert_layer_to_interval_format(enriched_layer)
                F1_k = tilde_f1_ls(ground_truth_comms, detected_comms)
            F1_vals.append(F1_k)
            print(f"[LSCPM-F1] k={k}: F1_LS = {F1_k:.4f}")
        results_F1[mmode] = F1_vals

    return results_F1


def lscpm_plot_f1_over_k(
    k_values,
    results_F1,
    output_dir
):
    """
    Plot F1_LS(k) pour chaque missing_mode (une courbe par missing_mode).
    """
    curves = {}
    for mmode, vals in results_F1.items():
        curves[f"missing={mmode}"] = vals

    save_path = os.path.join(output_dir, "LSCPM_F1_vs_k.png")
    plot_metric_over_k(
        k_values,
        curves,
        title=r"LSCPM — Temporal $\tilde{F1}_{LS}$ vs clique size $k$",
        ylabel=r"$\tilde{F1}_{LS}$",
        save_path=save_path
    )


# ======================================================
# 11.3) NMI_max_LS (LSCPM) pour différents missing_modes (avec attach_Q)
# ======================================================

def lscpm_nmi_over_k_for_missing_modes(
    k_values,
    k_to_layer0,
    linkstream_file,
    ground_truth_comms,
    missing_modes=('none', 'adjacency', 'attach_Q'),
    baseline_mode_for_attach='cm'
):
    """
    Pour chaque missing_mode, calcule NMI_max_LS(k) pour tous les k.
    Retour :
        results_NMI[mmode] = [NMI(k1), NMI(k2), ...]
    """
    results_NMI = {}

    for mmode in missing_modes:
        print(f"\n➡️ [LSCPM-NMI] NMI_max_LS vs k pour missing_mode = {mmode}\n")
        NMI_vals = []
        for k in k_values:
            layer0 = k_to_layer0.get(k, [])
            if not layer0:
                NMI_k = 0.0
            else:
                enriched_layer = enrich_layer_for_missing_mode_F1(
                    layer0,
                    linkstream_file,
                    missing_mode=mmode,
                    baseline_mode_for_attach=baseline_mode_for_attach
                )
                detected_comms = convert_layer_to_interval_format(enriched_layer)
                NMI_k, _ = nmi_max_temporal_LSNMI(ground_truth_comms, detected_comms)
            NMI_vals.append(NMI_k)
            print(f"[LSCPM-NMI] k={k}: NMI_max_LS = {NMI_k:.4f}")
        results_NMI[mmode] = NMI_vals

    return results_NMI


def lscpm_plot_nmi_over_k(
    k_values,
    results_NMI,
    output_dir
):
    """
    Plot NMI_max_LS(k) pour chaque missing_mode (une courbe par missing_mode).
    """
    curves = {}
    for mmode, vals in results_NMI.items():
        curves[f"missing={mmode}"] = vals

    save_path = os.path.join(output_dir, "LSCPM_NMI_vs_k.png")
    plot_metric_over_k(
        k_values,
        curves,
        title=r"LSCPM — Temporal $\mathrm{NMI}_{\max}^{LS}$ vs clique size $k$",
        ylabel=r"$\mathrm{NMI}_{\max}^{LS}$",
        save_path=save_path
    )


























###############################################################################
# B) LSCPM – wrapper pour UN run (un LS, une taille de clique k)
###############################################################################

def run_lscpm_once(linkstream_file, k, output_file):
    """
    Lance LSCPM sur 'linkstream_file' pour une taille de clique k.
    Ecrit les communautés dans output_file (format LSCPM-like).
    """
    print(f"\n[LSCPM] Run pour k={k}")
    print(f"        LS  = {linkstream_file}")
    print(f"        out = {output_file}")

    try:
        # Commande standard que tu utilisais déjà :
        cmd = (
            f"(python3 LS_kCliques.py '{linkstream_file}' {k-1}; "
            f" echo 'X'; "
            f" python3 LS_kCliques.py '{linkstream_file}' {k}) "
            f"| python3 LS_CPM.py {k} > '{output_file}'"
        )
        run(cmd, shell=True, check=True)
    except CalledProcessError as e:
        print(f"⚠️ Erreur LSCPM (k={k}) : {e}")
        return None

    print(f"[LSCPM] Fichier communautés : {output_file}")
    return output_file







###############################################################################
# C) LSCPM – évaluation (Q, F1, NMI) pour UN Δ
###############################################################################

import time

def evaluate_lscpm_for_one_delta(
    linkstream_file,
    gt_cover,      # GT intervalle déjà en format [{id, nodes, temporal_vertices}, ...]
    dataset_name,
    delta,
    delta_dir,
    k_list,
    missing_mode='adjacency',
    baseline_mode='alpha',
    normalization_mode='global'
):
    """
    Pour un LS + une GT (Δ fixés), lance LSCPM pour chaque k dans k_list,
    et calcule :
      - Q_LS^hyb(k)
      - F1_LS(k)
      - NMI_max_LS(k)

    + timings :
      - time_per_k[k] : temps pour le run complet à ce k
      - time_total    : temps total sur tous les k
    """

    print(f"\n[LSCPM] Évaluation pour {dataset_name}, Δ={delta}")
    print(f"   LS    = {linkstream_file}")
    print(f"   k_list = {k_list}")

    k_vals   = []
    Q_vals   = []
    F1_vals  = []
    NMI_vals = []
    time_per_k = []

    t_global_start = time.perf_counter()

    for k in k_list:
        out_file = os.path.join(
            delta_dir,
            f"{dataset_name}_Delta_{delta}_LSCPM_k{k}_communities.txt"
        )

        t_k_start = time.perf_counter()

        # 1) run LSCPM (script externe qui écrit out_file)
        resfile = run_lscpm_once(linkstream_file, k, out_file)
        if resfile is None:
            print(f"[LSCPM] k={k} : aucun fichier de communautés, on skip.")
            continue

        # 2) Communautés détectées au format interne
        det_cover = parse_lscpm_file_to_temporal_comms(resfile)

        # 3) Q_LS^hyb
        Qk = compute_modularity_hybrid_partition_independentN(
            linkstream_file,
            det_cover,
            missing_mode=missing_mode,
            baseline_mode=baseline_mode,
            normalization_mode=normalization_mode
        )

        # 4) F1_LS
        F1k = tilde_f1_ls(gt_cover, det_cover)

        # 5) NMI_max_LS
        NMIk, _ = nmi_max_temporal_LSNMI(gt_cover, det_cover)

        t_k = time.perf_counter() - t_k_start

        print(f"[LSCPM] Δ={delta}, k={k} -> Q={Qk:.4f}, F1={F1k:.4f}, NMI={NMIk:.4f}, time={t_k:.4f}s")

        k_vals.append(k)
        Q_vals.append(Qk)
        F1_vals.append(F1k)
        NMI_vals.append(NMIk)
        time_per_k.append(t_k)

    time_total = time.perf_counter() - t_global_start
    print(f"[LSCPM] Δ={delta} : temps total sur tous les k = {time_total:.4f}s")

    # Meilleurs k (si tu veux)
    best_Q_k   = None
    best_Q_val = None
    if Q_vals:
        idx = int(np.argmax(Q_vals))
        best_Q_k   = k_vals[idx]
        best_Q_val = Q_vals[idx]

    best_F1_k   = None
    best_F1_val = None
    if F1_vals:
        idx = int(np.argmax(F1_vals))
        best_F1_k   = k_vals[idx]
        best_F1_val = F1_vals[idx]

    best_NMI_k   = None
    best_NMI_val = None
    if NMI_vals:
        idx = int(np.argmax(NMI_vals))
        best_NMI_k   = k_vals[idx]
        best_NMI_val = NMI_vals[idx]

    return {
        "k_list": k_vals,
        "Q_per_k": Q_vals,
        "F1_per_k": F1_vals,
        "NMI_per_k": NMI_vals,
        "best_Q_k": best_Q_k,
        "best_Q_val": best_Q_val,
        "best_F1_k": best_F1_k,
        "best_F1_val": best_F1_val,
        "best_NMI_k": best_NMI_k,
        "best_NMI_val": best_NMI_val,
        # 🕒 timings
        "time_per_k": time_per_k,
        "time_total": time_total
    }



#import os

def write_lscpm_results_for_delta(
    dataset_name,
    delta,              # float/int pour affichage
    delta_label,        # ✅ string EXACTE utilisée dans les noms (ex "0.2")
    linkstream_file,
    gt_file,
    eval_res,
    output_dir,
    variant="RandomBased",
    missing_mode="none",
    baseline_mode="cm",
    normalization_mode="global"
):
    """
    Écrit les résultats LSCPM (Q,F1,NMI par k) dans :
      <dataset>_LSCPM_<variant>_baseline_<baseline>_missing_<missing>_results_Delta_<delta_label>.txt
    """

    os.makedirs(output_dir, exist_ok=True)

    # ✅ Récupère les bonnes clés (compatibles avec ta fonction evaluate_lscpm_for_one_delta)
    k_vals   = eval_res.get("k_list", [])
    Q_vals   = eval_res.get("Q_per_k", [])
    F1_vals  = eval_res.get("F1_per_k", [])
    NMI_vals = eval_res.get("NMI_per_k", [])

    out_file = os.path.join(
        output_dir,
        f"{dataset_name}_LSCPM_{variant}_baseline_{baseline_mode}_missing_{missing_mode}_results_Delta_{delta_label}.txt"
    )

    with open(out_file, "w") as f:
        f.write(f"# Algorithm        : LSCPM\n")
        f.write(f"# Variant          : {variant}\n")
        f.write(f"# Dataset          : {dataset_name}\n")
        f.write(f"# Delta            : {delta_label}\n")
        f.write(f"# Linkstream       : {linkstream_file}\n")
        f.write(f"# GT file          : {gt_file}\n")
        f.write(f"# Missing_mode     : {missing_mode}\n")
        f.write(f"# Baseline_mode    : {baseline_mode}\n")
        f.write(f"# Normalization    : {normalization_mode}\n")
        f.write("#\n")
        f.write("# LSCPM results per clique size k\n")
        f.write("# k\tQ_rand\tF1_LS\tNMI_max_LS\n")

        for i, k in enumerate(k_vals):
            q   = Q_vals[i]   if i < len(Q_vals)   else 0.0
            f1  = F1_vals[i]  if i < len(F1_vals)  else 0.0
            nmi = NMI_vals[i] if i < len(NMI_vals) else 0.0
            f.write(f"{k}\t{q:.6f}\t{f1:.6f}\t{nmi:.6f}\n")

        # best over k (si dispo)
        if "best_Q_k" in eval_res:
            f.write("\n# Best over k:\n")
            f.write(f"# Q   : k={eval_res.get('best_Q_k')}   value={eval_res.get('best_Q_val')}\n")
            f.write(f"# F1  : k={eval_res.get('best_F1_k')}  value={eval_res.get('best_F1_val')}\n")
            f.write(f"# NMI : k={eval_res.get('best_NMI_k')} value={eval_res.get('best_NMI_val')}\n")

        # timings
        if "time_total" in eval_res:
            f.write("\n# Timing (seconds):\n")
            f.write(f"# time_total       = {eval_res.get('time_total')}\n")
            tpk = eval_res.get("time_per_k", [])
            for idx, k in enumerate(k_vals):
                if idx < len(tpk):
                    f.write(f"#   k={k}: time_k = {tpk[idx]:.6f}\n")

    print(f"[LSCPM] Résultats écrits dans : {out_file}")
    return out_file






#RUN_LSFALO_PIPELINE = True



RUN_LSFALO_PIPELINE = True  # au cas où tu veux plus tard désactiver LSFALO globalement


###############################################################################
# C) ÉCRITURE DES RÉSULTATS LSFALO & LSCPM (CliqueBased / RandomBased, etc.)
###############################################################################

def write_lsfalo_results_for_delta(
    dataset_name,
    delta,
    linkstream_file,
    gt_file,
    clique_file,
    eval_res,
    output_dir,
    variant="CliqueBased",   # CliqueBased / RandomBased / ...
    missing_mode="adjacency",
    baseline_mode="alpha",
    normalization_mode="global"
):
    os.makedirs(output_dir, exist_ok=True)
    safe_variant      = variant.replace(" ", "")
    safe_missing_mode = str(missing_mode).replace(" ", "")

    out_file = os.path.join(
        output_dir,
        f"{dataset_name}_LSFALO_{safe_variant}_missing_{safe_missing_mode}_results_Delta_{delta}.txt"
    )

    Q   = eval_res["Q_per_layer"]
    F1  = eval_res["F1_per_layer"]
    NMI = eval_res["NMI_per_layer"]

    with open(out_file, "w") as f:
        f.write(f"# Algorithm        : LSFALO\n")
        f.write(f"# Variant          : {variant}\n")
        f.write(f"# Dataset          : {dataset_name}\n")
        f.write(f"# Delta            : {delta}\n")
        f.write(f"# Linkstream       : {linkstream_file}\n")
        f.write(f"# GT file          : {gt_file}\n")
        f.write(f"# Clique file      : {clique_file}\n")
        f.write(f"# Missing_mode     : {missing_mode}\n")
        f.write(f"# Baseline_mode    : {baseline_mode}\n")
        f.write(f"# Normalization    : {normalization_mode}\n")
        f.write("# Q definition     : hybrid (compute_modularity_hybrid_partition_independentN)\n")
        f.write("#\n")
        f.write("# LSFALO results per layer\n")
        f.write("# layer\tQ_LS_hyb\tF1_LS\tNMI_max_LS\n")
        for layer_idx in range(len(Q)):
            f.write(f"{layer_idx}\t{Q[layer_idx]:.6f}\t{F1[layer_idx]:.6f}\t{NMI[layer_idx]:.6f}\n")

        f.write("\n# Best layers:\n")
        f.write(f"# Q   : layer={eval_res['best_Q_layer']}   value={eval_res['best_Q_val']:.6f}\n")
        if eval_res.get("best_F1_layer") is not None:
            f.write(f"# F1  : layer={eval_res['best_F1_layer']} value={eval_res['best_F1_val']:.6f}\n")
        if eval_res.get("best_NMI_layer") is not None:
            f.write(f"# NMI : layer={eval_res['best_NMI_layer']} value={eval_res['best_NMI_val']:.6f}\n")

        # 🕒 TIMINGS
        f.write("\n# Timing (seconds):\n")
        if "time_lattice" in eval_res:
            f.write(f"# time_lattice     = {eval_res['time_lattice']:.6f}\n")
        if "time_comm_eval" in eval_res:
            f.write(f"# time_comm_eval   = {eval_res['time_comm_eval']:.6f}\n")
        if "time_total" in eval_res:
            f.write(f"# time_total       = {eval_res['time_total']:.6f}\n")

    print(f"[LSFALO-{variant}] Résultats écrits dans : {out_file}")
    return out_file



def write_lscpm_results_for_delta(
    dataset_name,
    delta,
    linkstream_file,
    gt_file,
    eval_res,
    output_dir,
    variant="CliqueBased",
    missing_mode="adjacency",
    baseline_mode="alpha",
    normalization_mode="global"
):
    os.makedirs(output_dir, exist_ok=True)
    safe_variant      = variant.replace(" ", "")
    safe_missing_mode = str(missing_mode).replace(" ", "")

    out_file = os.path.join(
        output_dir,
        f"{dataset_name}_LSCPM_{safe_variant}_missing_{safe_missing_mode}_results_Delta_{delta}.txt"
    )

    k_list = eval_res["k_list"]
    Q_k    = eval_res["Q_per_k"]
    F1_k   = eval_res["F1_per_k"]
    NMI_k  = eval_res["NMI_per_k"]

    with open(out_file, "w") as f:
        f.write(f"# Algorithm        : LSCPM\n")
        f.write(f"# Variant          : {variant}\n")
        f.write(f"# Dataset          : {dataset_name}\n")
        f.write(f"# Delta            : {delta}\n")
        f.write(f"# Linkstream       : {linkstream_file}\n")
        f.write(f"# GT file          : {gt_file}\n")
        f.write(f"# Missing_mode     : {missing_mode}\n")
        f.write(f"# Baseline_mode    : {baseline_mode}\n")
        f.write(f"# Normalization    : {normalization_mode}\n")
        f.write("#\n")
        f.write("# LSCPM results per clique size k\n")
        f.write("# k\tQ_LS\tF1_LS\tNMI_max_LS\n")
        for k_val, q_val, f1_val, nmi_val in zip(k_list, Q_k, F1_k, NMI_k):
            f.write(f"{k_val}\t{q_val:.6f}\t{f1_val:.6f}\t{nmi_val:.6f}\n")

        if "best_Q_k" in eval_res and eval_res["best_Q_k"] is not None:
            f.write("\n# Best over k:\n")
            f.write(f"# Q   : k={eval_res['best_Q_k']}   value={eval_res['best_Q_val']:.6f}\n")
        if eval_res.get("best_F1_k") is not None:
            f.write(f"# F1  : k={eval_res['best_F1_k']}  value={eval_res['best_F1_val']:.6f}\n")
        if eval_res.get("best_NMI_k") is not None:
            f.write(f"# NMI : k={eval_res['best_NMI_k']} value={eval_res['best_NMI_val']:.6f}\n")

        # 🕒 TIMINGS
        f.write("\n# Timing (seconds):\n")
        if "time_total" in eval_res:
            f.write(f"# time_total       = {eval_res['time_total']:.6f}\n")
        if "time_per_k" in eval_res:
            for k_val, t_val in zip(k_list, eval_res["time_per_k"]):
                f.write(f"#   k={k_val}: time_k = {t_val:.6f}\n")

    print(f"[LSCPM-{variant}] Résultats écrits dans : {out_file}")
    return out_file



###############################################################################
# D) BOUCLE GLOBALE : multi-Δ + multi-datasets (CliqueBased)
###############################################################################

def evaluate_algorithms_for_all_deltas_in_folder(
    delta_dir,
    dataset_name,
    k_list_for_lscpm,
    ls_suffix="_interval_increasing_without_loop_normalized.edges",
    missing_mode_lsfalo='adjacency',
    baseline_mode_lsfalo='alpha',
    norm_mode_lsfalo='global',
    missing_mode_lscpm='adjacency',
    baseline_mode_lscpm='alpha',
    norm_mode_lscpm='global',
    lsfalo_variant="CliqueBased",  # 🔥 pour LSFALO
    lscpm_variant="CliqueBased",   # 🔥 pour LSCPM
    deltas_subset=None             # 🔥 nouvelle option : liste de Δ à garder (ex: [20, 60, 3600])
):
    """
    Parcourt delta_dir, trouve tous les LS normalisés de la forme :
        <dataset_name>_Delta_<delta><ls_suffix>
    et pour chaque Δ dans deltas_subset (si non None) :
      - charge LS, fichier de cliques, fichier GT
      - lance LSFALO -> fichier <dataset>_LSFALO_<variant>_..._Delta_<Δ>.txt
      - lance LSCPM  -> fichier <dataset>_LSCPM_<variant>_..._Delta_<Δ>.txt
    """
    print(f"\n[GLOBAL] Dataset = {dataset_name}")
    print(f"[GLOBAL] Dossier Δ = {delta_dir}")
    if deltas_subset is not None:
        print(f"[GLOBAL] Δ sélectionnés = {sorted(deltas_subset)}")

    if not os.path.isdir(delta_dir):
        print(f"⚠️ Dossier introuvable : {delta_dir}")
        return {}

    summary = {}

    for fname in sorted(os.listdir(delta_dir)):
        if not fname.startswith(f"{dataset_name}_Delta_"):
            continue
        if not fname.endswith(ls_suffix):
            continue

        ls_path = os.path.join(delta_dir, fname)

        # Extraire Delta depuis le nom du fichier
        m = re.search(rf"^{re.escape(dataset_name)}_Delta_(\d+)_", fname)
        if not m:
            print(f"⚠️ Impossible d'extraire Δ depuis : {fname}")
            continue
        delta = int(m.group(1))

        # 🔥 Si deltas_subset est défini, on saute ceux qui ne sont pas dans la liste
        if deltas_subset is not None and delta not in deltas_subset:
            # print(f"⏭️ Skip Δ={delta} (non dans deltas_subset)")
            continue

        print("\n" + "#"*80)
        print(f"🔎 ÉVALUATION POUR {dataset_name}, Δ = {delta}")
        print("#"*80)

        # Fichier de cliques pour LSFALO (même base, .txt)
        clique_file = ls_path.replace(".edges", ".txt")


        MAX_CLIQUES = 10000  # ou 3000

        # ...
#        if not os.path.exists(clique_file):
#            print(f"⚠️ Fichier de cliques introuvable : {clique_file}")
#            continue

#        n_cliques = count_cliques_in_file(clique_file)
#        print(f"[FILTER] #cliques = {n_cliques}")

#        if n_cliques > MAX_CLIQUES:
#            print(f"⏭️ Skip Δ={delta} car trop de cliques ({n_cliques} > {MAX_CLIQUES})")
#            continue



        if not os.path.exists(clique_file):
            print(f"⚠️ Fichier de cliques introuvable : {clique_file}")
            print("   → Assure-toi d'avoir lancé generate_cliques_for_all_delta_files avant.")
            continue

        # Fichier GT intervalle
        gt_file = os.path.join(
            delta_dir,
            f"{dataset_name}_Delta_{delta}_GT_interval_communities.txt"
        )
        if not os.path.exists(gt_file):
            print(f"⚠️ Fichier GT introuvable : {gt_file}")
            print("   → Assure-toi d'avoir généré les GT pour chaque Δ (preprocess_dataset_full).")
            continue

        # Charger la GT en format interne (temporal cover)
        gt_cover = parse_lscpm_file_to_temporal_comms(gt_file)

        # -------- LSFALO (CliqueBased) --------
        lsfalo_eval = evaluate_lsfalo_for_one_delta(
            clique_file=clique_file,
            linkstream_file=ls_path,
            ground_truth_comms=gt_cover,
            missing_mode=missing_mode_lsfalo,
            baseline_mode=baseline_mode_lsfalo,
            normalization_mode=norm_mode_lsfalo
        )

        lsfalo_results_file = write_lsfalo_results_for_delta(
            dataset_name=dataset_name,
            delta=delta,
            linkstream_file=ls_path,
            gt_file=gt_file,
            clique_file=clique_file,
            eval_res=lsfalo_eval,
            output_dir=delta_dir,
            variant=lsfalo_variant,           # "CliqueBased"
            missing_mode=missing_mode_lsfalo,
            baseline_mode=baseline_mode_lsfalo,
            normalization_mode=norm_mode_lsfalo
        )

        # -------- LSCPM (CliqueBased) --------
        lscpm_eval = evaluate_lscpm_for_one_delta(
            linkstream_file=ls_path,
            gt_cover=gt_cover,
            dataset_name=dataset_name,
            delta=delta,
            delta_dir=delta_dir,
            k_list=k_list_for_lscpm,
            missing_mode=missing_mode_lscpm,
            baseline_mode=baseline_mode_lscpm,
            normalization_mode=norm_mode_lscpm
        )

        lscpm_results_file = write_lscpm_results_for_delta(
            dataset_name=dataset_name,
            delta=delta,
            linkstream_file=ls_path,
            gt_file=gt_file,
            eval_res=lscpm_eval,
            output_dir=delta_dir,
            variant=lscpm_variant,            # "CliqueBased"
            missing_mode=missing_mode_lscpm,
            baseline_mode=baseline_mode_lscpm,
            normalization_mode=norm_mode_lscpm
        )

        summary[delta] = {
            "LSFALO_results_file": lsfalo_results_file,
            "LSCPM_results_file": lscpm_results_file,
            "LSFALO_eval": lsfalo_eval,
            "LSCPM_eval": lscpm_eval
        }

    return summary


###############################################################################
# E) MAIN – multi-Δ + multi-datasets (CliqueBased)
###############################################################################

if __name__ == "__main__":

    # Ta plage de tailles de cliques pour LSCPM (exemple)
    CLIQUE_SIZE_MIN = 3
    CLIQUE_SIZE_MAX = 7
    K_LIST = list(range(CLIQUE_SIZE_MIN, CLIQUE_SIZE_MAX + 1))

    # 🔥 Ici tu choisis EXACTEMENT les Δ que tu veux traiter
    # Mets les vraies valeurs qui existent dans tes fichiers (ex: 20, 60, 120, 600, 3600, 10800, ...)
#    DELTAS_TO_RUN = [20, 60, 600, 3600, 7200, 10800, 14400, 18000, 21600, 25200]   # à adapter à ton dataset réel
#    DELTAS_TO_RUN = [20, 60, 600, 3600,21600]   # à adapter à ton dataset réel
    #DELTAS_TO_RUN = [20, 60, 600, 3600]   # à adapter à ton dataset réel
    DELTAS_TO_RUN = [ 600]   # à adapter à ton dataset réel

    # Liste de (delta_dir, dataset_name)
    DATASETS = [
        ("/home/mwaffo01/ONE_DRIVE/PythonProjects3_From_Oct_31/dataset to convert/highschool_2011.csv/Delta_versions", "HSD11"),
        # tu peux réactiver les autres datasets plus tard :
     #   ("/home/mwaffo01/ONE_DRIVE/PythonProjects3_From_Oct_31/dataset to convert/highschool_2012.csv/Delta_versions", "HSD12"),
     #   ("/home/mwaffo01/ONE_DRIVE/PythonProjects3_From_Oct_31/dataset to convert/highschool_2013.csv/Delta_versions", "HSD13"),
     #   ("/home/mwaffo01/ONE_DRIVE/PythonProjects3_From_Oct_31/dataset to convert/workplace1/Delta_versions", "workplace1"),
     #   ("/home/mwaffo01/ONE_DRIVE/PythonProjects3_From_Oct_31/dataset to convert/workplace2/Delta_versions", "workplace2"),
    ]

    all_summaries = {}

    for delta_dir, dataset_name in DATASETS:
        summary = evaluate_algorithms_for_all_deltas_in_folder(
            delta_dir=delta_dir,
            dataset_name=dataset_name,
            k_list_for_lscpm=K_LIST,
            ls_suffix="_interval_increasing_without_loop_normalized.edges",
            # paramètres de modularité utilisés dans ton exemple :
            missing_mode_lsfalo='attach_Q', # 'incident' / 'adjacency' / 'attach_Q'
            #missing_mode_lsfalo='incident', # 'incident' / 'adjacency' / 'attach_Q'
            #missing_mode_lsfalo='none', # 'one' / 'alpha_max' / 'sqrt_pair'
            baseline_mode_lsfalo='one',
            norm_mode_lsfalo='global',
            missing_mode_lscpm='incident',
            #missing_mode_lscpm='none',
            baseline_mode_lscpm='one',
            norm_mode_lscpm='global',
            lsfalo_variant="CliqueBased",   # tu changeras ici en "RandomBased" plus tard
            lscpm_variant="CliqueBased",
            deltas_subset=DELTAS_TO_RUN     # 👈 FILTRE SUR Δ
        )
        all_summaries[dataset_name] = summary

    print("\n\n✅ ÉVALUATION MULTI-Δ + MULTI-DATASETS TERMINÉE.")
    for ds, summary in all_summaries.items():
        print(f"\nDataset {ds} :")
        for delta, info in sorted(summary.items()):
            print(f"  Δ = {delta} :")
            print(f"     LSFALO -> {info['LSFALO_results_file']}")
            print(f"     LSCPM  -> {info['LSCPM_results_file']}")



















