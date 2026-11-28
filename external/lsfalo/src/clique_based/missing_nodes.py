"""Gestion des nœuds manquants pour la variante Clique-Based."""

import copy
from collections import defaultdict

from .intervals import (
    intervals_overlap,
    merge_intervals,
    intervals_total_length,
)
from .io_utils import parse_link_stream_edges


def enrich_core_communities_by_temporal_adjacency(
    core_communities,
    linkstream_file,
    all_initial_nodes
):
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
        out[u] = merge_intervals([(b, e) for (b, e) in ivs if e > b])
    return out


def _compute_candidate_presence_for_node_in_comm(node, comm, edges_by_pair):
    """
    Calcule les intervalles d'existence proposés pour 'node' dans 'comm'
    en intersectant les liens (node, y) avec la présence de y dans la communauté.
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
    missing_mode = 'adjacency'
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
    missing_mode = 'attach_weight'
    """
    detected = {
        u
        for comm in layer_local
        for u in comm.get("temporal_vertices", {}).keys()
    }
    missing = all_nodes - detected
    print(f"🔧 attach_weight : {len(missing)} nœuds manquants à affecter")

    global_weight = {}
    for (u, v), ivs in edges_by_pair.items():
        w = intervals_total_length(ivs)
        global_weight[(u, v)] = w
        global_weight[(v, u)] = w

    for x in missing:
        best_comm = None
        best_weight = 0.0

        for comm in layer_local:
            w_xC = 0.0
            for y in comm["nodes"]:
                if x == y:
                    continue
                w_xC += global_weight.get((x, y), 0.0)

            if w_xC > best_weight:
                best_weight = w_xC
                best_comm = comm

        if best_comm is not None:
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
    missing_mode = 'attach_Q'
    """
    from math import isfinite
    from .modularity_hybrid import compute_modularity_hybrid_partition_independentN

    detected = {
        u
        for comm in layer_local
        for u in comm.get("temporal_vertices", {}).keys()
    }
    missing = all_nodes - detected
    print(f"🔧 attach_Q : {len(missing)} nœuds manquants à affecter (approche Q-globale)")

    for x in missing:
        best_comm_idx = None
        best_intervals = []
        best_Q = -1e18

        for idx, comm in enumerate(layer_local):
            cand = _compute_candidate_presence_for_node_in_comm(x, comm, edges_by_pair)
            if not cand:
                continue

            layer_tmp = copy.deepcopy(layer_local)
            layer_tmp[idx]["nodes"].append(x)
            layer_tmp[idx]["temporal_vertices"][x] = cand

            Q_tmp = compute_modularity_hybrid_partition_independentN(
                linkstream_file,
                layer_tmp,
                missing_mode="none",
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


def enrich_layer_for_missing_mode_F1(
    layer_local,
    linkstream_file,
    missing_mode="none",
    baseline_mode_for_attach="alpha",
    normalization_mode_for_attach="global"
):
    """
    Version légère pour F1_LS et NMI_max_LS.
    """
    from .modularity_hybrid import compute_modularity_hybrid_partition_independentN

    layer_local = copy.deepcopy(layer_local)
    edges_by_pair, all_nodes, _ = parse_link_stream_edges(linkstream_file)

    detected = {
        u
        for comm in layer_local
        for u in comm.get("temporal_vertices", {}).keys()
    }
    missing = all_nodes - detected

    if missing_mode == "none":
        return layer_local

    if missing_mode == "adjacency":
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

    if missing_mode == "attach_Q":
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
                    missing_mode="none",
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

    return layer_local
