"""Modularité hybride pour LSFALO Clique-Based."""

import copy
import numpy as np

from .intervals import (
    merge_intervals,
    intervals_total_length,
    intersect_two_interval_lists,
)
from .io_utils import parse_link_stream_edges
from .communities import convert_temporal_communities_to_format
from .missing_nodes import (
    compute_incident_presence_intervals_per_node,
    enrich_missing_nodes_by_adjacency,
    enrich_missing_nodes_by_weight,
    enrich_missing_nodes_by_Q,
)


def compute_modularity_hybrid_partition_independentN(
    linkstream_file,
    temporal_communities_layer,
    missing_mode="none",
    baseline_mode="alpha",
    normalization_mode="partition"
):
    """
    Q = 1 + (1/(2 N_norm)) * S
    """

    edges_by_pair, all_nodes, total_time = parse_link_stream_edges(linkstream_file)
    if total_time <= 0:
        return 1.0

    T_inv = 1.0 / float(total_time)
    layer_local = copy.deepcopy(temporal_communities_layer)

    if missing_mode in ("empty", "incident"):
        detected = {
            u
            for comm in layer_local
            for u in comm.get("temporal_vertices", {}).keys()
        }
        missing = all_nodes - detected
        if missing:
            if missing_mode == "empty":
                miss_tv = {u: [] for u in missing}
            else:
                node_presence = compute_incident_presence_intervals_per_node(linkstream_file)
                miss_tv = {u: node_presence.get(u, []) for u in missing}

            layer_local.append({
                "nodes": list(missing),
                "temporal_vertices": miss_tv
            })

    elif missing_mode == "adjacency":
        layer_local = enrich_missing_nodes_by_adjacency(layer_local, edges_by_pair, all_nodes)

    elif missing_mode == "attach_weight":
        layer_local = enrich_missing_nodes_by_weight(layer_local, edges_by_pair, all_nodes)

    elif missing_mode == "attach_Q":
        layer_local = enrich_missing_nodes_by_Q(
            linkstream_file,
            layer_local,
            edges_by_pair,
            all_nodes,
            baseline_mode,
            normalization_mode
        )

    communities_wrapped, node_community_map = convert_temporal_communities_to_format([layer_local])
    layer_comm = communities_wrapped[0]

    N_part = 0
    for community in layer_comm:
        uniq_nodes = {u for u, _ in community}
        k = len(uniq_nodes)
        N_part += (k * (k - 1)) // 2

    n_nodes = len(all_nodes)
    N_glob = (n_nodes * (n_nodes - 1)) // 2 if n_nodes >= 2 else 0

    N_norm = N_glob if normalization_mode == "global" else N_part

    if N_norm == 0:
        return 1.0

    alpha_max_layer = 0
    if baseline_mode == "alpha_max":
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

    S = 0.0

    for community in layer_comm:
        if not community:
            continue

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

        presence = {
            u: merge_intervals([(b, e) for (b, e) in ints if e > b])
            for (u, ints) in community
        }

        uniq_nodes = list({u for u, _ in community})

        for u in uniq_nodes:
            O_u = node_community_map.get(u, 1)
            u_ints = presence.get(u, [])
            len_u = intervals_total_length(u_ints)

            for v in uniq_nodes:
                if v == u:
                    continue

                O_v = node_community_map.get(v, 1)
                v_ints = presence.get(v, [])
                len_v = intervals_total_length(v_ints)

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

                if baseline_mode == "alpha":
                    B_uv = alpha_cl * T_inv
                elif baseline_mode == "one":
                    B_uv = 1.0
                elif baseline_mode == "alpha_max":
                    B_uv = alpha_max_layer * T_inv if alpha_max_layer > 0 else 0.0
                elif baseline_mode == "sqrt_pair":
                    B_uv = (np.sqrt(len_u * len_v) * T_inv) if (len_u > 0 and len_v > 0) else 0.0
                else:
                    B_uv = alpha_cl * T_inv

                S += (1.0 / (O_u * O_v)) * (A_uv - B_uv)

    Q = 1.0 + (S / (2.0 * N_norm))
    return Q


def compute_modularity_for_all_layers_hybrid(
    linkstream_file,
    all_layers,
    missing_mode="none",
    baseline_mode="alpha",
    normalization_mode="partition"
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
        results.append({
            "layer": k,
            "community": layer,
            "modularity": Q
        })

    best = max(results, key=lambda x: x["modularity"]) if results else None
    return results, best


def compute_Q_per_layer_once(
    temporal_communities_filtered,
    linkstream_file,
    missing_mode,
    baseline_mode,
    normalization_mode="partition"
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
