"""Modularité random-degree pour LSFALO Random-Based."""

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


def compute_degrees_and_m(linkstream_file):
    """
    Calcule :
      - k_u = somme des A_uv^{global} sur v
      - m   = somme_{u<v} A_uv^{global}
      - |T| = durée totale du link stream
    """
    edges_by_pair, all_nodes, T_span = parse_link_stream_edges(linkstream_file)
    T_inv = 1.0 / float(T_span)

    k = {u: 0.0 for u in all_nodes}
    m = 0.0

    for (u, v), ints in edges_by_pair.items():
        w_uv = intervals_total_length(ints) * T_inv
        m += w_uv
        k[u] += w_uv
        k[v] += w_uv

    if m <= 0:
        m = 1e-12

    return edges_by_pair, all_nodes, T_span, k, m


def compute_modularity_random_degree(
    linkstream_file,
    temporal_communities_layer,
    baseline_mode="cm",     # 'cm' | 'jm' | 'mm'
    missing_mode="none"     # 'none' | 'empty' | 'incident' | 'adjacency' | 'attach_weight' | 'attach_Q'
):
    """
    Q_rand basé sur un modèle aléatoire de degrés.

      - CM : E = (k_u k_v / 2m) * (|T_uv∈C| / |T|)
      - JM : E = (k_u k_v / 2m) * (|T_C| / |T|)
      - MM : E = (k_u k_v / 2m) * (sqrt(|T_u∈C| |T_v∈C|) / |T|)
    """
    edges_by_pair, all_nodes, T_span, k_dict, m = compute_degrees_and_m(linkstream_file)
    T_inv = 1.0 / float(T_span)

    layer_local = copy.deepcopy(temporal_communities_layer)

    if missing_mode in ("empty", "incident"):
        detected_nodes = {
            u
            for comm in layer_local
            for u in comm.get("temporal_vertices", {}).keys()
        }
        missing_nodes = all_nodes - detected_nodes

        if missing_nodes:
            if missing_mode == "empty":
                miss_tv = {u: [] for u in missing_nodes}
            else:
                node_presence = compute_incident_presence_intervals_per_node(linkstream_file)
                miss_tv = {u: node_presence.get(u, []) for u in missing_nodes}

            layer_local.append({
                "nodes": list(missing_nodes),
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
            baseline_mode=baseline_mode
        )

    communities_wrapped, node_community_map = convert_temporal_communities_to_format([layer_local])

    N_part = 0
    for community in communities_wrapped[0]:
        uniq_nodes = {u for u, _ in community}
        k_size = len(uniq_nodes)
        N_part += (k_size * (k_size - 1)) // 2

    if N_part == 0:
        return 0.0

    S = 0.0

    for community in communities_wrapped[0]:
        if not community:
            continue

        presence = {
            u: merge_intervals([(b, e) for (b, e) in ints if e > b])
            for (u, ints) in community
        }
        uniq_nodes = list({u for u, _ in community})

        T_u_in_C = {u: intervals_total_length(presence[u]) for u in uniq_nodes}

        all_ints = []
        for u in uniq_nodes:
            all_ints.extend(presence[u])
        merged_C = merge_intervals(all_ints)
        T_C = intervals_total_length(merged_C)

        for idx, u in enumerate(uniq_nodes):
            O_u = node_community_map.get(u, 1)
            u_ints = presence.get(u, [])
            k_u = k_dict.get(u, 0.0)

            for jdx in range(idx + 1, len(uniq_nodes)):
                v = uniq_nodes[jdx]
                O_v = node_community_map.get(v, 1)
                v_ints = presence.get(v, [])
                k_v = k_dict.get(v, 0.0)

                S_uv = intersect_two_interval_lists(u_ints, v_ints)
                T_uv_in_C = intervals_total_length(S_uv)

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

                factor = (k_u * k_v) / (2.0 * m) if m > 0 else 0.0

                if baseline_mode == "cm":
                    base_weight = T_uv_in_C * T_inv
                elif baseline_mode == "jm":
                    base_weight = T_C * T_inv
                elif baseline_mode == "mm":
                    base_weight = np.sqrt(T_u_in_C[u] * T_u_in_C[v]) * T_inv
                else:
                    base_weight = 0.0

                E_uv = factor * base_weight

                contrib = (1.0 / (O_u * O_v)) * (A_uv - E_uv)
                S += 2.0 * contrib

    Q = S / (2.0 * m)
    return Q


def compute_modularity_for_all_layers_random(
    linkstream_file,
    all_layers,
    baseline_mode="cm",
    missing_mode="none"
):
    results = []

    for k_layer, layer in enumerate(all_layers):
        Q = compute_modularity_random_degree(
            linkstream_file,
            layer,
            baseline_mode=baseline_mode,
            missing_mode=missing_mode
        )
        results.append({
            "layer": k_layer,
            "community": layer,
            "modularity": Q
        })

    best = max(results, key=lambda x: x["modularity"]) if results else None
    return results, best


def compute_Q_per_layer_once_random(
    temporal_communities_filtered,
    linkstream_file,
    missing_mode,
    baseline_mode
):
    Qs = []

    for k_layer in range(len(temporal_communities_filtered)):
        Q = compute_modularity_random_degree(
            linkstream_file,
            temporal_communities_filtered[k_layer],
            baseline_mode=baseline_mode,
            missing_mode=missing_mode
        )
        Qs.append(Q)

    return Qs
