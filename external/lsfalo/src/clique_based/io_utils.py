"""Fonctions d'entrée/sortie pour Clique-Based."""

import os
import re
import random
import numpy as np
from collections import defaultdict

from .config import USE_CLIQUE_SAMPLING, SAMPLING_MODE, SAMPLE_RATIO
from .intervals import merge_intervals


def parse_link_stream(linkstream_file):
    """
    Retourne matrice d’adjacence normalisée par |T| et ensemble des nœuds.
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

    if use_sampling is None:
        use_sampling = USE_CLIQUE_SAMPLING
    if sampling_mode is None:
        sampling_mode = SAMPLING_MODE
    if sample_ratio is None:
        sample_ratio = SAMPLE_RATIO

    if (not use_sampling) or sample_ratio >= 1.0 or sample_ratio <= 0.0:
        print(
            f"ℹ️ Aucune réduction par sampling "
            f"(use_sampling={use_sampling}, sample_ratio={sample_ratio}). "
            f"|C| = {nb_cliques_total}."
        )
        return L_all

    B = int(nb_cliques_total * sample_ratio)
    B = max(B, 1)

    if sampling_mode == "uniform":
        if seed is not None:
            random.seed(seed)
        sample_size = min(B, nb_cliques_total)
        L_sample = random.sample(L_all, sample_size)
        print(
            f"🎯 Sampling UNIFORM : ratio={sample_ratio:.3f}, "
            f"B={B}, sample_size={sample_size} / {nb_cliques_total}"
        )
        return L_sample

    if sampling_mode == "covering":
        if seed is not None:
            random.seed(seed)

        all_nodes_from_cliques = set()
        for _, nodes in L_all:
            all_nodes_from_cliques.update(nodes)
        nb_nodes_total = len(all_nodes_from_cliques)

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
        coverage_ratio = (
            len(covered_nodes) / nb_nodes_total if nb_nodes_total > 0 else 1.0
        )

        print("🧩 Sampling COVERING :")
        print(f"    - |C_all| = {nb_cliques_total}, |V| = {nb_nodes_total}")
        print(
            f"    - Couverture gloutonne : |sample_cover| = {cover_size}, "
            f"coverage = {coverage_ratio * 100:.2f}%"
        )
        print(f"    - Budget B = floor({sample_ratio} * {nb_cliques_total}) = {B}")

        if cover_size <= B:
            remaining_indices = [i for i in indices if i not in chosen_indices]
            extra_needed = B - cover_size
            if extra_needed > 0 and remaining_indices:
                extra_to_take = min(extra_needed, len(remaining_indices))
                extra_indices = random.sample(remaining_indices, extra_to_take)
                chosen_indices.extend(extra_indices)
                L_sample = [L_all[i] for i in chosen_indices]
                print(
                    f"    -> On ajoute {extra_to_take} cliques aléatoires. "
                    f"Taille finale = {len(L_sample)}."
                )
            else:
                L_sample = L_cover
                print(f"    -> Taille finale = {len(L_sample)}.")
        else:
            L_sample = L_cover
            print(
                f"    -> cover_size > B : on garde les {cover_size} cliques "
                f"de couverture."
            )

        return L_sample

    print(f"⚠️ sampling_mode='{sampling_mode}' inconnu, fallback vers 'uniform'.")
    if seed is not None:
        random.seed(seed)
    sample_size = min(B, nb_cliques_total)
    L_sample = random.sample(L_all, sample_size)
    return L_sample


def parse_lscpm_community_file(file_path):
    communities = []
    with open(file_path, "r") as file:
        for line in file:
            line = line.strip()
            if not line:
                continue
            community_id, data = line.split(":", 1)
            community_data = data.split(";")
            community = {"id": int(community_id), "nodes": {}}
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
                community["nodes"][node] = intervals
            communities.append(community)
    return communities


def parse_lscpm_file_to_temporal_comms(file_path):
    raw = parse_lscpm_community_file(file_path)
    out = []
    for c in raw:
        tv = {
            int(u): [(int(b), int(e)) for (b, e) in ivs]
            for u, ivs in c["nodes"].items()
        }
        out.append({
            "id": c["id"],
            "nodes": list(tv.keys()),
            "temporal_vertices": tv
        })
    return out


def write_communities_to_file(communities, output_file):
    with open(output_file, "w") as f:
        for community_id, community in enumerate(communities, start=1):
            f.write(f"{community_id} : ")
            parts = []
            for node, intervals in community["temporal_vertices"].items():
                iv = [(b, e) for (b, e) in intervals if e > b]
                intervals_str = ", ".join(f"{b} {e}" for b, e in iv) if iv else ""
                parts.append(f"{node} - {intervals_str}")
            f.write(" ; ".join(parts) + "\n")
    print(f"Communities have been written to {output_file}")
