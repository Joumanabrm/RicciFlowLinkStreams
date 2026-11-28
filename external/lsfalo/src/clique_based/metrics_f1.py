"""F1 temporel pour LSFALO Clique-Based."""

import os
import numpy as np
import matplotlib.pyplot as plt

from .intervals import interval_length, intersect_intervals
from .missing_nodes import (
    enrich_layer_for_missing_mode_F1,
    enrich_core_communities_by_temporal_adjacency,
)
from .io_utils import (
    parse_lscpm_community_file,
    parse_lscpm_file_to_temporal_comms,
    parse_cliques_with_min_size,
    parse_link_stream_edges,
)
from .lattice import build_galois_lattice_from_mcls
from .communities import detect_temporal_communities, filter_small_communities
from .config import (
    SAMPLE_RATIO,
    SAMPLING_MODE,
    USE_CLIQUE_SAMPLING,
    MAX_LATTICE_DEPTH,
)


def compute_temporal_cardinality(community):
    return sum(e - b for iv in community.values() for (b, e) in iv)


def compute_intersection_temporal_cardinality(c1, c2):
    inter = 0
    for node in c1:
        if node in c2:
            for (b1, e1) in c1[node]:
                for (b2, e2) in c2[node]:
                    s, t = max(b1, b2), min(e1, e2)
                    if s < t:
                        inter += (t - s)
    return inter


def compute_f1_score_ls(c1, c2):
    inter = compute_intersection_temporal_cardinality(c1, c2)
    if inter == 0:
        return 0.0

    p = inter / max(compute_temporal_cardinality(c2), 1)
    r = inter / max(compute_temporal_cardinality(c1), 1)
    return 2 * p * r / (p + r)


def compute_bidirectional_f1_score_ls(ground_truth_file, detected_file):
    gt = parse_lscpm_community_file(ground_truth_file)
    det = parse_lscpm_community_file(detected_file)

    if len(det) == 0:
        print(f"Aucune communauté détectée dans {detected_file}. F1-score fixé à 0.")
        return 0.0

    avg_gt2det = np.mean([
        max(compute_f1_score_ls(g["nodes"], d["nodes"]) for d in det)
        for g in gt
    ])
    avg_det2gt = np.mean([
        max(compute_f1_score_ls(d["nodes"], g["nodes"]) for g in gt)
        for d in det
    ])

    return 0.5 * (avg_gt2det + avg_det2gt)


def temporal_size(comm):
    size = 0
    for u, intervals in comm["temporal_vertices"].items():
        for (b, e) in intervals:
            size += interval_length((b, e))
    return size


def temporal_intersection(comm1, comm2):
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
    size_gt = temporal_size(comm_gt)
    size_det = temporal_size(comm_det)

    if size_gt == 0 or size_det == 0:
        return 0.0

    inter = temporal_intersection(comm_gt, comm_det)
    if inter == 0:
        return 0.0

    prec = inter / size_det
    rec = inter / size_gt

    if prec + rec == 0:
        return 0.0

    return 2 * prec * rec / (prec + rec)


def tilde_f1_ls(ground_truth_comms, detected_comms):
    if not ground_truth_comms and not detected_comms:
        return 1.0
    if not ground_truth_comms or not detected_comms:
        return 0.0

    alpha_sum = 0.0
    for C_i in ground_truth_comms:
        best = 0.0
        for Cj in detected_comms:
            f1 = f1_ls_between_two(C_i, Cj)
            if f1 > best:
                best = f1
        alpha_sum += best
    alpha = alpha_sum / len(ground_truth_comms)

    beta_sum = 0.0
    for Cj in detected_comms:
        best = 0.0
        for C_i in ground_truth_comms:
            f1 = f1_ls_between_two(C_i, Cj)
            if f1 > best:
                best = f1
        beta_sum += best
    beta = beta_sum / len(detected_comms)

    return 0.5 * (alpha + beta)


def convert_layer_to_interval_format(layer):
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
    missing_mode="none",
    baseline_mode_for_attach="alpha",
    normalization_mode_for_attach="partition"
):
    results = []

    for k_layer, layer in enumerate(all_layers):
        enriched_layer = enrich_layer_for_missing_mode_F1(
            layer,
            linkstream_file,
            missing_mode=missing_mode,
            baseline_mode_for_attach=baseline_mode_for_attach,
            normalization_mode_for_attach=normalization_mode_for_attach
        )

        detected_comms = convert_layer_to_interval_format(enriched_layer)
        score = tilde_f1_ls(ground_truth_comms, detected_comms)

        results.append({
            "layer": k_layer,
            "detected": enriched_layer,
            "f1": score
        })

    best = max(results, key=lambda x: x["f1"]) if results else None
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
    plt.ylabel(r"$\tilde{F1}_{LS}$")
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
    clique_file,
    linkstream_file,
    ground_truth_comms,
    N=5,
    sample_ratio=None,
    missing_mode="none",
    baseline_mode_for_attach="alpha",
    normalization_mode_for_attach="partition",
    enrich=False
):
    """
    Nom gardé proche du notebook pour éviter la confusion,
    même si ici on est bien dans Clique-Based.
    """
    if sample_ratio is None:
        sample_ratio = SAMPLE_RATIO

    all_f1 = []

    for run in range(N):
        print(
            f"\n🎬 [F1] Run {run+1}/{N} "
            f"(sample_ratio={sample_ratio}, sampling_mode={SAMPLING_MODE}, "
            f"missing_mode={missing_mode})"
        )

        L3 = parse_cliques_with_min_size(
            clique_file,
            k=4,
            use_sampling=USE_CLIQUE_SAMPLING,
            sampling_mode=SAMPLING_MODE,
            sample_ratio=sample_ratio,
            seed=None
        )

        Lattice, max_level, LS = build_galois_lattice_from_mcls(
            L3,
            max_depth=MAX_LATTICE_DEPTH
        )
        temporal_communities = detect_temporal_communities(Lattice, max_level, LS, c=2)
        temporal_communities_filtered = filter_small_communities(
            temporal_communities,
            min_size=3
        )

        if enrich:
            print("ℹ️ [F1] Enrichment enabled (core adjacency).")
            _, all_nodes, _ = parse_link_stream_edges(linkstream_file)
            temporal_communities_filtered = enrich_core_communities_by_temporal_adjacency(
                temporal_communities_filtered,
                linkstream_file,
                all_nodes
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

    max_layers = max(len(v) for v in all_f1)
    for vals in all_f1:
        while len(vals) < max_layers:
            vals.append(0.0)

    all_f1_np = np.array(all_f1)
    layer_means = np.mean(all_f1_np, axis=0)
    layer_stds = np.std(all_f1_np, axis=0)

    for i, (mean, std) in enumerate(zip(layer_means, layer_stds)):
        print(f"📊 [F1] Layer {i}: Moyenne F1 = {mean:.4f} ± {std:.4f}")

    return layer_means.tolist(), layer_stds.tolist()
