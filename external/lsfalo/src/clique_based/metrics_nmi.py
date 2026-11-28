"""NMI temporelle pour LSFALO Clique-Based."""

import math
import os
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt

from .missing_nodes import (
    enrich_layer_for_missing_mode_F1,
    enrich_core_communities_by_temporal_adjacency,
)
from .metrics_f1 import convert_layer_to_interval_format
from .io_utils import parse_cliques_with_min_size, parse_link_stream_edges
from .lattice import build_galois_lattice_from_mcls
from .communities import detect_temporal_communities, filter_small_communities
from .config import (
    SAMPLE_RATIO,
    SAMPLING_MODE,
    USE_CLIQUE_SAMPLING,
    MAX_LATTICE_DEPTH,
)


def merge_intervals_LSNMI(intervals):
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
    return sum(e - b for (b, e) in intervals)


def intersection_length(intervals1, intervals2):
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
    if w <= 0 or W <= 0:
        return 0.0
    p = w / W
    return -w * math.log(p)


def build_global_temporal_universe_LSNMI(cover1, cover2):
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
    term_all = (
        h_T_LSNMI(a, W)
        + h_T_LSNMI(b, W)
        + h_T_LSNMI(c, W)
        + h_T_LSNMI(d, W)
    )
    term_bd = h_T_LSNMI(b + d, W)
    term_ac = h_T_LSNMI(a + c, W)
    H_cond = term_all - term_bd - term_ac

    vol_1 = c + d
    vol_0 = a + b
    H_ci = h_T_LSNMI(vol_1, W) + h_T_LSNMI(vol_0, W)

    left = h_T_LSNMI(a, W) + h_T_LSNMI(d, W)
    right = h_T_LSNMI(b, W) + h_T_LSNMI(c, W)

    if left >= right:
        return H_cond, H_ci
    return H_ci, H_ci


def compute_cover_entropies_LSNMI(cover, all_intervals, W_global):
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
    if not cover_true or not cover_pred:
        return 0.0, {"H_true": 0.0, "H_pred": 0.0, "I": 0.0}

    all_intervals, W_global, _ = build_global_temporal_universe_LSNMI(
        cover_true, cover_pred
    )

    if W_global <= 0:
        return 0.0, {"H_true": 0.0, "H_pred": 0.0, "I": 0.0}

    H_true, _ = compute_cover_entropies_LSNMI(cover_true, all_intervals, W_global)
    H_pred, _ = compute_cover_entropies_LSNMI(cover_pred, all_intervals, W_global)

    H_true_given_pred = 0.0
    for Ci in cover_true:
        best_H = None
        for Cj in cover_pred:
            a, b, c, d = pair_volumes_temporal_LSNMI(Ci, Cj, all_intervals, W_global)
            H_ij, _ = conditional_entropy_temporal_LSNMI(a, b, c, d, W_global)
            if best_H is None or H_ij < best_H:
                best_H = H_ij
        H_true_given_pred += (best_H if best_H is not None else 0.0)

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

    nmi = 0.0 if H_max <= 0 else I_val / H_max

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
        detected_cover = convert_layer_to_interval_format(enriched_layer)
        nmi_val, info = nmi_max_temporal_LSNMI(ground_truth_comms, detected_cover)

        results.append({
            "layer": k_layer,
            "detected": enriched_layer,
            "nmi": nmi_val,
            "info": info
        })

    best = max(results, key=lambda x: x["nmi"]) if results else None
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


def run_lsfalo_get_nmi_random(
    clique_file,
    linkstream_file,
    ground_truth_comms,
    N=5,
    sample_ratio=SAMPLE_RATIO,
    missing_mode="none",
    baseline_mode_for_attach="alpha",
    normalization_mode_for_attach="global",
    enrich=False
):
    if sample_ratio is None:
        sample_ratio = SAMPLE_RATIO

    all_nmi = []

    for run in range(N):
        print(
            f"\n🎬 [NMI] Run {run+1}/{N} "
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
            print("ℹ️ [NMI] Enrichment enabled (core adjacency).")
            _, all_nodes, _ = parse_link_stream_edges(linkstream_file)
            temporal_communities_filtered = enrich_core_communities_by_temporal_adjacency(
                temporal_communities_filtered,
                linkstream_file,
                all_nodes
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
            nmi_val, _ = nmi_max_temporal_LSNMI(ground_truth_comms, detected_cover)
            nmi_values.append(nmi_val)

        all_nmi.append(nmi_values)

    max_layers = max(len(v) for v in all_nmi)
    for vals in all_nmi:
        while len(vals) < max_layers:
            vals.append(0.0)

    all_nmi_np = np.array(all_nmi)
    layer_means = np.mean(all_nmi_np, axis=0)
    layer_stds = np.std(all_nmi_np, axis=0)

    for i, (mean, std) in enumerate(zip(layer_means, layer_stds)):
        print(f"📊 [NMI] Layer {i}: Moyenne NMI = {mean:.4f} ± {std:.4f}")

    return layer_means.tolist(), layer_stds.tolist()
