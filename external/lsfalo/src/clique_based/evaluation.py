"""Évaluation LSFALO pour Clique-Based."""

import os
import time
import matplotlib.pyplot as plt

from .config import (
    USE_CLIQUE_SAMPLING,
    SAMPLING_MODE,
    SAMPLE_RATIO,
    MAX_LATTICE_DEPTH,
)
from .io_utils import (
    parse_cliques_with_min_size,
    write_communities_to_file,
)
from .lattice import build_galois_lattice_from_mcls
from .communities import detect_temporal_communities, filter_small_communities
from .modularity_hybrid import (
    compute_modularity_hybrid_partition_independentN,
    compute_modularity_for_all_layers_hybrid,
    compute_Q_per_layer_once,
)
from .metrics_f1 import compute_f1_for_all_layers
from .metrics_nmi import compute_nmi_for_all_layers_LSNMI


def plot_modularity_per_layer_with_std(
    layer_means,
    layer_stds,
    label="LSFALO",
    color="g",
    save_path=None
):
    x = range(len(layer_means))

    plt.figure(figsize=(8, 5))
    plt.plot(x, layer_means, label=label, color=color)
    lower = [m - s for m, s in zip(layer_means, layer_stds)]
    upper = [m + s for m, s in zip(layer_means, layer_stds)]
    plt.fill_between(x, lower, upper, color=color, alpha=0.2)

    plt.xlabel("Layer")
    plt.ylabel(r"Modularity $Q_{LS}^{\mathrm{hyb}}$")
    plt.title(r"Evolution of hybrid modularity $Q_{LS}^{\mathrm{hyb}}$ per layer")
    plt.legend()
    plt.grid(True)
    plt.tight_layout()

    if save_path:
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path, dpi=300)
        print(f"✅ Plot saved to {save_path}")

    plt.show()
    plt.close()


def plot_hybrid_all_baselines_for_missing_mode(
    temporal_communities_filtered,
    linkstream_file,
    baseline_modes,
    missing_mode,
    normalization_mode="partition",
    save_path=None
):
    plt.figure(figsize=(8, 5))
    x = range(len(temporal_communities_filtered))

    colors = {
        "alpha": "b",
        "one": "g",
        "alpha_max": "r",
        "sqrt_pair": "m",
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
        plt.plot(x, Qs, marker="o", label=f"baseline={bmode}", color=c)

    plt.xlabel("Layer")
    plt.ylabel(r"Modularity $Q_{LS}^{\mathrm{hyb}}$")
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


def run_lsfalo_get_modularities_hybrid(
    clique_file,
    linkstream_file,
    N=5,
    sample_ratio=None,
    missing_mode="none",
    baseline_mode="alpha",
    normalization_mode="partition"
):
    if sample_ratio is None:
        sample_ratio = SAMPLE_RATIO

    all_modularities = []

    for run in range(N):
        print(
            f"\n🎬 Run {run+1}/{N} (baseline={baseline_mode}, missing={missing_mode}, "
            f"norm={normalization_mode}, sampling_mode={SAMPLING_MODE}, "
            f"ratio={sample_ratio}, use_sampling={USE_CLIQUE_SAMPLING})"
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

    import numpy as np
    all_mod_np = np.array(all_modularities)
    layer_means = np.mean(all_mod_np, axis=0)
    layer_stds = np.std(all_mod_np, axis=0)

    for i, (mean, std) in enumerate(zip(layer_means, layer_stds)):
        print(f"📊 Layer {i}: Moyenne Q = {mean:.4f} ± {std:.4f}")

    return layer_means.tolist(), layer_stds.tolist()


def evaluate_lsfalo_for_one_delta(
    clique_file,
    linkstream_file,
    ground_truth_comms,
    missing_mode="adjacency",
    baseline_mode="alpha",
    normalization_mode="global",
    min_clique_size=4,
    min_comm_size=3
):
    print("\n[LSFALO] Évaluation pour :")
    print(f"   LS    = {linkstream_file}")
    print(f"   CLIQ  = {clique_file}")

    t_all_start = time.perf_counter()

    L3 = parse_cliques_with_min_size(
        clique_file,
        k=min_clique_size,
        use_sampling=USE_CLIQUE_SAMPLING,
        sampling_mode=SAMPLING_MODE,
        sample_ratio=SAMPLE_RATIO,
        seed=None
    )

    t_lattice_start = time.perf_counter()
    Lattice, max_level, LS = build_galois_lattice_from_mcls(
        L3,
        max_depth=MAX_LATTICE_DEPTH
    )
    time_lattice = time.perf_counter() - t_lattice_start

    t_comm_eval_start = time.perf_counter()

    temporal_communities = detect_temporal_communities(Lattice, max_level, LS, c=2)
    temporal_communities_filtered = filter_small_communities(
        temporal_communities,
        min_size=min_comm_size
    )

    mod_results, best_mod = compute_modularity_for_all_layers_hybrid(
        linkstream_file,
        temporal_communities_filtered,
        missing_mode=missing_mode,
        baseline_mode=baseline_mode,
        normalization_mode=normalization_mode
    )
    Q_per_layer = [entry["modularity"] for entry in mod_results]

    if ground_truth_comms:
        f1_results, best_f1 = compute_f1_for_all_layers(
            temporal_communities_filtered,
            ground_truth_comms,
            linkstream_file,
            missing_mode=missing_mode,
            baseline_mode_for_attach=baseline_mode,
            normalization_mode_for_attach=normalization_mode
        )
        F1_per_layer = [entry["f1"] for entry in f1_results]
        best_F1_layer = best_f1["layer"]
        best_F1_val = best_f1["f1"]
    else:
        F1_per_layer = [0.0 for _ in Q_per_layer]
        best_F1_layer = None
        best_F1_val = 0.0

    if ground_truth_comms:
        nmi_results, best_nmi = compute_nmi_for_all_layers_LSNMI(
            temporal_communities_filtered,
            ground_truth_comms,
            linkstream_file,
            missing_mode=missing_mode,
            baseline_mode_for_attach=baseline_mode,
            normalization_mode_for_attach=normalization_mode
        )
        NMI_per_layer = [entry["nmi"] for entry in nmi_results]
        best_NMI_layer = best_nmi["layer"]
        best_NMI_val = best_nmi["nmi"]
    else:
        NMI_per_layer = [0.0 for _ in Q_per_layer]
        best_NMI_layer = None
        best_NMI_val = 0.0

    time_comm_eval = time.perf_counter() - t_comm_eval_start
    time_total = time.perf_counter() - t_all_start

    print(f"[LSFALO] Temps treillis       = {time_lattice:.4f} s")
    print(f"[LSFALO] Temps comm+metrics   = {time_comm_eval:.4f} s")
    print(f"[LSFALO] Temps total pipeline = {time_total:.4f} s")

    return {
        "Q_per_layer": Q_per_layer,
        "best_Q_layer": best_mod["layer"],
        "best_Q_val": best_mod["modularity"],
        "F1_per_layer": F1_per_layer,
        "best_F1_layer": best_F1_layer,
        "best_F1_val": best_F1_val,
        "NMI_per_layer": NMI_per_layer,
        "best_NMI_layer": best_NMI_layer,
        "best_NMI_val": best_NMI_val,
        "time_lattice": time_lattice,
        "time_comm_eval": time_comm_eval,
        "time_total": time_total,
        "temporal_communities_filtered": temporal_communities_filtered,
    }


def write_lsfalo_results_for_delta(
    dataset_name,
    delta,
    linkstream_file,
    gt_file,
    clique_file,
    eval_res,
    output_dir,
    variant="CliqueBased",
    missing_mode="adjacency",
    baseline_mode="alpha",
    normalization_mode="global"
):
    os.makedirs(output_dir, exist_ok=True)

    safe_variant = variant.replace(" ", "")
    safe_missing_mode = str(missing_mode).replace(" ", "")

    out_file = os.path.join(
        output_dir,
        f"{dataset_name}_LSFALO_{safe_variant}_missing_{safe_missing_mode}_results_Delta_{delta}.txt"
    )

    Q = eval_res["Q_per_layer"]
    F1 = eval_res["F1_per_layer"]
    NMI = eval_res["NMI_per_layer"]

    with open(out_file, "w") as f:
        f.write("# Algorithm        : LSFALO\n")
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

        f.write("\n# Timing (seconds):\n")
        if "time_lattice" in eval_res:
            f.write(f"# time_lattice     = {eval_res['time_lattice']:.6f}\n")
        if "time_comm_eval" in eval_res:
            f.write(f"# time_comm_eval   = {eval_res['time_comm_eval']:.6f}\n")
        if "time_total" in eval_res:
            f.write(f"# time_total       = {eval_res['time_total']:.6f}\n")

    print(f"[LSFALO-{variant}] Résultats écrits dans : {out_file}")
    return out_file


def write_best_community_file(
    eval_res,
    output_file
):
    best_layer = eval_res["best_Q_layer"]
    best_community = eval_res["temporal_communities_filtered"][best_layer]
    write_communities_to_file(best_community, output_file)
    return output_file
