"""Pipeline multi-Δ / multi-datasets pour LSFALO Clique-Based."""

import os
import re

from .evaluation import (
    evaluate_lsfalo_for_one_delta,
    write_lsfalo_results_for_delta,
)
from .io_utils import parse_lscpm_file_to_temporal_comms


def evaluate_lsfalo_for_all_deltas_in_folder(
    delta_dir,
    dataset_name,
    ls_suffix="_interval_increasing_without_loop_normalized.edges",
    missing_mode_lsfalo="adjacency",
    baseline_mode_lsfalo="alpha",
    norm_mode_lsfalo="global",
    lsfalo_variant="CliqueBased",
    deltas_subset=None
):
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

        m = re.search(rf"^{re.escape(dataset_name)}_Delta_(\d+)_", fname)
        if not m:
            print(f"⚠️ Impossible d'extraire Δ depuis : {fname}")
            continue

        delta = int(m.group(1))

        if deltas_subset is not None and delta not in deltas_subset:
            continue

        print("\n" + "#" * 80)
        print(f"🔎 ÉVALUATION POUR {dataset_name}, Δ = {delta}")
        print("#" * 80)

        clique_file = ls_path.replace(".edges", ".txt")

        if not os.path.exists(clique_file):
            print(f"⚠️ Fichier de cliques introuvable : {clique_file}")
            continue

        gt_file = os.path.join(
            delta_dir,
            f"{dataset_name}_Delta_{delta}_GT_interval_communities.txt"
        )
        if not os.path.exists(gt_file):
            print(f"⚠️ Fichier GT introuvable : {gt_file}")
            continue

        gt_cover = parse_lscpm_file_to_temporal_comms(gt_file)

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
            variant=lsfalo_variant,
            missing_mode=missing_mode_lsfalo,
            baseline_mode=baseline_mode_lsfalo,
            normalization_mode=norm_mode_lsfalo
        )

        summary[delta] = {
            "LSFALO_results_file": lsfalo_results_file,
            "LSFALO_eval": lsfalo_eval
        }

    return summary
