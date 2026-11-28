#!/usr/bin/env python3
"""Script de lancement multi-Δ pour LSFALO Random-Based."""

import os
import sys

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if PROJECT_ROOT not in sys.path:
    sys.path.insert(0, PROJECT_ROOT)

from src.random_based.pipeline import evaluate_lsfalo_for_all_deltas_in_folder


def main():
    data_dir = os.path.join(PROJECT_ROOT, "data", "examples", "HSD11_delta_600")

    DELTAS_TO_RUN = [600]

    DATASETS = [
        (data_dir, "HSD11"),
    ]

    all_summaries = {}

    for delta_dir, dataset_name in DATASETS:
        summary = evaluate_lsfalo_for_all_deltas_in_folder(
            delta_dir=delta_dir,
            dataset_name=dataset_name,
            ls_suffix="_interval_increasing_without_loop_normalized.edges",
            missing_mode_lsfalo="attach_Q",
            baseline_mode_lsfalo="cm",
            lsfalo_variant="RandomBased",
            deltas_subset=DELTAS_TO_RUN,
        )
        all_summaries[dataset_name] = summary

    print("\n\n✅ ÉVALUATION MULTI-Δ + MULTI-DATASETS LSFALO RANDOM-BASED TERMINÉE.")
    for ds, summary in all_summaries.items():
        print(f"\nDataset {ds} :")
        for delta, info in sorted(summary.items()):
            print(f"  Δ = {delta} :")
            print(f"     LSFALO -> {info['LSFALO_results_file']}")


if __name__ == "__main__":
    main()
