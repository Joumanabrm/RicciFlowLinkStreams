#!/usr/bin/env python3
"""Script de lancement simple pour un seul dataset / un seul delta (Clique-Based)."""

import os
import sys

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if PROJECT_ROOT not in sys.path:
    sys.path.insert(0, PROJECT_ROOT)

from src.clique_based.evaluation import (
    evaluate_lsfalo_for_one_delta,
    write_lsfalo_results_for_delta,
)
from src.clique_based.io_utils import parse_lscpm_file_to_temporal_comms


def main():
    dataset_name = "HSD11"
    delta = 600
    delta_dir = os.path.join(PROJECT_ROOT, "data", "examples", "HSD11_delta_600")

    linkstream_file = os.path.join(
        delta_dir,
        f"{dataset_name}_Delta_{delta}_interval_increasing_without_loop_normalized.edges"
    )
    clique_file = linkstream_file.replace(".edges", ".txt")
    gt_file = os.path.join(
        delta_dir,
        f"{dataset_name}_Delta_{delta}_GT_interval_communities.txt"
    )

    ground_truth_comms = parse_lscpm_file_to_temporal_comms(gt_file)

    eval_res = evaluate_lsfalo_for_one_delta(
        clique_file=clique_file,
        linkstream_file=linkstream_file,
        ground_truth_comms=ground_truth_comms,
        missing_mode="attach_Q",
        baseline_mode="one",
        normalization_mode="global",
    )

    write_lsfalo_results_for_delta(
        dataset_name=dataset_name,
        delta=delta,
        linkstream_file=linkstream_file,
        gt_file=gt_file,
        clique_file=clique_file,
        eval_res=eval_res,
        output_dir=delta_dir,
        variant="CliqueBased",
        missing_mode="attach_Q",
        baseline_mode="one",
        normalization_mode="global",
    )


if __name__ == "__main__":
    main()
