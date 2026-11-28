from overlap_mosaic import ModularLinkStreamOverlappingV3Geom
import argparse


def parse_args():
    parser = argparse.ArgumentParser(
        description="Overlapping Mosaic Benchmark (Geometric V3) — overlap + jitter"
    )

    # Global structure
    parser.add_argument("--nodes", type=int, default=100, help="Number of nodes")
    parser.add_argument("--t-start", type=float, default=0.0, help="Start time")
    parser.add_argument("--t-end", type=float, default=100.0, help="End time")
    parser.add_argument("--communities", type=int, default=20, help="Approximate number of communities")

    # Overlap
    parser.add_argument("--ot-frac", type=float, default=0.10, help="Temporal overlap fraction")
    parser.add_argument("--on-frac", type=float, default=0.10, help="Node overlap fraction")

    # Community constraints
    parser.add_argument("--min-size", type=int, default=4, help="Minimum community size")
    parser.add_argument("--min-duration", type=float, default=5.0, help="Minimum community duration")

    # Jitter
    parser.add_argument("--jitter-prob", type=float, default=0.0, help="Probability of jitter")
    parser.add_argument("--jitter-time", type=float, default=2.5, help="Max jitter in time")
    parser.add_argument("--jitter-nodes", type=int, default=2, help="Max jitter in node indices")

    # Random seed
    parser.add_argument("--seed", type=int, default=None, help="Random seed (None = random)")
    # empty probability
    parser.add_argument("--empty-prob", type=float, default=0.7,
                    help="Probability of emptying a community (gamma)")


    return parser.parse_args()



# ===== Demo V3 Geometric Overlap + JITTER + COLORS =====

# Read CLI arguments
args = parse_args()

number_of_nodes = args.nodes
t_start, t_end = args.t_start, args.t_end
approx_order_of_communities = args.communities

gamma_empty_mosaics = 0.7
alpha = 0.5
beta  = 0.5
lambda_in  = 0.4
lambda_ext = 0.1

ot_frac = args.ot_frac
on_frac = args.on_frac

min_comm_size = args.min_size
min_duration  = args.min_duration

keep_contiguous = True

move_prob       = args.jitter_prob
move_time_max   = args.jitter_time
move_nodes_max  = args.jitter_nodes





# IMPORTANT : seed=None => non déterministe ; mets une valeur pour reproduire

M = ModularLinkStreamOverlappingV3Geom(number_of_nodes, t_start, t_end, seed=args.seed)


# 1) Scénario (split + extension + jitter)
M.random_scenario_overlapping_geom(
    approx_order_of_communities=approx_order_of_communities,
    ot_frac=ot_frac,
    on_frac=on_frac,
    min_comm_size=min_comm_size,
    min_duration=min_duration,
    random_pick=True,
    keep_contiguous=keep_contiguous,
    move_prob=move_prob,
    move_time_max=move_time_max,
    move_nodes_max=move_nodes_max
)

# 2) Vidage

M.empty_mosaics(gamma=args.empty_prob)


# 3–4) Backbones + 5–6) Poisson
M.generate_edges(alpha, beta, lambda_in, lambda_ext)

# Résumés
discrete_edges_mosaic_overlapping = M.temporal_edges
discrete_communities_mosaic_overlapping = {
    cid: comm for cid, comm in M.communities.items()
    if (not comm.empty) and len(comm.nodes) >= min_comm_size
}

print(f"Non-empty communities: {len(discrete_communities_mosaic_overlapping)} / {len(M.communities)} total")
print(f"Temporal edges generated: {len(discrete_edges_mosaic_overlapping)}")
print("Temporal edges (sample):", discrete_edges_mosaic_overlapping[:15])

print("\nSample communities:")
for cid, comm in list(discrete_communities_mosaic_overlapping.items())[:5]:
    print(f"  '{cid}': {comm}")

# Plots
M.plot_gantt(alpha_fill=0.35)
M.plot_rectangles(alpha_fill=0.25, warn_noncontig=True)

