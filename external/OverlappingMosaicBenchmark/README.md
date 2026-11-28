Overlapping Mosaic Benchmark:   Synthetic generation of overlapping and temporally coherent communities in link streams
=====================================================================

1. INTRODUCTION
---------------------------------------------------------------------

This repository provides the Overlapping Mosaic Benchmark, a synthetic generator
designed for evaluating dynamic and overlapping community detection algorithms
in link streams.

The benchmark extends the original Mosaic model by enabling:

- overlapping communities in nodes,
- overlapping communities in time,
- combined node–time overlap,
- controlled temporal and structural jitter,
- optional empty / disabled communities (as in the original Mosaic benchmark),
- fully parameterized and reproducible generation.

The benchmark is intended for research, benchmarking, and artifact evaluation
in dynamic network analysis.

=====================================================================

2. LINK STREAM MODEL
---------------------------------------------------------------------

The benchmark generates interval-based link streams.

A temporal interaction is represented as:

(u, v, t)

where nodes u and v interact at time t.

Communities are defined by:
- a set of nodes,
- a continuous time interval.

After generation, some communities can be randomly emptied (disabled) with
probability gamma, reproducing the “empty mosaic” mechanism of the original
Mosaic benchmark.

=====================================================================

3. REPOSITORY STRUCTURE
---------------------------------------------------------------------

OverlappingMosaicBenchmark/

├── README.md
├── requirements.txt
│
├── src/
│   └── overlap_mosaic/
│       ├── __init__.py
│       ├── core.py        (main generator logic)
│       ├── plotting.py    (visualization utilities)
│       └── io.py          (optional export helpers)
│
├── examples/
│   ├── demo_generate.py
│   └── demo_generate_no_plots.py
│
├── figures/   (generated figures, optional)
├── docs/      (documentation, optional)
└── tests/     (unit tests, optional)

=====================================================================

4. INSTALLATION
---------------------------------------------------------------------

Requirements:
- Python 3.8 or higher

Install dependencies:

pip install -r requirements.txt

=====================================================================

5. RUNNING THE GENERATOR
---------------------------------------------------------------------

Default execution (with visualizations):

PYTHONPATH=src python examples/demo_generate.py

Execution without plots (headless / batch usage):

PYTHONPATH=src python examples/demo_generate_no_plots.py

These commands:
- generate an overlapping link stream,
- generate ground-truth communities,
- optionally apply empty mosaics (gamma),
- optionally display visualizations.

=====================================================================

6. COMMAND-LINE INTERFACE
---------------------------------------------------------------------

Display available options:

PYTHONPATH=src python examples/demo_generate.py --help

Example execution:

PYTHONPATH=src python examples/demo_generate.py \
  --nodes 200 \
  --t-end 200 \
  --communities 25 \
  --ot-frac 0.2 \
  --on-frac 0.15 \
  --empty-prob 0.7 \
  --jitter-prob 0.3

=====================================================================

7. PARAMETERS
---------------------------------------------------------------------

Structural parameters:

--nodes
  Number of nodes in the network

--communities
  Approximate number of communities

--min-size
  Minimum number of nodes per community

--min-duration
  Minimum temporal duration of a community

Overlap control:

--ot-frac
  Fraction of temporal overlap between communities

--on-frac
  Fraction of node overlap between communities

Empty mosaics (optional disabling):

--empty-prob
  Probability gamma of emptying (disabling) a community after it is generated.
  This reproduces the “empty mosaic” mechanism of the original Mosaic benchmark.

Jitter (noise):

--jitter-prob
  Probability of perturbing a community

--jitter-time
  Maximum temporal displacement

--jitter-nodes
  Maximum node-index displacement

Reproducibility:

--seed
  Random seed (omit for stochastic runs)

=====================================================================

8. OUTPUT
---------------------------------------------------------------------

Link Stream:

A list of temporal edges of the form:
(u, v, t)

Ground-Truth Communities:

Each community is defined by:
- a node set,
- a time interval,
- an empty/disabled flag (if empty-prob > 0).

These communities can be used to compute supervised evaluation metrics such as:
- F1-score,
- NMI,
- other overlap-aware measures.

=====================================================================

9. VISUALIZATION
---------------------------------------------------------------------

The plotting module provides:

1. A Gantt-style view showing community lifespans.
2. A 2D node–time rectangle view highlighting overlapping structures.

By default, empty/disabled communities are not displayed.

=====================================================================

10. TYPICAL USE CASES
---------------------------------------------------------------------

- Benchmarking dynamic community detection algorithms
- Studying robustness to overlap and noise
- Evaluating temporal resolution effects
- Generating controlled synthetic datasets
- Stress-testing algorithms with empty/absent communities

=====================================================================

11. REPRODUCIBILITY
---------------------------------------------------------------------

- All randomness is controlled by an explicit seed.
- Identical parameters and seed produce identical datasets.
- The geometric construction ensures interpretability.

=====================================================================

12. CITATION
---------------------------------------------------------------------

Citation information will be provided upon paper acceptance.

=====================================================================

13. AUTHORS
---------------------------------------------------------------------

Martin Waffo Kemgne
Christophe Demko
Jean-Loup Guillaume
Karell Bertet

L3i — La Rochelle Université, France

