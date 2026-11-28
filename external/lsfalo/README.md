# LSFALO2 — Detecting Dynamic Overlapping Communities in Link Streams

This repository contains the implementation of **LSFALO2**, a research codebase for detecting and evaluating overlapping dynamic communities in **link streams** using **Formal Concept Analysis (FCA)**.

The repository currently contains two LSFALO variants:

1. **Clique-Based**
   - community evaluation based on the hybrid link-stream modularity

2. **Random-Based**
   - community evaluation based on a random-degree modularity

Both variants also support:

- temporal F1-score
- temporal NMI
- single-delta evaluation
- multi-delta evaluation


==================================================
PROJECT STRUCTURE
==================================================

lsfalo2/

README.md
requirements.txt
.gitignore

data/
examples/
HSD11_delta_600/

docs/

notebooks/
clique_based/
random_based/

results/
clique_based/
random_based/

scripts/
__init__.py

clique_based/
__init__.py
run_multidelta.py
run_single_delta.py

random_based/
__init__.py
run_multidelta.py
run_single_delta.py

src/

clique_based/
__init__.py
config.py
intervals.py
io_utils.py
lattice.py
communities.py
missing_nodes.py
modularity_hybrid.py
metrics_f1.py
metrics_nmi.py
evaluation.py
pipeline.py

random_based/
__init__.py
config.py
intervals.py
io_utils.py
lattice.py
communities.py
missing_nodes.py
modularity_random.py
metrics_f1.py
metrics_nmi.py
evaluation.py
pipeline.py


==================================================
OVERVIEW
==================================================

LSFALO detects communities in link streams using the following pipeline:

1. Parse maximal temporal cliques
2. Build a Galois lattice from these cliques
3. Detect communities using a temporal overlap relation between concepts
4. Evaluate the resulting communities

Two evaluation paradigms are included:

- Clique-Based:
  hybrid link-stream modularity

- Random-Based:
  random-degree modularity

Both paradigms also compute:

- temporal F1-score
- temporal NMI


==================================================
INPUT FILES
==================================================

1) Link stream file (.edges)

Each line contains:

b e u v

where:

- b = start time
- e = end time
- u = first node
- v = second node

Example:

54160 57665 37 100
54180 57325 57 66
54200 57325 24 47


--------------------------------------------------

2) Maximal clique file (.txt)

Each line contains:

b e u1 u2 ... uk

where [b, e] is the clique interval and u1 ... uk are the clique nodes.

Example:

54720 57865 24 12 13
54740 57865 121 114


--------------------------------------------------

3) Ground-truth community file (.txt)

The parser currently expects an LSCPM-like community format:

id : node1 - b1 e1 ; node2 - b2 e2 ; ...

Example:

1 : 89 - 323340 326445 ; 35 - 323380 326905 ; 5 - 323320 326785
2 : 24 - 324830 327755 ; 26 - 324830 327755 ; 75 - 325270 327755


==================================================
EXAMPLE DATA INCLUDED IN THE REPOSITORY
==================================================

A small reproducible test case is included in:

data/examples/HSD11_delta_600/

This folder contains:

- HSD11_Delta_600_interval_increasing_without_loop_normalized.edges
- HSD11_Delta_600_interval_increasing_without_loop_normalized.txt
- HSD11_Delta_600_GT_interval_communities.txt

These files allow direct testing of both variants without modifying paths.


==================================================
INSTALLATION
==================================================

1) Create a virtual environment:

python3 -m venv .venv

2) Activate it:

source .venv/bin/activate

3) Upgrade pip:

pip install --upgrade pip

4) Install requirements:

pip install -r requirements.txt


==================================================
REQUIREMENTS
==================================================

Main Python dependencies:

- numpy
- matplotlib

The rest of the code uses only the Python standard library.


==================================================
HOW TO RUN THE CODE
==================================================

Always run commands from the project root:

cd ~/lsfalo2


--------------------------------------------------
A) CLIQUE-BASED
--------------------------------------------------

1) Run the example on a single delta:

python3 -m scripts.clique_based.run_single_delta

2) Run the example in multi-delta mode:

python3 -m scripts.clique_based.run_multidelta


--------------------------------------------------
B) RANDOM-BASED
--------------------------------------------------

1) Run the example on a single delta:

python3 -m scripts.random_based.run_single_delta

2) Run the example in multi-delta mode:

python3 -m scripts.random_based.run_multidelta


==================================================
OUTPUT FILES
==================================================

The code writes result files in the data/examples folder used for the run.

Typical Clique-Based output:

HSD11_LSFALO_CliqueBased_missing_attach_Q_results_Delta_600.txt

Typical Random-Based output:

HSD11_LSFALO_RandomBased_baseline_cm_missing_attach_Q_results_Delta_600.txt

These files contain:

- modularity per layer
- temporal F1-score per layer
- temporal NMI per layer
- best layer according to each metric
- timing information


==================================================
CURRENT IMPLEMENTATION NOTES
==================================================

1) This repository contains both:
   - Clique-Based LSFALO
   - Random-Based LSFALO

2) The current public scripts are centered on LSFALO.

3) LSCPM-style community parsing is still supported because the ground truth
   files are read using that format.

4) The included example dataset is designed to allow immediate local testing.


==================================================
REPRODUCIBILITY
==================================================

To reproduce the included example from scratch:

cd ~/lsfalo2
source .venv/bin/activate
python3 -m scripts.clique_based.run_multidelta
python3 -m scripts.random_based.run_multidelta

If everything is correctly installed, both commands should run on the example
dataset stored in:

data/examples/HSD11_delta_600/


==================================================
AUTHORS
==================================================

Martin WAFFO KEMGNE
Christophe DEMKO
Jean-Loup GUILLAUME
Karell BERTET

L3i Laboratory
La Rochelle Université
France


==================================================
CITATION
==================================================

If you use this repository, please cite the corresponding paper:

Detecting and Evaluating Overlapping Dynamic Communities in Link Streams:
A Formal Concept Analysis-Based Method and a New Benchmark


==================================================
STATUS
==================================================

Active research code for the updated LSFALO paper.
