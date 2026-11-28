"""Construction du treillis de Galois pour Clique-Based."""

import time
from collections import defaultdict


def build_galois_lattice_from_mcls(cliques, max_depth=None):
    start = time.perf_counter()

    L = [[{"node_set": set(c[1]), "time_interval": (c[0][0], c[0][1])} for c in cliques]]
    LS = []
    k = 1

    while True:
        if max_depth is not None and k > max_depth:
            break

        current = L[k - 1]
        new_layer = []
        seen = set()
        node_to_concepts = defaultdict(set)

        for idx, c in enumerate(current):
            for u in c["node_set"]:
                node_to_concepts[u].add(idx)

        already = set()
        for i, ci in enumerate(current):
            related = set()
            for u in ci["node_set"]:
                related.update(node_to_concepts[u])

            for j in related:
                if j <= i or (i, j) in already:
                    continue
                already.add((i, j))
                cj = current[j]

                t_start = max(ci["time_interval"][0], cj["time_interval"][0])
                t_end = min(ci["time_interval"][1], cj["time_interval"][1])
                if t_start >= t_end:
                    continue

                nodes = ci["node_set"].intersection(cj["node_set"])
                if not nodes:
                    continue

                key = (frozenset(nodes), (t_start, t_end))
                if key in seen:
                    continue

                seen.add(key)
                new_layer.append({
                    "node_set": nodes,
                    "time_interval": (t_start, t_end)
                })

        filtered = []
        sorted_layer = sorted(
            new_layer,
            key=lambda x: (
                len(x["node_set"]),
                x["time_interval"][1] - x["time_interval"][0]
            ),
            reverse=True
        )

        for ci in sorted_layer:
            keep = True
            for cj in filtered:
                if (
                    ci["node_set"].issubset(cj["node_set"])
                    and ci["time_interval"][0] >= cj["time_interval"][0]
                    and ci["time_interval"][1] <= cj["time_interval"][1]
                ):
                    keep = False
                    break
            if keep:
                filtered.append(ci)

        U = set().union(*(c["node_set"] for c in filtered)) if filtered else set()
        label_set = []
        for concept in current:
            label = concept["node_set"] - U
            if label:
                label_set.append({
                    "node_set": concept["node_set"],
                    "time_interval": concept["time_interval"],
                    "label_set": label
                })

        LS.append(label_set)

        if not filtered:
            break

        L.append(filtered)
        k += 1

    print(
        f"✅ Treillis construit en {time.perf_counter() - start:.3f}s "
        f"(jusqu’au niveau {k - 1}, max_depth={max_depth})"
    )
    return L, k, LS
