"""Détection et filtrage des communautés temporelles."""

from .intervals import merge_intervals, drop_zero_length_intervals


class UnionFind:
    def __init__(self, elements):
        self.parent = {e: e for e in elements}
        self.rank = {e: 0 for e in elements}

    def find(self, e):
        if self.parent[e] != e:
            self.parent[e] = self.find(self.parent[e])
        return self.parent[e]

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self.rank[ra] > self.rank[rb]:
            self.parent[rb] = ra
        elif self.rank[ra] < self.rank[rb]:
            self.parent[ra] = rb
        else:
            self.parent[rb] = ra
            self.rank[ra] += 1


def ct_overlap(n_i, n_j, c):
    return (
        len(n_i["node_set"].intersection(n_j["node_set"])) >= c
        and n_i["time_interval"][0] < n_j["time_interval"][1]
        and n_j["time_interval"][0] < n_i["time_interval"][1]
    )


def detect_temporal_communities(L, max_level, LS, c=2):
    communities = [[] for _ in range(max_level)]

    for i in range(max_level):
        L_i = L[i] + sum(LS[:i], [])
        elements = [
            (frozenset(concept["node_set"]), concept["time_interval"])
            for concept in L_i
        ]

        uf = UnionFind(elements)

        for idx, (set1, time1) in enumerate(elements):
            for jdx, (set2, time2) in enumerate(elements[idx + 1:], start=idx + 1):
                if ct_overlap(
                    {"node_set": set(set1), "time_interval": time1},
                    {"node_set": set(set2), "time_interval": time2},
                    c
                ):
                    uf.union((set1, time1), (set2, time2))

        group = {}
        for element in elements:
            root = uf.find(element)
            if root not in group:
                group[root] = {"nodes": set(), "time_intervals": {}}
            group[root]["nodes"].update(element[0])
            for node in element[0]:
                group[root]["time_intervals"].setdefault(node, []).append(element[1])

        layer = []
        for g in group.values():
            tv = {}
            for node, ints in g["time_intervals"].items():
                tv[node] = merge_intervals([(b, e) for (b, e) in ints if e > b])
            layer.append({
                "nodes": list(g["nodes"]),
                "temporal_vertices": tv
            })

        communities[i] = layer

    return communities


def filter_small_communities(communities, min_size=3):
    filtered = []
    for level in communities:
        filtered.append([c for c in level if len(c["nodes"]) >= min_size])
    return filtered


def convert_temporal_communities_to_format(temporal_communities):
    communities = []
    node_community_map = {}

    for layer in temporal_communities:
        formatted_layer = []
        for community in layer:
            formatted_community = []
            tv = drop_zero_length_intervals(dict(community.get("temporal_vertices", {})))
            for node, intervals in tv.items():
                formatted_community.append(
                    (int(node), [tuple(map(int, itv)) for itv in intervals])
                )
                node_community_map[node] = node_community_map.get(node, 0) + 1
            formatted_layer.append(formatted_community)
        communities.append(formatted_layer)

    return communities, node_community_map
