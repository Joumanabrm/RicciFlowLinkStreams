import sys
import time


def print_commus(communities):
    """
    Displays all the communities in the standard output.
    """
    for id in communities:
        content = communities[id]
        sys.stdout.write("%d : " % id)
        compteur = 0
        for node in sorted(content):
            sys.stdout.write("%d - " % node)
            first = True
            for b, e in content[node]:
                if first:
                    sys.stdout.write("%d %d" % (b, e))
                    first = False
                else:
                    sys.stdout.write(", %d %d" % (b, e))
            compteur += 1
            if compteur < len(content):
                sys.stdout.write(" ; ")
        sys.stdout.write("\n")


def find(i, uf):
    """
    Finds the root of the tree containing node i.
    """
    if uf[i] != i:
        uf[i] = find(uf[i], uf)
    return uf[i]


def union(i, j, uf, rank):
    """
    Proceeds to the union of the tree containing node i, and the one 
    containing node j.
    """
    if j == -1 or i == j:  # -1 for the first (k-1)-clique of the k-clique
        return i
    # Choose the new root according to the rank (i.e. the height of trees)
    if rank[i] < rank[j]:
        uf[i] = j  # does not increase height
        return j
    if rank[j] < rank[i]:
        uf[j] = i  # idem
        return i
    # else : they have the same height, then is has to be increased
    uf[j] = i
    rank[i] += 1
    return i


def mkcom(cknode, b, e, time_com, uf, rank, k):
    """
    Given a k-clique (cknode, [b,e]), proceeds to the update of the
    union-find according to the procedure of the article.
    """
    assert b < e
    p = -1
    for u in cknode:
        kmoc = frozenset([x for x in cknode if x != u])
        assert len(kmoc) == k-1
        bcl, ecl, idcl = time_com[kmoc][-1]
        assert bcl <= b
        if b < ecl:  # time interval intersection must be > 0
            # Then the k-clique is adjacent to a previous one containing this (k-1)-clique
            q = find(idcl, uf)
            p = union(q, p, uf, rank)
            time_com[kmoc][-1] = (bcl, max(e, ecl), p)
        else:
            if p == -1:
                p = len(uf)  # create new community
                uf.append(p)
                assert p == len(rank)
                rank.append(0)
            time_com[kmoc].append((b, e, p))


def main():
    """
    Reads the stream (k-1)-cliques following by the stream of k-cliques
    of the linkstream.

    The two streams have to be separated with the line "X". 

    The format of their lines is "b e nodes" with b,e the start and end 
    time of the clique, and nodes is the nodes of the clique separated 
    with spaces.

    k is given as parameter.

    Temporal k-cliques communities are the printed on the standard output.    
    """

    # Each (k-1)-cliques is a link to others during the time intervals of its k-cliques

    # Time initialization
    t0 = time.time()
    t1 = t0

    k = int(sys.argv[1])
    time_com = dict()
    uf = []
    rank = []  # rank[i] = height of the uf tree whose root is i

    # Reads the set of (k-1)-cliques to initialize the time-community list of each
    for kmoc in sys.stdin:
        if kmoc.strip() == "X":
            break
        data = [int(x) for x in kmoc.split()]
        cl = frozenset(data[2:])
        assert len(cl) == k-1
        time_com[cl] = [(-1, -1, -1)]

    t2 = time.time()
    sys.stderr.write("\nTime initializing Time UF = %.1fs\n\n" % (t2-t1))
    t1 = t2

    # Proceeds to the construction of communities by adding each k-clique
    # following the procedure of the article
    for kc in sys.stdin:
        data = [int(x) for x in kc.split()]
        b, e = data[0], data[1]
        if b == e:  # we consider intersection of intervals > 0
            continue
        cknode = data[2:]

        assert len(cknode) == k
        mkcom(cknode, b, e, time_com, uf, rank, k)

    # Post process communities the union-find to display the communities
    communities = dict()
    # Browse (k-1)-cliques
    for kmoc in time_com:
        # Browse time intervals of this (k-1)-clique
        old_e = -1
        # 1 because the first element is (-1,-1,-1)
        for a in range(1, len(time_com[kmoc])):
            b, e, id = time_com[kmoc][a]
            assert b <= e
            assert old_e <= b
            old_e = e
            # Community of this k-clique during (b,e)
            p = find(id, uf)
            if p not in communities:
                communities[p] = dict()
            # Add its temporal nodes to the community
            for u in kmoc:
                if u not in communities[p]:
                    communities[p][u] = [(b, e)]
                else:
                    found = False
                    for i in range(len(communities[p][u])):
                        bu, eu = communities[p][u][i]
                        assert bu <= eu
                        if max(b, bu) <= min(e, eu):  # intersection of time intervals
                            # beware, it may exceed on the interval after
                            communities[p][u][i] = (min(b, bu), max(e, eu))
                            found = True
                            break
                    if not found:
                        communities[p][u].append((b, e))

    # Merge time intervals when needed
    for p in communities:
        for u in communities[p]:
            communities[p][u].sort(key=lambda x: x[0])
            assert len(communities[p][u]) > 0
            intervals = [communities[p][u][0]]
            for i in range(1, len(communities[p][u])):
                old_b, old_e = intervals[-1]
                b, e = communities[p][u][i]
                assert old_b <= b
                if old_e < b:
                    intervals.append((b, e))
                else:
                    intervals[-1] = (old_b, max(old_e, e))
            communities[p][u] = intervals

    # Displays communities in standard output
    print_commus(communities)

    t2 = time.time()
    sys.stderr.write("Time computing communities = %.1fs\n" % (t2-t1))
    t1 = t2
    sys.stderr.write("Number of %d-clique communities = %d\n" %
                     (k, len(communities)))
    sys.stderr.write("\nTOTAL TIME = %.1fs\n" % (t2-t0))


main()
