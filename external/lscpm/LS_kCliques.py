import sys
import time


def LSaddEnd(linkstream_file):

    ls_end = []

    addlink = []
    dellink = []

    old_b = -1

    with open(linkstream_file, "r") as ls:
        for line in ls:
            b, e, u, v = [int(x) for x in line.split()]
            u, v = min(u, v), max(u, v)

            assert b >= old_b
            old_b = b

            addlink.append((b, e, u, v))
            dellink.append((e, u, v))

    dellink.sort()

    ia = 0
    id = 0
    while ia < len(addlink):
        ba, ea, ua, va = addlink[ia]
        ed, ud, vd = dellink[id]
        if ba <= ed:
            ls_end.append((ba, ea, ua, va))
            ia += 1
        else:
            ls_end.append((ed, ud, vd))
            id += 1

    return ls_end


def kcliques(l, cknode, Cand, b, e, Ndir, Te, cpt):

    if l == 1:
        for u in Cand:
            cknode[0] = u

            e1 = e
            for i in range(l, len(cknode)):
                x = cknode[i]
                u1, x1 = min(u, x), max(u, x)
                e1 = min(e1, Te[(u1, x1)])
            cpt[0] += 1
            sys.stdout.write("%d %d " % (b, e1))
            for x in cknode:
                sys.stdout.write("%d " % x)
            sys.stdout.write("\n")
        return

    for u in Cand:
        e1 = e
        for i in range(l, len(cknode)):
            x = cknode[i]
            u1, x1 = min(u, x), max(u, x)
            e1 = min(e1, Te[(u1, x1)])
        cknode[l-1] = u
        kcliques(l-1, cknode, Cand & Ndir[u], b, e1, Ndir, Te, cpt)


def kcliques_from_stream(linkstream_end, k, cpt):

    Te = dict()  # link en time
    N = dict()  # neighborhood of the nodes (graph)
    Ndir = dict()  # directed graph
    cknode = [0]*k

    for link in linkstream_end:

        if len(link) == 3:
            e, u, v = link
            # Remove link
            N[u].remove(v)
            N[v].remove(u)
            assert u < v
            Ndir[u].remove(v)
            del Te[(u, v)]

        else:
            assert len(link) == 4
            b, e, u, v = link

            # Add link
            if u in N:
                N[u].add(v)
            else:
                N[u] = {v}
            if v in N:
                N[v].add(u)
            else:
                N[v] = {u}
            Te[(u, v)] = e
            # Directed graph for kclique algo
            if u in Ndir:
                Ndir[u].add(v)
            else:
                Ndir[u] = {v}
            if v not in Ndir:
                Ndir[v] = set()

            # Compute (k-2)-cliques
            cknode[k-1] = u
            cknode[k-2] = v
            kcliques(k-2, cknode, N[u] & N[v], b, e, Ndir, Te, cpt)


def main():

    assert len(sys.argv) == 3

    k = int(sys.argv[2])

    # # Time initialization
    # t0 = time.time()
    # t1 = t0

    #####################
    # Compute k-cliques #
    #####################

    linkstream_file = sys.argv[1]

    if k == 2:
        with open(linkstream_file, 'r') as lsf:
            for line in lsf:
                sys.stdout.write(line)
        return

    linkstream_end = LSaddEnd(linkstream_file)

    cpt = [0]  # clique counter
    kcliques_from_stream(linkstream_end, k, cpt)

    # t2 = time.time()
    # sys.stderr.write("Time computing cliques = %.1fs\n" % (t2-t1))
    # t1 = t2

    # sys.stderr.write("Number of %d-cliques = %d\n" % (k, cpt[0]))

    # sys.stderr.write("\nTOTAL TIME = %.1fs\n" % (t2-t0))


main()
