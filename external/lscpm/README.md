# LSCPM: communities in Link Stream by Clique Percolation Method

In this repository are two codes: one to enumerate the maximal k-cliques of a given link stream, and one to enumerate its LCPM communities.

A maximal k-clique is a pair `(Ck,I)` where `Ck` is a set of `k` vertices, and `I` is a maximal time interval during which all vertices of `Ck` are connected with each other.

Two k-cliques are said to be adjacent if they share k-1 vertices over a non-zero time interval. 

An LSCPM community is the set of temporal vertices of a maximal set of k-cliques, such that each k-clique can reach the others through a series of adjacent k-cliques.

## Format of the input link stream file

The codes use as input a file representing a link stream, `linkstream.txt`. Each link must be represented by a line in the file :

`b e u v`

with:

- `b` : start time of the link
- `e` : end time of the link
- `u` and `v`: vertices of the link

##### Format:

- Links must be sorted by increasing `b`.
- Links on same vertices must not overlap in time. That is, if there are two links `(b,e,u,v)` and `(b',e',u,v)`, then `[b,e] ∩ [b',e'] = ∅ `.

Examples of link stream files are given in the directory `data-example`.

## k-clique enumeration

The code `LS_kCliques.py` takes as argument an integer `k>=2` and the link stream file `linkstream.txt`, and it enumerates on the standard output all its maximal k-cliques, one per line.

#### Output formatting

Each line contains a maximal k-clique, of the form :

`b e u1 u2 ... uk` 

where `u1, u2, ..., uk` are k vertices which form a clique on the maximal time interval `[b,e]`.

Example : `68 72 3 12 6` is a maximal 3-clique which starts at time 68, ends at time 72, and whose vertices are 3, 12 and 6.

#### Execution

`python3 LS_kCliques.py linkstream.txt k`


## LSCPM communities

The code `LS_CPM.py` reads on the standard input the (k-1)-cliques of the link stream `linkstream.txt`, followed by "X", then by the k-cliques of the link stream. It performs the percolation of these k-cliques and prints on the standard output the set of LSCPM communities.

The computation time and the number of communities are displayed on the error output.

#### Output formatting

Each line of the output stands for an LSCPM community, of the form :

`id : u1 - b1 e1, be e2, ... ; u2 - b3 e3, ... ; ...`

where `id` is the identifier of the community; `u1` is a vertex belonging to this community at time intervals `[b1,e1]`, `[b2,e2]`, ... ; etc.

Example : `125 : 1 - 3 5, 8 12 ; 2 - 3 5, 8 12 ; 3 - 3 5, 8 12` is an LSCPM community with ID 125, containing the three vertices 1, 2 and 3 during the time intervals [3,5] and [8,12].

#### Execution

This procedure can be directly executed using the `lscpm.sh` script:

`bash lscpm.sh linkstream.txt k`

Without this script, the execution is done with the following line:

`(python3 LS_kCliques.py linkstream.txt k-1; echo "X" ; python3 LS_kCliques.py linkstream.txt k) | python3 LS_CPM.py k`
