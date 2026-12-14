# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Gyokuen01/min-vertex-cover-fast-exact/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Gyokuen01/min-vertex-cover-fast-exact/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd):
given a batch of up to 64 undirected graphs of up to 40 vertices, print
the exact minimum vertex cover size of each, least CPU wins.

## How it works

`main.py` is pure Python 3 standard library. Vertices are bits of a
Python `int`, so neighbourhood operations are single machine-word-ish
bitwise ops. Per graph:

1. **Kernel** — repeatedly take a vertex of degree at most 1 into a
   maximum independent set (always safe), stripping trees and paths
   whole.
2. **Components** — split the remaining core and solve each part apart.
3. **Bipartite parts** are settled by Koenig's theorem: minimum vertex
   cover equals maximum matching (Kuhn's augmenting-path algorithm).
4. **Sparse cores** use branch and bound on a vertex of most neighbours
   (leave it out of the independent set, or take it), bounded by a
   greedy clique cover of the vertices left.
5. **Denser cores** become a maximum-clique search on the complement
   graph with a greedy-colouring bound, vertices ordered by degeneracy
   of the complement.

A dynamic greedy independent set (always take a vertex of fewest
neighbours left) provides a strong incumbent so both searches prune
early. The answer is `N` minus the maximum independent set size.

## Running

In grading the program reads the batch from `/input/<id>.in` and writes
one integer per line to `/output/<id>.out`. For the public sample it
also works over stdin:

```sh
python3 main.py < sample.txt
# 3
# 3
# 2
```

Input: line 1 is `T`; each graph is a line `N M` followed by `M` edge
lines `u v`. Duplicate edges are harmless (adjacency is a bitmask).
