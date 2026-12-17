# Minimum Vertex Cover — Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Richkys1/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Richkys1/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

![Python 3.13](https://img.shields.io/badge/python-3.13-blue)
![Exact solver](https://img.shields.io/badge/solver-exact-brightgreen)
![License: MIT](https://img.shields.io/badge/license-MIT-yellow)

A small, dependency-free Python program that answers, for every graph in a
batch, the size of a minimum vertex cover — the fewest vertices that touch
every edge. It is built for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?ref=xmc7n7gx),
where the fastest exact solver wins, so the code cares about microseconds
as much as correctness.

## How it works

The program reads the batch from the single file in `/input` and writes one
answer per graph to the matching file in `/output`. Graphs have at most 40
vertices, so each adjacency row fits in a single Python integer and set
operations on neighbourhoods are single machine-level bit tricks.

For each graph it:

1. Splits the graph into connected components (isolated vertices are free).
2. Solves bipartite components directly: by König's theorem the minimum
   vertex cover equals a maximum matching, found with augmenting paths.
3. Otherwise flips the problem around — a minimum vertex cover is the
   complement of a maximum independent set — and runs branch and bound.
   The candidate set is covered greedily by cliques (an independent set
   takes at most one vertex per clique), the cliques are ordered largest
   first so the resulting prefix bounds prune earlier, and a greedy
   minimum-degree independent set seeds the incumbent.
4. If that bound turns out too weak — it happens on sparse cubic-like
   graphs — the search bails out after a node budget and restarts with
   branch-and-reduce: leaf and degree-2 folding reductions, component
   splitting, and branching on a maximum-degree vertex.

Duplicate edges, in either order, are harmless because adjacency is a
bitmask. The answer for an edgeless graph is 0.

## Checking it

The solver was verified against brute force on thousands of small random
graphs, against known answers for structured graphs (complete and complete
bipartite graphs, odd cycles, Petersen, Kneser, Paley, circulant and
generalized Petersen graphs, crowns, wheels, multipartite graphs), and
against the bounty's public examples, including the 38-graph practice batch
of random regular graphs.

## License

MIT — see [LICENSE](LICENSE).
