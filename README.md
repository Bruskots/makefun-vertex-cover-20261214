# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Bruskots/makefun-vertex-cover-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Bruskots/makefun-vertex-cover-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs of up
to 40 vertices, written for least CPU time. The program reads the one
batch file in the input directory (`MAKEFUN_INPUT_DIR`, default
`/input`) and writes one answer per graph, in order, to the matching
`.out` file in the output directory (`MAKEFUN_OUTPUT_DIR`, default
`/output`).

## How it works

Minimum vertex cover is `n - alpha`, where `alpha` is the size of a
maximum independent set, summed over connected components (found by
bitmask frontier expansion). Each component is solved exactly:

- **Bipartite components** (trees, grids, crowns, complete bipartite)
  are two-coloured and answered by Koenig's theorem:
  `alpha = n - size of a maximum matching` (Kuhn augmenting paths).
- **Other components** use branch-and-reduce over Python integer
  bitmasks: degree-0/1 vertices are taken into the independent set, a
  degree-2 vertex in a triangle is taken, and a degree-2 vertex with
  non-adjacent neighbours is *folded* (the three vertices merge into
  one joined to both neighbourhoods, and alpha grows by exactly one).
  Otherwise it branches on a maximum-degree vertex, pruned by a
  greedy clique-partition upper bound with early exit, seeded with a
  greedy lowest-degree-first independent set as incumbent.

Duplicate and reversed edge lines collapse naturally into the
adjacency bitmasks.

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

`bench.py` holds the local stress harness: random graphs checked
against brute force, plus timing batches (random regular, dense,
bipartite, circulant, multipartite, planted, Kneser, Paley, crowns,
complements, Mycielski) mirroring the shapes the bounty describes.
