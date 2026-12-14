# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/m1651/makefun-minimum-vertex-cover/rank.svg)](https://make.fun/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/m1651/makefun-minimum-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only).

Approach: the cover size is `N` minus the size of a maximum independent
set. Adjacency is stored as integer bitmasks (duplicate edges collapse
naturally). The core search is a Tomita-style branch and bound on the
complement graph: remaining vertices are partitioned greedily into
cliques, which bounds how many more independent vertices a branch can
add. Around it sit reductions for the structured cases: connected
components are solved separately, sparse bipartite graphs are settled
by maximum matching (Koenig's theorem), simplicial vertices are peeled
before the search, very sparse graphs take degree-at-most-one vertices
as they appear during the search, and medium-density graphs with widely
varying degrees are relabelled in increasing degree order. Input is
parsed in bulk from bytes; the program reads the sole file in the input
directory (`MAKEFUN_INPUT_DIR`, falling back to `/input`) and writes one
answer per line to the matching file in the output directory.
