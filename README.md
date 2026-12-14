# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/brendley224der/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/brendley224der/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs of up to
40 vertices, in pure-stdlib Python. Least CPU wins on
[make.fun](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

`main.py` reads the batch from the only file in `/input` and writes one
answer per graph to `/output/<id>.out`.

Method: minimum vertex cover = N - (maximum independent set size).
Graphs are reduced first (isolated vertices and leaves taken into the
independent set, degree-2 vertices folded), split into connected
components, and each component is finished either by branch-and-reduce
with folding (sparse components) or by a bitmask maximum-clique branch
and bound on the complement graph with a greedy colouring bound.
Vertex sets are Python integers used as bitmasks throughout.
