[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/fengzhengshi-max/vertexcover-d14pm/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/fengzhengshi-max/vertexcover-d14pm/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# vertexcover-d14pm — Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only, no network).
`main.py` reads the batch from `/input/<id>.in` and writes one integer per
graph to `/output/<id>.out`; with no `/input` it falls back to stdin/stdout
for the public sample check.

## Algorithm

Per graph, all data held in Python-int bitmasks:

1. **Isolated vertices are dropped** — they belong to no cover.
2. **Component decomposition** by bitmask BFS; component covers add up, so
   disjoint unions collapse into tiny subproblems.
3. **Bipartite components** are detected during the same BFS (an edge inside
   one BFS colour class proves an odd cycle) and solved in polynomial time
   via König's theorem: minimum vertex cover = maximum matching, found with
   Kuhn's augmenting-path algorithm. Trees, grids, crowns and bipartite
   graphs never reach the exponential search.
4. **Other components** are solved as a maximum independent set — a maximum
   clique in the complement graph — with Tomita's MCQ branch and bound:
   greedy colouring of the complement (colour classes are cliques of the
   original graph) bounds every branch, vertices are relabelled by
   increasing degree first so colour classes seed with the hardest vertices,
   and a min-degree greedy independent set provides the initial incumbent.

Duplicate edges are absorbed by the bitmask adjacency. The answer is exact
on every input; the design goal is least CPU time on hard instances
(random regular graphs, dense and sparse random graphs, structured
families), which the component split, bipartite shortcut and colouring
bound each cut down in a different regime.

## License

MIT — see `LICENSE`.
