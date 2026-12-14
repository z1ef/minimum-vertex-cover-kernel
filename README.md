# minimum-vertex-cover-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/z1ef/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/z1ef/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs (1–40 vertices each), in pure Python 3.13 with the standard library only. The program reads a batch from `/input/<id>.in` and writes one integer per graph — the size of a minimum vertex cover — to `/output/<id>.out`. Per graph it builds adjacency bitmasks (repeated and reversed edges collapse into one), splits the graph into connected components with a bit-parallel flood fill that also 2-colors each component, and solves bipartite components directly by König's theorem (maximum matching). Other components are kernelized with safe reductions for maximum independent set (isolated vertices, leaves, and degree-2 vertices whose neighbors are adjacent), split again, and finished exactly: bipartite kernels by König, the rest by a bitmask branch-and-bound maximum-clique search on the complement graph with a greedy-coloring bound (an MCS-style search), a dynamic-greedy starting bound on hard instances, and low-degree candidate pruning when the complement is sparse. The cover size is the component size minus the independent set size; isolated vertices never enter a cover.

## Run it

```sh
python3 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=3p1xdg1h&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
