[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/makimoto/makefun-minimum-vertex-cover-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/makimoto/makefun-minimum-vertex-cover-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover — Fast Exact Solver

`main.py` (Python 3.13, standard library only, no network) reads a batch of
undirected graphs and writes the exact minimum vertex cover size of each
graph, one integer per line. It is built for the make.fun competition
"Minimum Vertex Cover: Fast Exact Graph Kernel", where every hidden test
must be answered exactly and ranking is by CPU time.

## Input and output contract

- The program runs as `python3 -P -s main.py` and reads the single file in
  the input directory: `$MAKEFUN_INPUT_DIR` when set, otherwise `/input`.
- It writes `<id>.out` into the output directory (`$MAKEFUN_OUTPUT_DIR`,
  otherwise `/output`), where `<id>` is the input file's stem.
- Input format: the first line is `T` (1 ≤ T ≤ 64). Each graph starts with
  a line `N M` (N ≤ 40, vertices `0..N-1`, simple undirected graph),
  followed by `M` lines `u v`.
- Output format: exactly `T` lines, one decimal integer per graph, no
  leading zeros, signs, or extra whitespace. Output is deterministic:
  repeated runs produce byte-identical files.

## Algorithm

Minimum vertex cover is solved through its complement: a set is a vertex
cover exactly when the remaining vertices form an independent set, so
`min cover = N - max independent set`. Each graph is handled as follows.

1. **Components.** The graph is split into connected components; optima of
   the parts add up to the optimum of the whole, and small components are
   far cheaper to solve than the joint graph.
2. **Reductions.** Exact kernel rules shrink each component before any
   branching: isolated vertices drop out, a leaf forces its neighbour into
   the cover, and degree-2 vertices are handled by folding (the standard
   Nemhauser–Trotter style reduction), which preserves the optimum.
3. **Branch and bound.** What remains is solved on bitmask adjacency with
   a branch-and-bound over the independent-set side:
   - a greedy clique cover of the remaining graph gives a coloring-style
     lower bound — cliques are grown with triangle-rich vertices first,
     and the grouping computed for the bound is reused by the expansion;
   - a maximal matching gives a second, independent lower bound;
   - components of maximum degree at most 3 go through a cap-bounded
     branch that returns `min(cap, optimum)`, which is all the caller
     needs once a bound is already known.
   Every bound is a proven lower bound, so pruning never discards the
   optimum and the reported sizes are exact.
4. **Fast paths.** Empty graphs answer 0 immediately, and the process
   exits with `os._exit(0)` after writing, skipping interpreter teardown
   work that would otherwise count against the CPU budget.

## Verification

The solver was validated beyond the competition's public examples:

- byte-exact agreement on all public cases (brief, edges, practice);
- exhaustive agreement with brute force on every labelled graph up to
  7 vertices, plus thousands of random graphs;
- agreement with two independently written reference solvers (a
  matching-bounded branch-and-bound and a meet-in-the-middle maximum
  clique oracle) on adversarial suites: dense graphs, complete bipartite
  graphs, regular graphs up to degree 13, sparse graphs, and relabelled
  variants of all of them;
- adversarial review rounds checked the folding invariant, the
  cap-branch contract, and the clique-grouping reuse for soundness.

## Repository layout

- `main.py` — the solver (the entry point the grader runs).
- `README.md` — this document.
- `LICENSE` — MIT license.

## Performance notes

Startup dominates at this problem size: a do-nothing Python 3.13 program
already costs ≈18 ms of CPU under the grader's accounting, and the public
practice batch (38 graphs, 5,920 edges) completes in ≈32 ms total CPU.
The remaining time is split between parsing and the branch-and-bound, and
the design choices above — component splitting, folding, the reused
clique grouping, and the matching bound — were each kept only where
paired measurements on the practice batch and the adversarial suites
showed a real improvement.
