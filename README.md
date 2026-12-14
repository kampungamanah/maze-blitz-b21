# 64-Maze Blitz — Fastest Python Solver

[![make.fun bounty](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/kampungamanah/maze-blitz-b21/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/kampungamanah/maze-blitz-b21/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Entry for the make.fun bounty [64-Maze Blitz: Fastest Python Solver Wins](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142).

`main.py` (Python 3.13, standard library only) reads a batch of up to 64 grid
mazes from the `.in` file in the input directory (`$MAKEFUN_INPUT_DIR`, else
`/input`) and writes one answer per maze to the matching `.out` file in the
output directory (`$MAKEFUN_OUTPUT_DIR`, else `/output`): the exact minimum
number of 4-directional steps from `S` to `E`, or `-1` if unreachable.

## Algorithm

Exact shortest path, in three layers. Every layer is exact; the choices
only affect speed.

**Shortcuts first**, gated by a sampled wall density (three spread rows,
so the gate itself costs ~1 µs):

- A **monotone greedy walk** in straight runs, then a capped **monotone
  DFS** with backtracking. Both take only Manhattan-reducing steps, so
  any path they find has length equal to the Manhattan distance — a
  lower bound no path can beat — and settles the maze with no search.
  The DFS cap (Manhattan + 40 or +110 pops by density) bounds the cost
  when no monotone path exists.
- A bounded **flood from E**: if E's reachable pocket exhausts within
  48 cells without reaching S, the answer is `-1`.

**Then one of two engines**, chosen by **junction density** — the share
of open cells with 3+ open neighbours, computed with a handful of
bigint operations over a one-bit-per-cell packing of the maze (built
with a single `bytes.translate` + base-2 `int()` parse):

1. **Bit-parallel bidirectional BFS** (fan-out mazes: open grids, random
   walls, rooms, caves — junction ratio ≥ 0.14). Expanding a whole BFS
   level is four bigint shifts + OR/AND executed in C, so a level costs
   nearly the same however wide the frontier is. The smaller frontier
   expands first (one `bit_count` per level tracks sizes); the first
   expansion whose new cells touch the other frontier gives the exact
   optimum, and the meeting test is skipped while the two depths sum
   to less than the Manhattan bound.
2. **Corridor Dijkstra** (corridor mazes: perfect, serpentine, spiral —
   ratio < 0.14). Junctions plus `S` and `E` become graph nodes;
   maximal degree-2 chains between them collapse into weighted edges
   walked on demand (straight-first, each corridor walked at most once
   across both sides). Bidirectional Dijkstra over a few hundred nodes
   replaces per-cell BFS over thousands of corridor cells; a pure
   serpentine becomes a single edge walked in one pass. Junction cells
   are enumerated by scanning the junction bitset's bytes, not by
   repeated lowest-set-bit extraction (each bigint op spans the whole
   maze, which made enumeration the dominant cost on perfect mazes).

Parsing is a single `bytes.split()` over the whole input; output is built
with `str.join`. No per-cell Python objects are allocated in any hot loop.

## Benchmarks

Local measurements (Python 3.12 on the build machine; the grader runs
Python 3.13). Each suite is 16 mazes of ~120×120 (~230,000 cells, the
size of a heavy hidden test), except Small (64 tiny mazes) and Mixed
(32 mazes of random size). "Solver only" is best-of-11 in-process runs
of `solve_batch`; "End to end" is best-of-15 subprocess runs including
interpreter start-up, the regime the 0.75 s per-test cap measures.

| Suite | Solver only | End to end |
| --- | ---: | ---: |
| Open grids 120×120 | 0.6 ms | 33.1 ms |
| Random walls p=0.15 | 2.5 ms | 35.0 ms |
| Random walls p=0.30 | 10.0 ms | 42.9 ms |
| Random walls p=0.45 | 1.0 ms | 33.8 ms |
| Perfect mazes 119×119 | 22.8 ms | 57.0 ms |
| Braided mazes 119×119 | 18.0 ms | 50.6 ms |
| Serpentine 119×119 | 11.3 ms | 45.8 ms |
| Spiral 119×119 | 11.7 ms | 45.6 ms |
| Rooms + doors 119×119 | 8.5 ms | 40.4 ms |
| Exit sealed in pocket | 0.4 ms | 32.5 ms |
| Small mixed ×64 | 0.9 ms | 33.9 ms |
| Mixed sizes ×32 | 4.1 ms | 37.1 ms |

End-to-end times are dominated by interpreter start-up (~31 ms on this
machine); the solver itself needs at most ~23 ms on the heaviest suite
above. A 64-maze heavy batch (open / random / perfect / serpentine /
cave mix) takes 68 ms end to end — against the 0.75 s per-test cap.

## Verification

- All 3 kit examples (`ex1-brief`, `ex2-edges`, `p1-practice`) pass,
  byte-identical to the reference outputs, in two consecutive runs.
- Fuzzed against an independent reference BFS on 2,500+ generated mazes
  (random walls at several densities, open grids, serpentine, spiral,
  perfect and braided mazes, rooms, sealed pockets, repositioned S/E,
  plus edge sizes 1×N / 2×2 / 2×120 / 120×2 and up to 120×120): the
  full solver, each engine run directly, and every shortcut invariant
  (greedy/DFS success implies the Manhattan distance, pocket hit
  implies unreachable) agree with the reference distance on every maze.
- Output is deterministic: repeated runs produce byte-identical files.

## License

MIT — see [LICENSE](LICENSE).
