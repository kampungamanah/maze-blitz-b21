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

Exact shortest path by breadth-first search, with three engines chosen per
maze by **junction density** — the share of open cells with 3+ open neighbours,
computed with a handful of bigint operations. All engines are exact; the
choice only affects speed.

1. **Bit-parallel bidirectional BFS** (fan-out mazes: open grids, random
   walls, rooms, caves — junction ratio ≥ 0.14). The open cells are packed
   into one Python `int` (one bit per cell, wall-padded columns, built with
   `bytes.translate` + `int(row, 2)` per row). Expanding a whole BFS level is
   four bigint shifts + OR/AND executed in C, so a level costs nearly the
   same however wide the frontier is. The two frontiers meet when their
   bitsets intersect; the answer is the sum of the two depths. Expanding the
   smaller frontier first makes "exit sealed in a small pocket" cases finish
   in a few levels instead of exploring the whole open area.

2. **Flat-array bidirectional BFS** (corridor mazes with junctions, e.g.
   perfect mazes — ratio 0.02–0.14). BFS over a wall-padded `bytearray`
   grid with integer cell indices. Visited state is written into the grid
   bytes themselves (side A = `1`, side B = `2`), so a single bytearray
   lookup per neighbour decides generate / skip / meeting; per-side depth
   lists are consulted only for meeting candidates. Both BFS engines expand
   one full level at a time and return the minimum meeting candidate over
   the completed level, which is the exact optimum.

3. **Corridor compression** (near-junction-free mazes: serpentine, spiral —
   ratio < 0.02). Junctions plus `S` and `E` become graph nodes; maximal
   chains of degree-2 cells collapse into weighted edges. A lazy Dijkstra
   walks each corridor at most once (straight-first walking, reverse edges
   cached), so a 4,000-step serpentine becomes a single edge walked in one
   pass.

Parsing is a single `bytes.split()` over the whole input; output is built
with `str.join`. No per-cell Python objects are allocated in any hot loop.

## Benchmarks

Local measurements (Python 3.12 on the build machine; the grader runs
Python 3.13). Each suite totals ~240,000 cells, the size of a heavy hidden
test. "House-style BFS" is a unidirectional layer BFS over a flat padded
grid, reimplemented from the bounty rules' description of the reference
program. A naive `(row, col)` tuple/dict BFS is a further 3–50× slower than
the house-style BFS on these suites. Times are best-of-7 interleaved runs,
solver time only (excluding interpreter start-up).

| Suite (~240k cells) | House-style BFS | This solver | Speedup |
| --- | ---: | ---: | ---: |
| Open grids 120×120 ×17 | 49.7 ms | 8.7 ms | 5.7× |
| Random walls p=0.30, 60×60 ×64 | 40.1 ms | 6.6 ms | 6.1× |
| Caves p=0.15, 90×90 ×30 | 53.4 ms | 8.7 ms | 6.2× |
| Exit sealed in pocket ×17 | 108.7 ms | 2.0 ms | 55× |
| Serpentine 117×117 ×18 | 60.0 ms | 18.8 ms | 3.2× |
| Spiral 119×119 ×17 | 59.3 ms | 18.7 ms | 3.2× |
| Braided mazes 119×119 ×17 | 30.9 ms | 13.1 ms | 2.3× |
| Perfect mazes 119×119 ×17 | 23.7 ms | 22.6 ms | 1.05× |
| Dense random p=0.45, 90×90 ×30 | 4.7 ms | 4.0 ms | 1.2× |
| Rooms + doors 119×119 ×17 | 2.1 ms | 3.4 ms | 0.6× |
| Small mixed ×64 | 4.8 ms | 1.8 ms | 2.7× |
| 2×120 / 120×2 corridors ×64 | 6.1 ms | 4.2 ms | 1.5× |

Rooms are the one suite where the reference-style BFS is ahead: those
searches finish in a few levels, so fixed parse/build cost dominates and
both solvers take ~3 ms. Everywhere the search itself matters, the hybrid
wins — most of all where bidirectional search prunes (sealed pockets) and
where bit-parallel levels replace per-cell work (open, random, cave grids).

End to end (`python3 -P -s main.py`, interpreter start-up included), the
kit's practice case takes ~42 ms wall and the heaviest synthetic batches
above take at most ~67 ms — against a 0.75 s per-test cap.

## Verification

- All 3 kit examples (`ex1-brief`, `ex2-edges`, `p1-practice`) pass,
  byte-identical to the reference outputs, in two consecutive runs.
- Fuzzed against an independent reference BFS on ~7,800 generated mazes
  (random walls at several densities, open grids, serpentine, spiral,
  perfect and braided mazes, rooms, sealed pockets, plus edge sizes
  2×2 / 2×120 / 120×2 and 80–120-size mazes): every engine and the hybrid
  agree with the reference distance on every maze.
- Output is deterministic: repeated runs produce byte-identical files.

## License

MIT — see [LICENSE](LICENSE).
