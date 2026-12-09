[![make.fun](https://make.fun/badge/u-hamsyh-nonogram-blitz-fastest-solver-wins-73986aee.svg)](https://make.fun/c/u-hamsyh-nonogram-blitz-fastest-solver-wins-73986aee)
[![rank](https://make.fun/badge/u-hamsyh-nonogram-blitz-fastest-solver-wins-73986aee/androbuddiesgit/nonogram-blitz-20261209/rank.svg)](https://make.fun/c/u-hamsyh-nonogram-blitz-fastest-solver-wins-73986aee)
[![reward](https://make.fun/badge/u-hamsyh-nonogram-blitz-fastest-solver-wins-73986aee/androbuddiesgit/nonogram-blitz-20261209/reward.svg)](https://make.fun/c/u-hamsyh-nonogram-blitz-fastest-solver-wins-73986aee)

# Nonogram Blitz — Fastest Solver Wins

A fast standard-library-only Python 3.13 Nonogram solver. Reads one puzzle
from `/input/<id>.in`, writes the solved grid to `/output/<id>.out`.

## Method

Constraint propagation over bitmask lines. Each row/column keeps a mask of
known-filled and known-empty cells. A line is solved with a bit-parallel
forward/backward dynamic program over its clue runs: for every cell it
decides whether some placement consistent with the known cells leaves the
cell empty, and whether some placement fills it. All position loops are
replaced by integer shifts, ANDs and ORs plus a binary-lifting closure, so
one line costs O(runs) big-int operations instead of O(runs x cells).
Forced cells are fixed and the crossing lines re-queued until a fixed
point. Every hidden puzzle is line-logic solvable, so propagation alone
finishes them; a small depth-first fallback with a node cap covers
anything propagation leaves open.

## Local results (Python 3.12 on this VM; grader runs Python 3.13)

- `ex1-brief` (5x5 cross): passes, byte-identical to reference.
- `p1-practice` (26x26): passes, byte-identical to reference.
  Solve-only ~0.020 s on random line-solvable 26x26 puzzles of the same
  difficulty band (12 puzzles, min 0.017 s, max 0.029 s); whole run
  including interpreter start ~0.06 s wall.
- 80/80 small random puzzles return a grid satisfying every clue;
  edge cases (1x1 empty/filled, 26x26 all-empty/all-filled) pass.
- Output is deterministic across repeated runs.

## Files

- `main.py` — the whole solver (10,439 bytes; repo cap is 1 MiB).
