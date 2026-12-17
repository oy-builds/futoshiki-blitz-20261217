[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/oy-builds/futoshiki-blitz-20261217/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/oy-builds/futoshiki-blitz-20261217/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

# Futoshiki Blitz — Fastest Inequality Grid Solver

Solves batches of Futoshiki puzzles: fill each N×N grid (4 ≤ N ≤ 8) with
1..N so every row and column holds each number once, all givens are kept,
and every inequality clue holds. Each puzzle has a unique solution.

## Approach

- Domains are bitmasks (bit v = value v still possible).
- Queue-driven propagation: a singleton cell evicts its value from its row
  and column; an inequality `a < b` trims `a` below `b`'s largest remaining
  value and `b` above `a`'s smallest. A shrunken cell is re-queued only when
  its singleton status or its min/max changed, since only those affect its
  neighbours.
- Hidden singles: in any row/column, a value that fits in exactly one cell
  is assigned there. Only units whose domains changed since their last scan
  are re-scanned (bit tricks find values occurring in exactly one domain).
- Branching picks the cell with the fewest remaining values (MRV),
  tie-broken by inequality degree, trying values in ascending order.
- Fully deterministic: identical input bytes give identical output bytes.

## Run

Grading mode (reads the only `.in` file in `$MAKEFUN_INPUT_DIR`, default
`/input`; writes the matching `.out` in `$MAKEFUN_OUTPUT_DIR`, default
`/output`):

```sh
python3 -P -s main.py
```

Local sample check (stdin/stdout fallback when no input file is present):

```sh
python3 main.py < sample.txt
```

Input: line 1 is T (1..32); each puzzle is `N K`, then N lines of N
integers (0 = empty), then K lines `r1 c1 r2 c2` meaning
`grid[r1][c1] < grid[r2][c2]`. Output: each solved grid, N lines of
space-separated integers, in input order.

Python 3.13, standard library only.
