# Kakuro Blitz Exact Solver

[![make.fun](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73)
[![rank](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/lih186452-droid/makefun-kakuro-blitz/rank.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/leaderboard)
[![reward](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/lih186452-droid/makefun-kakuro-blitz/reward.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73)

For runs of three to five cells, the solver builds tables of permutation masks. Each bit represents one legal filling, so intersecting the masks for all cells reveals which fillings still fit. Two-cell runs use reflected digit masks. Longer runs use subset dynamic programming until enough cells are fixed to reuse the shorter routines. Whenever a cell loses a candidate, the solver queues its crossing run for another check. This propagation restores arc consistency before each search decision. Minimum remaining values (MRV) search then picks an unresolved cell with the fewest choices. Each attempt has a bounded node budget. If it runs out, the solver restarts with a shuffled digit order and eventually tries larger budgets.

## Run

The solver uses only the Python 3.13 standard library.

Run it with explicit input and output paths:

```bash
python3.13 main.py input.json output.json
```

Without arguments, the solver reads the single file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`). Both directories must already exist.
