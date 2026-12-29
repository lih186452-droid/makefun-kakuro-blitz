# Kakuro Blitz Exact Solver

[![make.fun](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73)
[![rank](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/lih186452-droid/makefun-kakuro-blitz/rank.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/leaderboard)
[![reward](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/lih186452-droid/makefun-kakuro-blitz/reward.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73)

The solver assigns one bit to each possible filling of a short run. It intersects these masks to filter fillings in parallel, then propagates each reduction in a cell’s digit domain to the crossing run. When propagation stalls, the solver branches on complete fillings if the selected run has 2 to 64 choices. Otherwise it tries one digit at a time in a single cell. Each search attempt has a bounded budget for failed branches. Once it exceeds that budget, the solver shuffles the choices and restarts. The budgets cycle through `16, 16, 8, 8, 8, 16, 32, 64, 128`.

## Run

The solver uses only the Python 3.13 standard library.

Run it with explicit input and output paths:

```bash
python3.13 main.py input.json output.json
```

Without arguments, the solver reads the single file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`). Both directories must already exist.
