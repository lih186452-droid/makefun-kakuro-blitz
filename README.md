# Kakuro Blitz Exact Solver

[![make.fun](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73)
[![rank](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/lih186452-droid/makefun-kakuro-blitz/rank.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/leaderboard)
[![reward](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/lih186452-droid/makefun-kakuro-blitz/reward.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73)

The solver uses bit masks to filter many possible fillings of a short run in parallel. Whenever a cell’s domain of possible digits shrinks, the solver checks the crossing run again. If propagation stalls, it tries complete fillings for a selected short run with 2 to 56 choices. Otherwise it branches on a single cell. Each search attempt has a bounded budget for failed branches. When the budget runs out, the solver shuffles the choices and restarts with the next budget in a repeating sequence.

## Run

The solver uses only the Python 3.13 standard library.

Run it with explicit input and output paths:

```bash
python3.13 main.py input.json output.json
```

Without arguments, the solver reads the single file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`). Both directories must already exist.
