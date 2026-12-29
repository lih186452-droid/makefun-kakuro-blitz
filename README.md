# Kakuro Blitz Exact Solver

[![make.fun](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73)
[![rank](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/lih186452-droid/makefun-kakuro-blitz/rank.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/leaderboard)
[![reward](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/lih186452-droid/makefun-kakuro-blitz/reward.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73)

Stack9 reflects digit masks to find matching pairs for two-cell runs. For three to five cells, it gives each valid permutation one bit in a filling mask. Two lookup tables split the nine candidate digits into groups of four and five so each cell needs just two lookups and one bitwise OR. Longer runs reuse these tables when enough digits are fixed. Otherwise, subset dynamic programming tracks which sets of digits can fill each prefix. A FIFO queue restores arc consistency across intersecting runs. The solver can replay a previous propagation when every candidate set it read still matches. If choices remain, minimum remaining values (MRV) search tries a cell with the fewest candidates and restarts with a shuffled digit order when it exhausts its node budget.

## Run

The solver uses only the Python 3.13 standard library.

Run it with explicit input and output paths:

```bash
python3.13 main.py input.json output.json
```

Without arguments, the solver reads the single file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`). Both directories must already exist.
