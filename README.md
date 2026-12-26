# Kakuro Blitz Exact Solver

[![make.fun](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73)
[![rank](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/lih186452-droid/makefun-kakuro-blitz/rank.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/leaderboard)
[![reward](https://make.fun/badge/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73/lih186452-droid/makefun-kakuro-blitz/reward.svg)](https://make.fun/bounty/u-anhtan7d123-kakuro-blitz-fastest-exact-solver-in-28e01e73)

The solver filters each across and down run against all valid digit combinations, propagates the resulting domains, and uses minimum-remaining-values search when propagation cannot finish the grid. It uses only the Python standard library.

Run it with explicit input and output paths:

```bash
python3.13 main.py input.json output.json
```

Without arguments, it reads the first file in `/input` and writes the matching result in `/output`.
