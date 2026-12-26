# Kakuro entry using exact run filtering and constrained search.
"""Kakuro Blitz: exact solver.

Method: generalised arc consistency on every run, computed by a
subset DP over digit masks that is bit-parallel in Python integers,
plus MRV branching.  A set of digit masks is a 512-bit integer whose
bit m says mask m is reachable; assigning digit d to the next cell
maps each reachable mask m without d to m | (1 << (d - 1)), which in
this representation is a left shift by 1 << (d - 1) after clearing
masks that already contain d.  Forward reachable sets and backward
extendable sets together give, for each cell of a run, exactly the
digits that occur in some complete filling of that run, so a digit
survives only where a whole-run filling puts it.  Filtering results
are cached across the batch, one dict per run type.  (Iteration 2026-12-26, 1200 variants: caching the DP steps
themselves was a net loss -- hashing 512-bit reachable sets cost more
than recomputing the shifts -- while FIFO propagation order
and descending digit order cut search substantially; see
BENCH-ITER.md in the batch directory.)
"""

import gc
from collections import deque
import json
import random
import os
import sys
from itertools import combinations

gc.disable()

# COMBOS[(length, total)] = list of 9-bit digit masks for the run;
# UNION[(length, total)] = OR of those masks.
COMBOS = {}
UNION = {}
for _length in range(2, 10):
    for _digits in combinations(range(1, 10), _length):
        _mask = 0
        for _d in _digits:
            _mask |= 1 << (_d - 1)
        _key = (_length, sum(_digits))
        if _key in COMBOS:
            COMBOS[_key].append(_mask)
            UNION[_key] |= _mask
        else:
            COMBOS[_key] = [_mask]
            UNION[_key] = _mask

# _EXTENDABLE[key][i] = bitset of digit masks of size i that are a
# subset of some digit set for this run type.
_EXTENDABLE = {}
for _key, _combos in COMBOS.items():
    _levels = [0] * (_key[0] + 1)
    for _combo in _combos:
        _sub = _combo
        while True:
            _levels[_sub.bit_count()] |= 1 << _sub
            if not _sub:
                break
            _sub = (_sub - 1) & _combo
    _EXTENDABLE[_key] = _levels

# _TRANS[domain] = ((shift, not_pattern), ...) per digit in domain,
# where not_pattern has bit m set iff mask m lacks that digit.
_NOT_PAT = []
for _d in range(9):
    _pat = 0
    for _m in range(512):
        if not _m >> _d & 1:
            _pat |= 1 << _m
    _NOT_PAT.append(_pat)
_TRANS = [tuple((1 << _d, _NOT_PAT[_d]) for _d in range(9) if _domain >> _d & 1)
          for _domain in range(512)]

KEY_ID = {key: i for i, key in enumerate(sorted(COMBOS))}
FILTER_CACHES = [dict() for _ in range(len(KEY_ID))]
CLUES = {"#0,0": (0, 0)}


def filter_run(cells, key, key_id, dom):
    """Exact whole-run filtering.

    Returns the tuple of new domains for `cells`, or None if the run
    has no filling consistent with `dom`.
    """
    domains = tuple(map(dom.__getitem__, cells))
    cache = FILTER_CACHES[key_id]
    cached = cache.get(domains, False)
    if cached is not False:
        return cached
    length = key[0]
    levels = _EXTENDABLE[key]
    forward = [1]
    reachable = 1
    for i, domain in enumerate(domains):
        nxt = 0
        for shift, not_pat in _TRANS[domain]:
            nxt |= (reachable & not_pat) << shift
        reachable = nxt & levels[i + 1]
        if not reachable:
            cache[domains] = None
            return None
        forward.append(reachable)
    result = [0] * length
    backward = levels[length]
    for i in range(length - 1, -1, -1):
        domain = domains[i]
        before = forward[i]
        allowed = 0
        for shift, not_pat in _TRANS[domain]:
            if (before & not_pat) << shift & backward:
                allowed |= shift
        if not allowed:
            cache[domains] = None
            return None
        result[i] = allowed
        prev = 0
        for shift, not_pat in _TRANS[domain]:
            prev |= (backward >> shift) & not_pat
        backward = prev & levels[i]
    result = tuple(result)
    cache[domains] = result
    return result


def _parse_clue(cell):
    comma = cell.find(",")
    pair = (int(cell[1:comma]), int(cell[comma + 1:]))
    CLUES[cell] = pair
    return pair


def solve_grid(grid):
    rows = len(grid)
    cols = len(grid[0]) if rows else 0
    index = [[-1] * cols for _ in range(rows)]
    cells_rc = []
    for r in range(rows):
        row = grid[r]
        index_row = index[r]
        for c in range(cols):
            if row[c] == "?":
                index_row[c] = len(cells_rc)
                cells_rc.append((r, c))
    runs = []
    cell_runs = [[] for _ in cells_rc]
    for r in range(rows):
        row = grid[r]
        for c in range(cols):
            cell = row[c]
            if cell == "?":
                continue
            across, down = CLUES.get(cell) or _parse_clue(cell)
            if across:
                run_cells = []
                cc = c + 1
                while cc < cols and row[cc] == "?":
                    run_cells.append(index[r][cc])
                    cc += 1
                if len(run_cells) >= 2:
                    rid = len(runs)
                    key = (len(run_cells), across)
                    runs.append((tuple(run_cells), key, KEY_ID[key]))
                    for ci in run_cells:
                        cell_runs[ci].append(rid)
            if down:
                run_cells = []
                rr = r + 1
                while rr < rows and grid[rr][c] == "?":
                    run_cells.append(index[rr][c])
                    rr += 1
                if len(run_cells) >= 2:
                    rid = len(runs)
                    key = (len(run_cells), down)
                    runs.append((tuple(run_cells), key, KEY_ID[key]))
                    for ci in run_cells:
                        cell_runs[ci].append(rid)
    n = len(cells_rc)
    if n == 0:
        return [[None] * cols for _ in range(rows)]
    dom0 = [0x1FF] * n
    for cells, key, _key_id in runs:
        union = UNION[key]
        for ci in cells:
            dom0[ci] &= union
    degree = [len(cell_runs[i]) for i in range(n)]

    def propagate(dom, queue):
        in_queue = [False] * len(runs)
        stack = deque()
        for rid in queue:
            if not in_queue[rid]:
                in_queue[rid] = True
                stack.append(rid)
        while stack:
            rid = stack.popleft()
            in_queue[rid] = False
            cells, key, key_id = runs[rid]
            new_domains = filter_run(cells, key, key_id, dom)
            if new_domains is None:
                return False
            for ci, nd in zip(cells, new_domains):
                if nd != dom[ci]:
                    if nd == 0:
                        return False
                    dom[ci] = nd
                    for other in cell_runs[ci]:
                        if other != rid and not in_queue[other]:
                            in_queue[other] = True
                            stack.append(other)
        return True

    class Restart(Exception):
        pass

    def search(dom, budget, rng):
        # MRV branching; a node budget with randomised restarts keeps
        # loose grids (many fillings, heavy-tailed search) from
        # wandering down one unlucky digit order for minutes.
        budget[0] -= 1
        if budget[0] < 0:
            raise Restart
        best = -1
        best_size = 10
        best_deg = -1
        for i in range(n):
            size = dom[i].bit_count()
            if 1 < size < best_size or (size == best_size and degree[i] > best_deg):
                best = i
                best_size = size
                best_deg = degree[i]
                if size == 2 and degree[i] == 2:
                    break
        if best == -1:
            return dom
        candidates = []
        mask = dom[best]
        while mask:
            bit = mask & -mask
            mask ^= bit
            candidates.append(bit)
        candidates.reverse()  # descending digit order (see docstring)
        if rng is not None:
            rng.shuffle(candidates)
        for bit in candidates:
            child = dom[:]
            child[best] = bit
            if propagate(child, cell_runs[best]):
                result = search(child, budget, rng)
                if result is not None:
                    return result
        return None

    dom = dom0[:]
    if not propagate(dom, range(len(runs))):
        raise ValueError("unsatisfiable grid")
    solved = None
    rng = random.Random(0xC0FFEE + n)
    for attempt, limit in enumerate(
            (1000, 1000, 4000, 16000, 64000, 256000, 1 << 30)):
        try:
            solved = search(dom, [limit], None if attempt == 0 else rng)
            break
        except Restart:
            continue
    if solved is None:
        raise ValueError("unsatisfiable grid")
    out = [[None] * cols for _ in range(rows)]
    for (r, c), mask in zip(cells_rc, solved):
        out[r][c] = mask.bit_length()
    return out


def main():
    if len(sys.argv) > 2:
        in_path, out_path = sys.argv[1], sys.argv[2]
    else:
        name = os.listdir("/input")[0]
        in_path = os.path.join("/input", name)
        out_path = os.path.join(
            "/output", name[:-3] + ".out" if name.endswith(".in") else name + ".out")
    with open(in_path, "rb") as fh:
        cases = json.loads(fh.read())["cases"]
    solutions = [solve_grid(case["grid"]) for case in cases]
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps({"solutions": solutions}, separators=(",", ":")))


if __name__ == "__main__":
    main()
