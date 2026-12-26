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
survives only where a whole-run filling puts it.  Filtering results are cached across the batch, one dict per run
type.  (Iteration 2026-12-26, 1200 variants: caching the DP steps
themselves was a net loss -- hashing 512-bit reachable sets cost
more than recomputing the shifts -- while FIFO propagation order
and descending digit order cut search substantially; see
BENCH-ITER.md in the batch directory.)  Round 4 (2026-12-27):
length-2 runs use a closed form via reflected domain bitsets, the
DP drops redundant per-level masks and merges its backward pass,
precomputation is formula/lowbit based, and input parsing avoids
the json import on the generator's exact layout (json fallback on
any deviation); see bench-iter-round4.md.
"""

import gc
import os
import sys

gc.disable()

# COMBOS[(length, total)] = list of 9-bit digit masks for the run;
# UNION[(length, total)] = OR of those masks; COMBO_BITS[key] = bitset
# over digit masks (bit m set iff m is a combo for the run type).
COMBOS = {}
UNION = {}
COMBO_BITS = {}
_DIGSUM = [0] * 512
for _m in range(1, 512):
    _lsb = _m & -_m
    _DIGSUM[_m] = _DIGSUM[_m ^ _lsb] + _lsb.bit_length()
for _mask in range(512):
    _length = _mask.bit_count()
    if _length < 2:
        continue
    _key = (_length, _DIGSUM[_mask])
    if _key in COMBOS:
        COMBOS[_key].append(_mask)
        UNION[_key] |= _mask
        COMBO_BITS[_key] |= 1 << _mask
    else:
        COMBOS[_key] = [_mask]
        UNION[_key] = _mask
        COMBO_BITS[_key] = 1 << _mask

# _TRANS[domain] = ((shift, not_pattern), ...) per digit in domain,
# where not_pattern has bit m set iff mask m lacks that digit.
_NOT_PAT = []
for _d in range(9):
    _block = (1 << (1 << _d)) - 1
    _NOT_PAT.append(_block * (((1 << 512) - 1) // ((1 << (1 << (_d + 1))) - 1)))
_TRANS = [()] * 512
for _dom in range(1, 512):
    _lsb = _dom & -_dom
    _TRANS[_dom] = ((_lsb, _NOT_PAT[_lsb.bit_length() - 1]),) + _TRANS[_dom ^ _lsb]
# _REV9[domain] = domain with digit bits reflected (digit d -> 10-d);
# used for the length-2 closed form in filter_run.
_REV9 = [0] * 512
for _dom in range(1, 512):
    _lsb = _dom & -_dom
    _REV9[_dom] = _REV9[_dom ^ _lsb] | (1 << (9 - _lsb.bit_length()))

KEY_ID = {key: i for i, key in enumerate(sorted(COMBOS))}
FILTER_CACHES = [dict() for _ in range(len(KEY_ID))]
CLUES = {b"#0,0": (0, 0)}


class Restart(Exception):
    """The current search attempt exhausted its node budget."""


def filter_run(cells, key, key_id, dom):
    """Exact whole-run filtering.

    Returns the tuple of new domains for `cells`, or None if the run
    has no filling consistent with `dom`.  Length-2 runs use a closed
    form (partner digit is forced by the clue, via reflected domain
    bitsets); longer runs use the bit-parallel subset DP.  The DP
    needs no per-level extendable-set masks: backward sets are subsets
    of a combo by construction, and a forward mask that is not a
    subset of any combo can never transition into a backward mask.
    """
    domains = tuple(map(dom.__getitem__, cells))
    cache = FILTER_CACHES[key_id]
    cached = cache.get(domains, False)
    if cached is not False:
        return cached
    length = key[0]
    if length == 2:
        shift = key[1] - 10
        if shift >= 0:
            a = domains[0] & (_REV9[domains[1]] << shift)
            b = domains[1] & (_REV9[domains[0]] << shift)
        else:
            a = domains[0] & (_REV9[domains[1]] >> -shift)
            b = domains[1] & (_REV9[domains[0]] >> -shift)
        if not key[1] & 1:
            mid = 1 << (key[1] // 2 - 1)
            a &= ~mid
            b &= ~mid
        result = (a, b) if a and b else None
        cache[domains] = result
        return result
    forward = [1]
    reachable = 1
    # The backward pass only reads prefixes before each cell.
    for domain in domains[:-1]:
        nxt = 0
        for shift, not_pat in _TRANS[domain]:
            nxt |= (reachable & not_pat) << shift
        reachable = nxt
        if not reachable:
            cache[domains] = None
            return None
        forward.append(reachable)
    result = [0] * length
    backward = COMBO_BITS[key]
    for i in range(length - 1, -1, -1):
        before = forward[i]
        allowed = 0
        prev = 0
        for shift, not_pat in _TRANS[domains[i]]:
            # Undo the digit once. Only reachable predecessors can
            # support this digit or any earlier cell in the run.
            supported = (backward >> shift) & not_pat & before
            if supported:
                allowed |= shift
                prev |= supported
        if not allowed:
            cache[domains] = None
            return None
        result[i] = allowed
        backward = prev
    result = tuple(result)
    cache[domains] = result
    return result


def _parse_clue(cell):
    comma = cell.find(b",")
    pair = (int(cell[1:comma]), int(cell[comma + 1:]))
    CLUES[cell] = pair
    return pair


def solve_grid(grid):
    if grid and grid[0] and isinstance(grid[0][0], str):
        grid = [[cell.encode() for cell in row] for row in grid]
    rows = len(grid)
    cols = len(grid[0]) if rows else 0
    index = [[-1] * cols for _ in range(rows)]
    cells_rc = []
    for r in range(rows):
        row = grid[r]
        index_row = index[r]
        for c in range(cols):
            if row[c] == b"?":
                index_row[c] = len(cells_rc)
                cells_rc.append((r, c))
    runs = []
    cell_runs = [[] for _ in cells_rc]
    for r in range(rows):
        row = grid[r]
        for c in range(cols):
            cell = row[c]
            if cell == b"?":
                continue
            across, down = CLUES.get(cell) or _parse_clue(cell)
            if across:
                run_cells = []
                cc = c + 1
                while cc < cols and row[cc] == b"?":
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
                while rr < rows and grid[rr][c] == b"?":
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
        stack = []
        for rid in queue:
            if not in_queue[rid]:
                in_queue[rid] = True
                stack.append(rid)
        head = 0
        while head < len(stack):
            rid = stack[head]
            head += 1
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

    def search(dom, budget, rng):
        # MRV branching; a node budget with randomised restarts keeps
        # loose grids (many fillings, heavy-tailed search) from
        # wandering down one unlucky digit order for minutes.
        if budget is not None:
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
            # Fisher-Yates with a small LCG (deterministic restarts
            # without importing random).
            state = rng[0]
            for i in range(len(candidates) - 1, 0, -1):
                state = (state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
                j = (state >> 33) % (i + 1)
                candidates[i], candidates[j] = candidates[j], candidates[i]
            rng[0] = state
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
    rng = [0xC0FFEE + n]
    for attempt, limit in enumerate(
            (1000, 1000, 4000, 16000, 64000, 256000)):
        try:
            solved = search(dom, [limit], None if attempt == 0 else rng)
            break
        except Restart:
            continue
    else:
        # A budget timeout does not prove that the grid is impossible.
        solved = search(dom, None, rng)
    if solved is None:
        raise ValueError("unsatisfiable grid")
    out = [[None] * cols for _ in range(rows)]
    for (r, c), mask in zip(cells_rc, solved):
        out[r][c] = mask.bit_length()
    return out


def _fast_grids(data):
    """Parse the exact JSON layout the kit/hidden generator emits
    (json.dumps default separators) with C-speed splits, returning
    grids of bytes cells.  Raises ValueError on any deviation; the
    caller then falls back to the json module.  Avoiding the json
    import saves several ms of startup on every run."""
    if not data.startswith(b'{"cases": [{"grid": [['):
        raise ValueError("layout")
    body = data[len(b'{"cases": [{"grid": [['):]
    if body.endswith(b"\n"):
        body = body[:-1]
    if not body.endswith(b"]]}]}"):
        raise ValueError("layout")
    body = body[:-5]
    grids = []
    for case in body.split(b']]}, {"grid": [['):
        grid = []
        for row in case.split(b"], ["):
            # A different separator or escaped cell needs the JSON parser.
            if row[:1] != b'"' or row[-1:] != b'"' or b'\\' in row:
                raise ValueError("layout")
            cells = row[1:-1].split(b'", "')
            if row.count(b'"') != 2 * len(cells):
                raise ValueError("layout")
            grid.append(cells)
        width = len(grid[0])
        for row in grid:
            if len(row) != width:
                raise ValueError("layout")
            for cell in row:
                if cell != b"?" and not (cell[:1] == b"#" and b"," in cell):
                    raise ValueError("layout")
        grids.append(grid)
    return grids


def _dump(solutions):
    parts = ['{"solutions":[']
    for gi, grid in enumerate(solutions):
        if gi:
            parts.append(",")
        parts.append("[")
        for ri, row in enumerate(grid):
            if ri:
                parts.append(",")
            parts.append("[" + ",".join(
                "null" if v is None else str(v) for v in row) + "]")
        parts.append("]")
    parts.append("]}")
    return "".join(parts)


def main():
    if len(sys.argv) > 2:
        in_path, out_path = sys.argv[1], sys.argv[2]
    else:
        name = os.listdir("/input")[0]
        in_path = os.path.join("/input", name)
        out_path = os.path.join(
            "/output", name[:-3] + ".out" if name.endswith(".in") else name + ".out")
    with open(in_path, "rb") as fh:
        data = fh.read()
    try:
        grids = _fast_grids(data)
    except ValueError:
        import json
        cases = json.loads(data)["cases"]
        grids = [[[cell.encode() for cell in row] for row in case["grid"]]
                 for case in cases]
    solutions = [solve_grid(grid) for grid in grids]
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(_dump(solutions))


if __name__ == "__main__":
    main()
