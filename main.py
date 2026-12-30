# This exact Kakuro Blitz solver takes two file paths from argv or uses MAKEFUN_INPUT_DIR and MAKEFUN_OUTPUT_DIR.
"""Kakuro Blitz exact solver.

Every run projects its valid fillings back onto the cells. Two cells
use reflected digit masks. For three to five cells, each bit of an
integer denotes one complete filling. Longer runs can often use the
same tables after fixing singletons. Otherwise they use a subset DP
with one bit per mask of digits used.

A FIFO queue restores arc consistency after each choice. Repeated
choices can replay propagation when all the inputs it read match.
Search keeps the MRV, degree, digit and restart order of stack7.
"""

import gc
import os
import sys
from itertools import permutations
from operator import itemgetter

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
# used for the length-2 closed form in short_run.
_REV9 = [0] * 512
for _dom in range(1, 512):
    _lsb = _dom & -_dom
    _REV9[_dom] = _REV9[_dom ^ _lsb] | (1 << (9 - _lsb.bit_length()))

KEY_ID = {key: i for i, key in enumerate(sorted(COMBOS))}
_SINGLE_BITS = [sum(1 << (1 << d) for d in range(9) if dom >> d & 1)
                for dom in range(512)]
_CANDS = [tuple(1 << i for i in range(8, -1, -1) if dom >> i & 1)
          for dom in range(512)]
FILTER_CACHES = [dict() for _ in range(len(KEY_ID))]
_COMBO_BY_ID = [COMBO_BITS[key] for key in sorted(COMBOS)]
_TABLES = [None] * len(KEY_ID)
_PERM_MASKS = {}


def _permutation_masks(length):
    """Bit positions for each (cell, digit index) in one permutation block."""
    masks = [[0] * length for _ in range(length)]
    for k, perm in enumerate(permutations(range(length))):
        bit = 1 << k
        for i, index in enumerate(perm):
            masks[i][index] |= bit
    _PERM_MASKS[length] = masks
    return masks


def _subset_unions(col, digits):
    """Union of the filling masks for each subset of these digits."""
    unions = [0]
    for d in digits:
        bits = col[d]
        unions += [m | bits for m in unions]
    return unions


def make_table(length, key):
    """Index the permutations of each valid combination for this clue.

    by_pos[i][d] contains the fillings with single digit bit d at i.
    Split the 9-bit domain into 4 and 5 bits to build only 16 + 32
    subset masks per position. Joining the halves takes one OR.
    """
    by_pos = [[0] * 257 for _ in range(length)]
    fillings = []
    # itertools.permutations visits the same index order for every
    # combination. Append a whole block of bits per digit at a time.
    masks = _PERM_MASKS.get(length) or _permutation_masks(length)
    for combo in COMBOS[key]:
        digits = _CANDS[combo]
        offset = len(fillings)
        fillings.extend(permutations(digits))
        for col, pattern in zip(by_pos, masks):
            for d, bits in zip(digits, pattern):
                col[d] |= bits << offset
    halves = [(_subset_unions(col, (1, 2, 4, 8)),
               _subset_unions(col, (16, 32, 64, 128, 256)))
              for col in by_pos]
    return halves, by_pos, fillings, {0: None}


CLUES = {b"#0,0": (0, 0)}


def short_run(domains, key, key_id, _rev9=_REV9):
    length = key[0]
    if length == 2:
        shift = key[1] - 10
        if shift >= 0:
            a = domains[0] & (_rev9[domains[1]] << shift)
            b = domains[1] & (_rev9[domains[0]] << shift)
        else:
            a = domains[0] & (_rev9[domains[1]] >> -shift)
            b = domains[1] & (_rev9[domains[0]] >> -shift)
        if not key[1] & 1:
            mid = 1 << (key[1] // 2 - 1)
            a &= ~mid
            b &= ~mid
        return (a, b) if a and b else None

    table = _TABLES[key_id]
    if table is None:
        table = _TABLES[key_id] = make_table(length, key)
    halves, by_pos, fillings, projections = table
    live = -1
    for (low, high), domain in zip(halves, domains):
        live &= low[domain & 15] | high[domain >> 4]
    result = False
    if result is False:
        if not live:
            return None
        if not live & (live - 1):
            result = fillings[live.bit_length() - 1]
        else:
            result = [0] * length
            for i, domain in enumerate(domains):
                col = by_pos[i]
                allowed = 0
                for bit in _CANDS[domain]:
                    if col[bit] & live:
                        allowed |= bit
                result[i] = allowed
            result = tuple(result)
    return result


def filter_run(get_domains, key, key_id, dom, _caches=FILTER_CACHES,
               _trans=_TRANS, _combo_bits=_COMBO_BY_ID):
    """Return all supported domains for the run, or None on contradiction."""
    domains = get_domains(dom)
    if 3 <= key[0] <= 5:
        result = short_run(domains, key, key_id)
        return False if result == domains else result
    if key[0] >= 6:
        cache = None
        cached = False
    else:
        cache = _caches[key_id]
        cached = cache.get(domains, False)
    if cached is not False:
        return False if cached == domains else cached
    if key[0] <= 5:
        result = short_run(domains, key, key_id)
        if cache is not None: cache[domains] = result
        return False if result == domains else result

    # Every solution contains the fixed digits exactly once. Remove
    # their sum from the clue and forbid these digits in the free cells.
    fixed = 0
    free = []
    for i, d in enumerate(domains):
        if d & (d - 1):
            free.append(i)
        elif not d or fixed & d:
            if cache is not None: cache[domains] = None
            return None
        else:
            fixed |= d
    if len(free) <= 5:
        total = key[1] - _DIGSUM[fixed]
        if not free:
            result = domains if not total else None
        elif len(free) == 1:
            result = None
            if 1 <= total <= 9:
                bit = 1 << (total - 1)
                i = free[0]
                if domains[i] & bit & ~fixed:
                    answer = list(domains)
                    answer[i] = bit
                    result = tuple(answer)
        else:
            small_key = (len(free), total)
            small_id = KEY_ID.get(small_key)
            result = None
            if small_id is not None:
                subdomains = [domains[i] & ~fixed for i in free]
                small = short_run(subdomains, small_key, small_id)
                if small is not None:
                    answer = list(domains)
                    for i, d in zip(free, small):
                        answer[i] = d
                    result = tuple(answer)
        if cache is not None: cache[domains] = result
        return False if result == domains else result

    # In forward[i], bit m represents a prefix using digit set m.
    # Shifting by one digit's mask adds it after excluding duplicates.
    length = key[0]
    reachable = _SINGLE_BITS[domains[0]]
    if not reachable:
        cache[domains] = None
        return None
    forward = [1, reachable]
    for domain in domains[1:]:
        nxt = 0
        for shift, not_pat in _trans[domain]:
            nxt |= (reachable & not_pat) << shift
        reachable = nxt
        if not reachable:
            if cache is not None: cache[domains] = None
            return None
        forward.append(reachable)
    result = [0] * length
    # Reverse the shift once per digit. A predecessor that intersects
    # the reachable prefixes witnesses a filling and can also be used
    # to compute the preceding backward layer.
    backward = _combo_bits[key_id]
    for i in range(length - 1, -1, -1):
        before = forward[i]
        allowed = 0
        prev = 0
        for shift, not_pat in _trans[domains[i]]:
            pred = (backward >> shift) & not_pat
            if before & pred:
                allowed |= shift
                prev |= pred
        if not allowed:
            if cache is not None: cache[domains] = None
            return None
        result[i] = allowed
        backward = prev
    result = tuple(result)
    if cache is not None: cache[domains] = result
    return False if result == domains else result


class Restart(Exception):
    pass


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
    append_rc = cells_rc.append
    for r in range(rows):
        row = grid[r]
        index_row = index[r]
        for c in range(cols):
            if row[c] == b"?":
                index_row[c] = len(cells_rc)
                append_rc((r, c))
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

    getters = [itemgetter(*cells) for cells, _, _ in runs]

    def propagate(dom, queue, seen=None, _runs=runs, _cell_runs=cell_runs,
                  _filter=filter_run):
        in_queue = [False] * len(_runs)
        # Both the initial run list and a cell's run list have unique
        # IDs. New work is appended directly to the list being scanned.
        pending = list(queue)
        for rid in pending:
            in_queue[rid] = True
        for rid in pending:
            in_queue[rid] = False
            cells, key, key_id = _runs[rid]
            if seen is not None:
                seen.update(cells)
            new_domains = _filter(getters[rid], key, key_id, dom)
            if new_domains is None:
                return False
            if new_domains is False:
                continue
            for _j in range(len(cells)):
                ci = cells[_j]
                nd = new_domains[_j]
                if nd != dom[ci]:
                    if nd == 0:
                        return False
                    dom[ci] = nd
                    for other in _cell_runs[ci]:
                        if other != rid and not in_queue[other]:
                            in_queue[other] = True
                            pending.append(other)
        return True

    # One cache per grid. For a fixed (cell, digit), a propagation
    # inspects only the cells of the runs it processes. Identical parent
    # domains there give the same queue, reads, and writes by induction,
    # including the first contradiction. All other cells stay untouched.
    # Cache only the changes, so unrelated decisions survive a replay.
    memo = {}
    visits = 0

    def branch(dom, best, bit):
        nonlocal visits
        visits += 1
        child = dom[:]
        child[best] = bit
        # Avoid collecting dependencies on easy grids.
        if visits <= 64:
            return child if propagate(child, cell_runs[best]) else None
        # Periodically retire old states on grids with deep searches.
        if visits & 4095 == 0:
            memo.clear()
        k = (best, bit)
        entries = memo.get(k)
        if entries is None:
            entries = memo[k] = {}
        else:
            for get, saved in entries.values():
                updates = saved.get(get(dom), False)
                if updates is not False:
                    if updates is None:
                        return None
                    for ci, nd in updates:
                        child[ci] = nd
                    return child
        seen = set()
        ok = propagate(child, cell_runs[best], seen)
        if seen:
            deps = frozenset(seen)
            pair = entries.get(deps)
            if pair is None:
                get, saved = entries[deps] = itemgetter(*deps), {}
            else:
                get, saved = pair
            updates = None
            if ok:
                updates = [(ci, child[ci]) for ci in seen if child[ci] != dom[ci]]
            saved[get(dom)] = updates
        return child if ok else None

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
        candidates = _CANDS[dom[best]]  # descending digit order
        if rng is not None:
            candidates = list(candidates)
            # Fisher-Yates with a small LCG (deterministic restarts
            # without importing random).
            state = rng[0]
            for i in range(len(candidates) - 1, 0, -1):
                state = (state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
                j = (state >> 33) % (i + 1)
                candidates[i], candidates[j] = candidates[j], candidates[i]
            rng[0] = state
        for bit in candidates:
            child = branch(dom, best, bit)
            if child is not None:
                result = search(child, budget, rng)
                if result is not None:
                    return result
        return None

    dom = dom0[:]
    if not propagate(dom, sorted(range(len(runs)), key=lambda rid: len(runs[rid][0]))):
        raise ValueError("unsatisfiable grid")
    solved = None
    rng = [0xC0FFEE + n]
    for attempt, limit in enumerate(
            (1000, 1000, 4000, 16000, 64000, 256000, 1 << 30)):
        try:
            solved = search(dom, [limit], None if attempt == 0 else rng)
            break
        except Restart:
            continue
    # Break the recursive closure cycle so this grid's cache can be
    # released immediately with cyclic GC disabled.
    del search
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
        grid = [row.replace(b'"', b"").split(b", ")
                for row in case.split(b"], [")]
        width = len(grid[0])
        tokens = set()
        for row in grid:
            if len(row) != width:
                raise ValueError("layout")
            tokens.update(row)
        for cell in tokens:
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
        _in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
        _out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
        name = os.listdir(_in_dir)[0]
        in_path = os.path.join(_in_dir, name)
        out_path = os.path.join(
            _out_dir, name[:-3] + ".out" if name.endswith(".in") else name + ".out")
    with open(in_path, "rb") as fh:
        data = fh.read()
    try:
        grids = _fast_grids(data)
        solutions = [solve_grid(grid) for grid in grids]
    except Exception:
        import json
        cases = json.loads(data)["cases"]
        grids = [[[cell.encode() for cell in row] for row in case["grid"]]
                 for case in cases]
        solutions = [solve_grid(grid) for grid in grids]
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(_dump(solutions))


if __name__ == "__main__":
    main()

