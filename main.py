# Solve Kakuro Blitz grids exactly using file paths from argv or the make.fun environment directories.
# Kakuro gen41: gen39 + restart table 2nd slot 8->16
# (16,16,8,8,8,16,32,64,128). Screening reps5 +4.98%,
# holdouts -5.66/+12.02/+9.42/-0.76%, 22-file merged
# reps5 +5.37% 5/5 miss 256297->239173, noop -1.60%.
# gen39 base: gen37 + bump_lenw (conflict bump 2 for
# len<=3 runs, 1 else) + restart table scaled 2/3
# (16,8,16,8,8,16,32,64,128) + weak avail-exact-combo
# shortcut + short_table dom_cols local bind + len2
# trans tuple. Vs gen37 cold ABBA: screening reps5
# +6.73% 5/5, three fresh-seed holdouts +7.20%/
# +3.13%/+11.71%, merged 22-file reps5 +7.09% 5/5
# (mean +6.68%, miss -24,534; noop +0.89%).
# Not submitted 2026-12-28 (daily quota reserved).
import sys
from gc import disable as _gc_disable
from operator import itemgetter

_gc_disable()

# ---- module tables (cheap: one 512 loop) ----
_DIGSUM = [0] * 512
_POP = [0] * 512
_REV9 = [0] * 512
_CANDS = [()] * 512
for _m in range(1, 512):
    _lsb = _m & -_m
    _rest = _m ^ _lsb
    _bl = _lsb.bit_length()
    _DIGSUM[_m] = _DIGSUM[_rest] + _bl
    _POP[_m] = _POP[_rest] + 1
    _REV9[_m] = _REV9[_rest] | (1 << (9 - _bl))
    _CANDS[_m] = _CANDS[_rest] + (_lsb,)
_COMBOS = {}
for _mask in range(512):
    if _POP[_mask] >= 2:
        _COMBOS.setdefault((_POP[_mask], _DIGSUM[_mask]), []).append(_mask)
KEYS = sorted(_COMBOS)
KEY_ID = {k: i for i, k in enumerate(KEYS)}
UNION = [0] * len(KEYS)
for _k, _ms in _COMBOS.items():
    _i = KEY_ID[_k]
    for _m in _ms:
        UNION[_i] |= _m

for _k in _COMBOS:
    _COMBOS[_k] = tuple(_COMBOS[_k])
FILTER_CACHES = [dict() for _ in KEYS]
_TABLES = [None] * len(KEYS)
_MASKS_CACHE = {}
CLUES = {b"#0,0": (0, 0)}
_INVCUBE = [0.0]+[1.0/(w*w*w) for w in range(1,128)]
_LEN2 = [(t - 10, (1 << (t // 2 - 1)) if t >= 2 and not t & 1 else 0) for t in range(46)]
_LEN2T = [None] * len(KEYS)


def _make_bypos(length, key):
    from itertools import permutations
    by_pos = [[0] * 257 for _ in range(length)]
    fillings = []
    # perm masks per (pos, digit-index), shared across keys of this length
    masks = _MASKS_CACHE.get(length)
    if masks is None:
        masks = [[0] * length for _ in range(length)]
        for k, perm in enumerate(permutations(range(length))):
            bit = 1 << k
            for i, index in enumerate(perm):
                masks[i][index] |= bit
        _MASKS_CACHE[length] = masks
    for combo in _COMBOS[key]:
        digits = _CANDS[combo]
        offset = len(fillings)
        fillings.extend(permutations(digits))
        for col, pattern in zip(by_pos, masks):
            for d, bits in zip(digits, pattern):
                col[d] |= bits << offset
    return by_pos, fillings, [[0] * 512 for _ in range(length)]


def _short_table(domains, key, key_id, live_only=False, _CANDS=_CANDS,
                 _TABLES=_TABLES):
    length = key[0]
    table = _TABLES[key_id]
    if table is None:
        table = _TABLES[key_id] = _make_bypos(length, key)
    by_pos, fillings, dom_cols = table
    live = None
    for i in range(length):
        d = domains[i]
        dc = dom_cols[i]
        u = dc[d]
        if not u:
            col = by_pos[i]
            for bit in _CANDS[d]:
                u |= col[bit]
            dc[d] = u
        live = u if live is None else live & u
        if not live:
            return (0, fillings) if live_only else None
    if live_only:
        return live, fillings
    if not live & (live - 1):
        return fillings[live.bit_length() - 1]
    result = []
    result_append = result.append
    changed = False
    for domain, col in zip(domains, by_pos):
        allowed = 0
        for bit in _CANDS[domain]:
            if col[bit] & live:
                allowed |= bit
        if allowed != domain:
            changed = True
        result_append(allowed)
    return tuple(result) if changed else domains


def filter_run(domains, key, key_id, _REV9=_REV9,
               _COMBOS=_COMBOS, _DIGSUM=_DIGSUM, UNION=UNION,
               KEY_ID=KEY_ID, FILTER_CACHES=FILTER_CACHES,
               _short_table=_short_table, _LEN2T=_LEN2T):
    """Run filter; None on contradiction. Cached by caller.

    Exact GAC for len<=5 and for len>=6 with <6 free cells; weak
    combo-union filter for len>=6 with >=5 free cells.
    """
    length, total = key
    if length == 2:
        trans = _LEN2T[key_id]
        if trans is None:
            shift, mid = _LEN2[total]
            if shift >= 0:
                trans = tuple((r << shift) & ~mid for r in _REV9)
            else:
                trans = tuple((r >> -shift) & ~mid for r in _REV9)
            _LEN2T[key_id] = trans
        a = domains[0] & trans[domains[1]]
        b = domains[1] & trans[domains[0]]
        return (a, b) if a and b else None
    if length <= 5:
        return _short_table(domains, key, key_id)
    # singleton reduction / weak long-run filter
    fixed = 0
    free = []
    for i, d in enumerate(domains):
        if d & (d - 1):
            free.append(i)
        elif not d or fixed & d:
            return None
        else:
            fixed |= d
    if len(free) >= 5:
        # Weak filter: digit survives only if some combo containing all
        # fixed digits and contained in fixed|union(free domains) has it.
        avail = fixed
        for i in free:
            avail |= domains[i]
        if not fixed and avail == UNION[key_id]:
            return domains
        if avail.bit_count() == length and _DIGSUM[avail] == total:
            if avail & fixed != fixed:
                return None
            mask = avail & ~fixed
            ans = list(domains)
            changed = False
            for i in free:
                nd = domains[i] & mask
                if not nd:
                    return None
                if nd != domains[i]:
                    changed = True
                    ans[i] = nd
            return tuple(ans) if changed else domains
        union = 0
        navail = ~avail
        for combo in _COMBOS[key]:
            if combo & fixed == fixed and not combo & navail:
                union |= combo
                if union == avail:
                    break
        if not union:
            return None
        mask = union & ~fixed
        ans = list(domains)
        changed = False
        for i in free:
            nd = domains[i] & mask
            if not nd:
                return None
            if nd != domains[i]:
                changed = True
                ans[i] = nd
        return tuple(ans) if changed else domains
    # len>=6 and free<6, so fixed is nonzero here.
    if not free:
        return domains if _DIGSUM[fixed] == total else None
    if len(free) == 1:
        rest = total - _DIGSUM[fixed]
        if 1 <= rest <= 9:
            bit = 1 << (rest - 1)
            i = free[0]
            if domains[i] & bit & ~fixed:
                ans = list(domains)
                ans[i] = bit
                return tuple(ans)
        return None
    sub_key = (len(free), total - _DIGSUM[fixed])
    sub_id = KEY_ID.get(sub_key)
    if sub_id is None:
        return None
    mask = ~fixed & UNION[sub_id]
    sub_domains = tuple([domains[i] & mask for i in free])
    if 0 in sub_domains:
        return None
    small = FILTER_CACHES[sub_id].get(sub_domains, False)
    if small is False:
        if sub_key[0] >= 3:
            small = _short_table(sub_domains, sub_key, sub_id)
        else:
            small = filter_run(sub_domains, sub_key, sub_id)
        FILTER_CACHES[sub_id][sub_domains] = small
    if small is None:
        return None
    ans = list(domains)
    for i, d in zip(free, small):
        ans[i] = d
    return tuple(ans)


def _iter_fillings(live, fillings):
    while live:
        lsb = live & -live
        yield fillings[lsb.bit_length() - 1]
        live ^= lsb


def _shuffle(items, rng):
    state = rng[0]
    for i in range(len(items) - 1, 0, -1):
        state = (state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        j = (state >> 33) % (i + 1)
        items[i], items[j] = items[j], items[i]
    rng[0] = state
    return items


class Restart(Exception):
    pass


def _verify_long(solved, long_runs):
    """Exact check of len>=5 runs (weak-filter completeness net)."""
    for cells, key in long_runs:
        _or = 0
        _sum = 0
        for _ci in cells:
            _m = solved[_ci]
            _or |= _m
            _sum += _m.bit_length()
        if _sum != key[1] or _or.bit_count() != key[0]:
            return False
    return True


def solve_grid(grid):
    rows = len(grid)
    cols = len(grid[0]) if rows else 0
    index = [-1] * (rows * cols)
    cells_rc = []
    clues = []
    for r in range(rows):
        row = grid[r]
        base = r * cols
        for c in range(cols):
            cell = row[c]
            if cell == b"?":
                index[base + c] = len(cells_rc)
                cells_rc.append(base + c)
            else:
                clues.append((r, c, cell))
    n = len(cells_rc)
    if n == 0:
        return [[None] * cols for _ in range(rows)]
    run_data = []  # (cells, key, key_id, cache, getter)
    run_lens = []
    initial = []
    long_runs = []
    cell_runs = [[] for _ in range(n)]
    dom0 = [0x1FF] * n
    def add_run(run_cells, total):
        if len(run_cells) < 2:
            return
        rid = len(run_data)
        key = (len(run_cells), total)
        key_id = KEY_ID[key]
        cells_t = tuple(run_cells)
        run_data.append((cells_t, key, key_id, FILTER_CACHES[key_id],
                         itemgetter(*cells_t)))
        run_lens.append(key[0])
        if key[0] == 2:
            initial.append(rid)
        elif key[0] >= 5:
            long_runs.append((cells_t, key))
        union = UNION[key_id]
        for ci in run_cells:
            cell_runs[ci].append(rid)
            dom0[ci] &= union

    for r, c, cell in clues:
        try:
            across, down = CLUES[cell]
        except KeyError:
            across, down = CLUES[cell] = (int(cell[1:cell.find(b",")]),
                   int(cell[cell.find(b",") + 1:]))
        if across:
            row = grid[r]
            run_cells = []
            cc = c + 1
            base = r * cols
            while cc < cols and row[cc] == b"?":
                run_cells.append(index[base + cc])
                cc += 1
            add_run(run_cells, across)
        if down:
            run_cells = []
            rr = r + 1
            while rr < rows and grid[rr][c] == b"?":
                run_cells.append(index[rr * cols + c])
                rr += 1
            add_run(run_cells, down)
    wdeg = [(20 - run_lens[cr[0]] - run_lens[cr[1]]) // 2 + 1 if len(cr) == 2
            else ((10 - run_lens[cr[0]]) // 2 + 1 if cr else 1)
            for cr in cell_runs]
    inq = [0] * len(run_data)

    def propagate(dom, queue, premarked=False, run_data=run_data,
                  cell_runs=cell_runs, inq=inq, wdeg=wdeg,
                  filter_run=filter_run, _short_table=_short_table):
        if premarked:
            pending = queue
        else:
            pending = list(queue)
            for rid in pending:
                inq[rid] = 1
        for rid in pending:
            inq[rid] = 0
            cells, key, key_id, cache, get = run_data[rid]
            domains = get(dom)
            new_domains = cache.get(domains, False)
            if new_domains is False:
                if 3 <= key[0] <= 5:
                    new_domains = _short_table(domains, key, key_id)
                else:
                    new_domains = filter_run(domains, key, key_id)
                cache[domains] = new_domains
            if new_domains is None:
                _b = 2 if key[0] <= 3 else 1
                for ci in cells:
                    wdeg[ci] += _b
                for _r in pending:
                    inq[_r] = 0
                return False
            if new_domains is domains or new_domains == domains:
                continue
            for ci, nd in zip(cells, new_domains):
                if nd != dom[ci]:
                    dom[ci] = nd
                    cr = cell_runs[ci]
                    if len(cr) == 2:
                        other = cr[0] if cr[1] == rid else cr[1]
                        if not inq[other]:
                            inq[other] = 1
                            pending.append(other)
        return True

    def search(dom, budget, rng, _INVCUBE=_INVCUBE, run_data=run_data,
               cell_runs=cell_runs, run_lens=run_lens, wdeg=wdeg,
               _POP=_POP, _CANDS=_CANDS, long_runs=long_runs, inq=inq,
               _short_table=_short_table, _shuffle=_shuffle,
               _iter_fillings=_iter_fillings, _verify_long=_verify_long,
               Restart=Restart, propagate=propagate):
        if budget[0] < 0:
            raise Restart
        best = -1
        best_size = 10
        best_score = 100.0
        for i, d in enumerate(dom):
            size = _POP[d]
            if size > 1:
                w = wdeg[i]
                score = size * size * (_INVCUBE[w] if w < 128 else 1.0 / (w * w * w))
                if score < best_score:
                    best = i
                    best_size = size
                    best_score = score
        if best == -1:
            return dom if _verify_long(dom, long_runs) else None
        # whole-run branching: branch over fillings of best cell's short run
        br_rid = -1
        br_len = 6
        for rid in cell_runs[best]:
            if 3 <= run_lens[rid] < br_len:
                br_len = run_lens[rid]
                br_rid = rid
        if br_rid < 0:
            for rid in cell_runs[best]:
                if run_lens[rid] == 2:
                    br_rid = rid
                    break
        if br_rid >= 0:
            cells, key, key_id, _c, get = run_data[br_rid]
            live, fillings = _short_table(get(dom), key, key_id, True)
            if 1 < live.bit_count() <= 64:
                if rng is not None:
                    fills = _shuffle(list(_iter_fillings(live, fillings)), rng)
                else:
                    fills = _iter_fillings(live, fillings)
                for filling in fills:
                    child = dom[:]
                    queue = []
                    queue_append = queue.append
                    for ci, bit in zip(cells, filling):
                        if child[ci] != bit:
                            child[ci] = bit
                            cr = cell_runs[ci]
                            if len(cr) == 2:
                                other = cr[0] if cr[1] == br_rid else cr[1]
                                inq[other] = 1
                                queue_append(other)
                    if propagate(child, queue, True):
                        result = search(child, budget, rng)
                        if result is not None:
                            return result
                    budget[0] -= 1
                    if budget[0] < 0:
                        raise Restart
                return None
        candidates = _CANDS[dom[best]][::-1]
        if rng is not None:
            candidates = _shuffle(list(candidates), rng)
        for bit in candidates:
            child = dom[:]
            child[best] = bit
            if propagate(child, cell_runs[best]):
                result = search(child, budget, rng)
                if result is not None:
                    return result
            budget[0] -= 1
            if budget[0] < 0:
                raise Restart
        return None

    dom = dom0[:]
    if not propagate(dom, initial):
        raise ValueError("unsatisfiable grid")
    solved = None
    rng = [0xC0FFEE + n]
    attempt = 0
    while solved is None:
        for limit in (16, 16, 8, 8, 8, 16, 32, 64, 128):
            _budget = [limit]
            try:
                solved = search(dom, _budget, None if attempt == 0 else rng)
                break
            except Restart:
                attempt += 1
                continue
        else:
            continue
        break
    if solved is None:
        raise ValueError("unsatisfiable grid")
    flat = [None] * (rows * cols)
    for pos, mask in zip(cells_rc, solved):
        flat[pos] = mask.bit_length()
    return [flat[i:i + cols] for i in range(0, rows * cols, cols)]


def _fast_grids(data):
    if not data.startswith(b'{"cases": [{"grid": [['):
        raise ValueError("layout")
    body = data[len(b'{"cases": [{"grid": [['):].translate(None, b'"')
    if body.endswith(b"\n"):
        body = body[:-1]
    body = body[:-5]
    grids = []
    for case in body.split(b']]}, {grid: [['):
        grids.append([row.split(b", ") for row in case.split(b"], [")])
    return grids


_DUMP_STR = ["null", "1", "2", "3", "4", "5", "6", "7", "8", "9"]


def _dump(solutions):
    parts = ['{"solutions":[']
    for gi, grid in enumerate(solutions):
        if gi:
            parts.append(",")
        parts.append("[")
        parts.append(",".join(
            ["[" + ",".join([_DUMP_STR[v or 0] for v in row]) + "]"
             for row in grid]))
        parts.append("]")
    parts.append("]}")
    return "".join(parts)


def main():
    if len(sys.argv) > 2:
        in_path, out_path = sys.argv[1], sys.argv[2]
    else:
        import os
        _in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
        _out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
        name = os.listdir(_in_dir)[0]
        in_path = os.path.join(_in_dir, name)
        out_path = os.path.join(
            _out_dir, name[:-3] + ".out" if name.endswith(".in") else name + ".out")
    with open(in_path, "rb") as fh:
        data = fh.read()
    grids = _fast_grids(data)
    solutions = [solve_grid(grid) for grid in grids]
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(_dump(solutions))


if __name__ == "__main__":
    main()
