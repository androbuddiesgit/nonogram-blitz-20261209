"""Nonogram Blitz solver.

Reads one puzzle from /input/<id>.in, writes the solved grid to
/output/<id>.out.  Pure stdlib, Python 3.13.

Method: constraint propagation over bitmask lines.  Each row/column keeps a
mask of known-filled and known-empty cells.  A line is solved with a
forward/backward dynamic program over its clue runs: for every cell it
decides whether some placement consistent with the known cells leaves the
cell empty, and whether some placement fills it.  Cells forced one way are
fixed and the crossing lines are re-queued, until a fixed point.  Every
hidden puzzle is line-logic solvable, so propagation alone finishes them;
a small depth-first fallback covers anything propagation leaves open.
"""

import os
import sys

sys.setrecursionlimit(10000)


def line_solve(clue, filled, empty, n):
    """Deduce forced cells of one line.

    clue: tuple of run lengths.  filled/empty: bitmasks of known cells
    (bit i = cell i).  Returns (new_filled, new_empty) or None when no
    placement of the clue is consistent with the known cells.

    Bit-parallel forward/backward DP over boundary positions 0..n
    (boundary p sits before cell p).  fwd[j] has bit p set iff the first j
    runs fit inside cells [0, p) with every cell after the last of them
    (up to p) empty-able; bwd[j] mirrors that from the right.  All loops
    over positions are replaced by integer shifts, ANDs and ORs plus a
    binary-lifting closure, so one line costs O(runs) big-int ops.
    """
    k = len(clue)
    full = (1 << n) - 1
    mask = (1 << (n + 1)) - 1  # boundary bits 0..n
    A = (~filled) & full  # cells that can be empty

    # S[m]: bit q set iff `empty` has a bit in [q, q + 2**m).
    S = [empty]
    for m in range(1, 7):
        v = S[-1]
        S.append(v | (v >> (1 << (m - 1))))
    wc = {}

    def win(r):
        # bit q set iff `empty` has a bit in [q, q + r)
        w = wc.get(r)
        if w is None:
            if r > 127:  # far above any run in a 26-wide line; direct form
                w = 0
                e = empty
                for _ in range(r):
                    w |= e
                    e >>= 1
            else:
                w = 0
                off = 0
                m = 0
                rr = r
                while rr:
                    if rr & 1:
                        w |= S[m] >> off
                        off += 1 << m
                    rr >>= 1
                    m += 1
            wc[r] = w
        return w

    # fwd[0]: bit p set iff no filled cell in [0, p).
    x = filled
    x |= x << 1
    x |= x << 2
    x |= x << 4
    x |= x << 8
    x |= x << 16
    fwd = [0] * (k + 1)
    fwd[0] = 1 | (((~x) & full) << 1)
    # Closure masks: C has bit p set iff cell p-1 can be empty; C2/C4/C8/C16
    # extend that to 2/4/8/16 consecutive empty-able cells ending at p-1.
    C = (A << 1) & mask
    C2 = C & (C << 1)
    C4 = C2 & (C2 << 2)
    C8 = C4 & (C4 << 4)
    C16 = C8 & (C8 << 8)
    for j in range(1, k + 1):
        r = clue[j - 1]
        runfit = (~(win(r) << r)) & mask  # bit p: run ending at p is clear
        pre = (fwd[j - 1] << (r + 1)) & ~(filled << (r + 1)) & mask
        end = pre & runfit
        if j == 1:
            end |= runfit & (1 << r)
        t = end
        t |= (t << 1) & C
        t |= (t << 2) & C2
        t |= (t << 4) & C4
        t |= (t << 8) & C8
        t |= (t << 16) & C16
        fwd[j] = t & mask
    if not (fwd[k] >> n) & 1:
        return None

    # bwd[k]: bit p set iff no filled cell in [p, n).
    y = filled
    y |= y >> 1
    y |= y >> 2
    y |= y >> 4
    y |= y >> 8
    y |= y >> 16
    bwd = [0] * (k + 1)
    bwd[k] = ((~y) & full) | (1 << n)
    D = A
    D2 = D & (D >> 1)
    D4 = D2 & (D2 >> 2)
    D8 = D4 & (D4 >> 4)
    D16 = D8 & (D8 >> 8)
    for j in range(k - 1, -1, -1):
        r = clue[j]
        startfit = (~win(r)) & full  # bit p: run starting at p is clear
        suf = ((bwd[j + 1] >> (r + 1)) & (A >> r)) & full
        start = startfit & suf
        if j == k - 1:
            start |= startfit & (1 << (n - r))
        t = start
        t |= (t >> 1) & D
        t |= (t >> 2) & D2
        t |= (t >> 4) & D4
        t |= (t >> 8) & D8
        t |= (t >> 16) & D16
        bwd[j] = t & mask

    # A cell can be empty iff some split of the runs puts j runs before it
    # and the rest after it; a cell can be filled iff some run covers it in
    # a placement whose prefix and suffix both check out.
    pe = 0
    for j in range(k + 1):
        pe |= fwd[j] & (bwd[j] >> 1)
    pe &= full
    pf = 0
    for j in range(k):
        r = clue[j]
        rm = (1 << r) - 1
        pre = ((fwd[j] << 1) & (A << 1)) & full
        if j == 0:
            pre |= 1
        suf = ((bwd[j + 1] >> (r + 1)) & (A >> r)) & full
        if j == k - 1:
            suf |= 1 << (n - r)
        v = (~win(r) & full) & pre & suf & ((1 << (n - r + 1)) - 1)
        while v:
            b = v & -v
            pf |= rm << (b.bit_length() - 1)
            v ^= b

    # A known-filled cell is never possibly empty, and vice versa.
    pe &= ~filled
    pf &= ~empty
    nf = (~pe) & full
    ne = (~pf) & full
    if nf & empty or ne & filled:
        return None
    return nf, ne


def propagate(n, rows, cols, rf, re, cf, ce):
    """Run line solving to a fixed point.  Mutates the mask lists.
    Returns False on contradiction.

    A line is solved whenever it is popped with masks different from its
    last solve: a line that became fully known through crossing updates
    (or a guess) has never been checked in that state, so "fully known"
    alone must never skip the solve, or a contradictory combination
    slips through unverified."""
    # queue entries: (is_row, index); inq flags dedupe pushes
    queue = []
    inq_r = [False] * n
    inq_c = [False] * n
    # masks the line was last solved with; -1 means never solved
    last_rf = [-1] * n
    last_re = [-1] * n
    last_cf = [-1] * n
    last_ce = [-1] * n
    for i in range(n):
        queue.append((True, i))
        inq_r[i] = True
        queue.append((False, i))
        inq_c[i] = True
    while queue:
        is_row, i = queue.pop()
        if is_row:
            inq_r[i] = False
            if rf[i] == last_rf[i] and re[i] == last_re[i]:
                continue
            res = line_solve(rows[i], rf[i], re[i], n)
            if res is None:
                return False
            last_rf[i] = rf[i]
            last_re[i] = re[i]
            nf, ne = res
            if nf == rf[i] and ne == re[i]:
                continue
            changed = ((nf ^ rf[i]) | (ne ^ re[i]))
            rf[i] = nf
            re[i] = ne
            m = changed
            while m:
                b = m & -m
                j = b.bit_length() - 1
                m ^= b
                if (nf >> j) & 1:
                    cf[j] |= 1 << i
                else:
                    ce[j] |= 1 << i
                if not inq_c[j]:
                    queue.append((False, j))
                    inq_c[j] = True
        else:
            inq_c[i] = False
            if cf[i] == last_cf[i] and ce[i] == last_ce[i]:
                continue
            res = line_solve(cols[i], cf[i], ce[i], n)
            if res is None:
                return False
            last_cf[i] = cf[i]
            last_ce[i] = ce[i]
            nf, ne = res
            if nf == cf[i] and ne == ce[i]:
                continue
            changed = ((nf ^ cf[i]) | (ne ^ ce[i]))
            cf[i] = nf
            ce[i] = ne
            m = changed
            while m:
                b = m & -m
                j = b.bit_length() - 1
                m ^= b
                if (nf >> j) & 1:
                    rf[j] |= 1 << i
                else:
                    re[j] |= 1 << i
                if not inq_r[j]:
                    queue.append((True, j))
                    inq_r[j] = True
    return True


_NODES = [0]
_NODE_CAP = 1000


def search(n, rows, cols, rf, re, cf, ce):
    """Propagate, then guess on one unknown cell if anything is left.
    Returns the solved row-filled masks, or None.  The guess budget caps
    the fallback so a puzzle propagation cannot finish never hangs the
    run: hidden puzzles are line-logic solvable and never reach it."""
    _NODES[0] += 1
    if _NODES[0] > _NODE_CAP:
        return None
    if not propagate(n, rows, cols, rf, re, cf, ce):
        return None
    full = (1 << n) - 1
    for i in range(n):
        unk = full ^ (rf[i] | re[i])
        if unk:
            j = (unk & -unk).bit_length() - 1
            for val in (1, 0):
                rf2 = rf[:]
                re2 = re[:]
                cf2 = cf[:]
                ce2 = ce[:]
                if val:
                    rf2[i] |= 1 << j
                    cf2[j] |= 1 << i
                else:
                    re2[i] |= 1 << j
                    ce2[j] |= 1 << i
                got = search(n, rows, cols, rf2, re2, cf2, ce2)
                if got is not None:
                    return got
            return None
    return rf


def solve_text(text):
    # splitlines() keeps empty clue lines (an empty line is a valid clue)
    # and drops only the single terminator after the last line; pad in
    # case the file lacks a trailing newline after a final empty clue.
    lines = text.splitlines()
    n = int(lines[0])
    while len(lines) < 2 * n + 1:
        lines.append("")
    rows = []
    cols = []
    for t in lines[1:1 + n]:
        rows.append(tuple(map(int, t.split())) if t.split() else ())
    for t in lines[1 + n:1 + 2 * n]:
        cols.append(tuple(map(int, t.split())) if t.split() else ())
    rf = [0] * n
    re = [0] * n
    cf = [0] * n
    ce = [0] * n
    got = search(n, rows, cols, rf, re, cf, ce)
    if got is None:
        raise ValueError("no solution")
    out = []
    for i in range(n):
        out.append("".join("#" if (got[i] >> j) & 1 else "." for j in range(n)))
    return "\n".join(out) + "\n"


def main():
    names = sorted(os.listdir("/input"))
    name = names[0]
    with open("/input/" + name, "rb") as f:
        text = f.read().decode("utf-8")
    result = solve_text(text)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + out_name, "w", encoding="utf-8") as f:
        f.write(result)


if __name__ == "__main__":
    main()
