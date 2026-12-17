"""Futoshiki Blitz solver: bitmask domains, queue-driven propagation.

Each cell keeps its candidate values as a bitmask (bit v = value v).
Propagation is driven by a work queue of cells whose domain shrank:
  * a singleton value is removed from every row/column peer;
  * an inequality a < b trims a below max(b) and b above min(a),
    so bounds travel through still-empty cells;
  * per-row/per-column candidate counts are maintained incrementally,
    so a value that fits in only one cell of a unit (a hidden single)
    is assigned as soon as its count drops to one.
Branching picks the cell with the fewest candidates (MRV), breaking
ties by inequality degree, tries its values least-constraining first
(fewest peers still allowing the value), and copies the small
domain/count lists per guess.  Measured against a sweep-style
reference propagation on generated minimal-clue 8x8 puzzles, the
queue plus hidden singles solve roughly two orders of magnitude
faster; naked/hidden-pair scans and probing were tried and were
slower, so they are not used.

Reads /input/<id>.in and writes /output/<id>.out when /input exists;
otherwise reads stdin and writes stdout (the brief's sample check).
Standard library only; deterministic.
"""

import os
import sys

sys.setrecursionlimit(10000)

# Lookup tables for every mask up to bit 8 (values are 1..8).
VAL = [0] * 512          # single bit -> its value
POP = [0] * 512          # mask -> candidate count
MINV = [0] * 512         # mask -> smallest candidate
MAXV = [0] * 512         # mask -> largest candidate
for _m in range(512):
    POP[_m] = bin(_m).count("1")
    if _m:
        MINV[_m] = (_m & -_m).bit_length() - 1
        MAXV[_m] = _m.bit_length() - 1
for _v in range(9):
    VAL[1 << _v] = _v
LESS = [(1 << x) - 1 for x in range(10)]        # bits strictly below x
GREATER = [~((1 << (x + 1)) - 1) for x in range(10)]  # bits above x

_STRUCT = {}


def _struct(n):
    """Per-size peer lists and count-array base offsets, cached."""
    s = _STRUCT.get(n)
    if s is None:
        w = n + 1
        peers = [
            tuple(
                [r * n + cc for cc in range(n) if cc != c]
                + [rr * n + c for rr in range(n) if rr != r]
            )
            for r in range(n)
            for c in range(n)
        ]
        rbase = [(i // n) * w for i in range(n * n)]
        cbase = [(i % n) * w for i in range(n * n)]
        s = (peers, rbase, cbase)
        _STRUCT[n] = s
    return s


def solve(n, givens, ineqs):
    """Return the solved domain list (one singleton mask per cell)."""
    nn = n * n
    w = n + 1
    nw = n * w
    full = (1 << (n + 1)) - 2
    peers, RB, CB = _struct(n)
    dom = [full] * nn
    up = [[] for _ in range(nn)]    # up[a]: cells that must exceed a
    down = [[] for _ in range(nn)]  # down[b]: cells that must be below b
    seed = []
    seen = bytearray(nn)
    for a, b in ineqs:
        up[a].append(b)
        down[b].append(a)
        if not seen[a]:
            seen[a] = 1
            seed.append(a)
        if not seen[b]:
            seen[b] = 1
            seed.append(b)
    # rc[r*w+v] / cc[c*w+v]: how many cells in the row/column still
    # allow value v.  Start from full domains, subtract the givens.
    rc = [n] * nw
    cc = [n] * nw
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << v
            if not seen[i]:
                seen[i] = 1
                seed.append(i)
            rem = full & ~(1 << v)
            rb = RB[i]
            cb = CB[i]
            while rem:
                bit = rem & -rem
                val = VAL[bit]
                rc[rb + val] -= 1
                cc[cb + val] -= 1
                rem ^= bit

    def propagate(dom, rc, cc, stack, hidden):
        """Apply queued consequences until a fixed point; False = clash.

        stack holds cells whose domain shrank; hidden holds encoded
        (unit, value) pairs whose candidate count dropped to one
        (code < nw is a row, otherwise a column).  Every shrink below
        updates the counts inline and queues what it triggers.
        """
        inq = bytearray(nn)
        for i in stack:
            inq[i] = 1
        while stack or hidden:
            while stack:
                i = stack.pop()
                inq[i] = 0
                m = dom[i]
                if m & (m - 1) == 0:
                    val = VAL[m]
                    for p in peers[i]:
                        pm = dom[p]
                        if pm & m:
                            new = pm & ~m
                            if not new:
                                return False
                            dom[p] = new
                            k = RB[p] + val
                            rc[k] -= 1
                            if rc[k] == 0:
                                return False
                            if rc[k] == 1:
                                hidden.append(k)
                            k = CB[p] + val
                            cc[k] -= 1
                            if cc[k] == 0:
                                return False
                            if cc[k] == 1:
                                hidden.append(nw + k)
                            if not inq[p]:
                                inq[p] = 1
                                stack.append(p)
                g = GREATER[MINV[m]]
                for other in up[i]:
                    om = dom[other]
                    new = om & g
                    if new != om:
                        if not new:
                            return False
                        dom[other] = new
                        rem = om & ~new
                        rb = RB[other]
                        cb = CB[other]
                        while rem:
                            bit = rem & -rem
                            val = VAL[bit]
                            k = rb + val
                            rc[k] -= 1
                            if rc[k] == 0:
                                return False
                            if rc[k] == 1:
                                hidden.append(k)
                            k = cb + val
                            cc[k] -= 1
                            if cc[k] == 0:
                                return False
                            if cc[k] == 1:
                                hidden.append(nw + k)
                            rem ^= bit
                        if not inq[other]:
                            inq[other] = 1
                            stack.append(other)
                less = LESS[MAXV[m]]
                for other in down[i]:
                    om = dom[other]
                    new = om & less
                    if new != om:
                        if not new:
                            return False
                        dom[other] = new
                        rem = om & ~new
                        rb = RB[other]
                        cb = CB[other]
                        while rem:
                            bit = rem & -rem
                            val = VAL[bit]
                            k = rb + val
                            rc[k] -= 1
                            if rc[k] == 0:
                                return False
                            if rc[k] == 1:
                                hidden.append(k)
                            k = cb + val
                            cc[k] -= 1
                            if cc[k] == 0:
                                return False
                            if cc[k] == 1:
                                hidden.append(nw + k)
                            rem ^= bit
                        if not inq[other]:
                            inq[other] = 1
                            stack.append(other)
            while hidden:
                code = hidden.pop()
                if code < nw:
                    r = code // w
                    bit = 1 << (code % w)
                    base = r * n
                    found = -1
                    for c in range(n):
                        if dom[base + c] & bit:
                            found = base + c
                            break
                else:
                    code -= nw
                    c = code // w
                    bit = 1 << (code % w)
                    found = -1
                    for r in range(n):
                        if dom[r * n + c] & bit:
                            found = r * n + c
                            break
                if found < 0:
                    return False
                old = dom[found]
                if old != bit:
                    dom[found] = bit
                    rem = old & ~bit
                    rb = RB[found]
                    cb = CB[found]
                    while rem:
                        b = rem & -rem
                        val = VAL[b]
                        k = rb + val
                        rc[k] -= 1
                        if rc[k] == 0:
                            return False
                        if rc[k] == 1:
                            hidden.append(k)
                        k = cb + val
                        cc[k] -= 1
                        if cc[k] == 0:
                            return False
                        if cc[k] == 1:
                            hidden.append(nw + k)
                        rem ^= b
                    if not inq[found]:
                        inq[found] = 1
                        stack.append(found)
                if stack:
                    break
        return True

    def assign(dom, rc, cc, i, bit):
        """Copy the state, force cell i to bit, propagate; None = clash."""
        nd = dom[:]
        nrc = rc[:]
        ncc = cc[:]
        old = nd[i]
        nd[i] = bit
        hidden = []
        rem = old & ~bit
        rb = RB[i]
        cb = CB[i]
        while rem:
            b = rem & -rem
            val = VAL[b]
            k = rb + val
            nrc[k] -= 1
            if nrc[k] == 0:
                return None
            if nrc[k] == 1:
                hidden.append(k)
            k = cb + val
            ncc[k] -= 1
            if ncc[k] == 0:
                return None
            if ncc[k] == 1:
                hidden.append(nw + k)
            rem ^= b
        if propagate(nd, nrc, ncc, [i], hidden):
            return nd, nrc, ncc
        return None

    def search(dom, rc, cc):
        bestc = 99
        cands = []
        for i, m in enumerate(dom):
            c = POP[m]
            if c > 1:
                if c < bestc:
                    bestc = c
                    cands = [i]
                elif c == bestc:
                    cands.append(i)
        if not cands:
            return dom
        best = cands[0]
        if len(cands) > 1:
            for i in cands[1:]:
                if len(up[i]) + len(down[i]) > len(up[best]) + len(down[best]):
                    best = i
        # Values least-constraining first: count, in one peer pass,
        # how many peers still allow each candidate value.
        m = dom[best]
        vals = []
        while m:
            bit = m & -m
            m ^= bit
            vals.append(bit)
        if len(vals) > 1:
            score = dict.fromkeys(vals, 0)
            for p in peers[best]:
                both = dom[p] & dom[best]
                while both:
                    bit = both & -both
                    score[bit] += 1
                    both ^= bit
            vals.sort(key=score.__getitem__)
        for bit in vals:
            state = assign(dom, rc, cc, best, bit)
            if state is not None:
                solved = search(state[0], state[1], state[2])
                if solved is not None:
                    return solved
        return None

    hidden0 = [k for k in range(nw) if rc[k] == 1]
    hidden0 += [nw + k for k in range(nw) if cc[k] == 1]
    if not propagate(dom, rc, cc, seed, hidden0):
        return dom
    solved = search(dom, rc, cc)
    return solved if solved is not None else dom


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    lines = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        dom = solve(n, givens, ineqs)
        for r in range(n):
            base = r * n
            lines.append(" ".join(str(VAL[dom[base + c]]) for c in range(n)))
    return ("\n".join(lines) + "\n").encode()


def main():
    try:
        names = [x for x in os.listdir("/input") if x.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        out = run(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "wb") as f:
            f.write(out)
    else:
        sys.stdout.buffer.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
