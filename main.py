"""Futoshiki Blitz solver.

Reads a batch of Futoshiki puzzles (Latin-square grids with inequality
clues) from the single .in file in MAKEFUN_INPUT_DIR (default /input) and
writes the solved grids to the matching .out file in MAKEFUN_OUTPUT_DIR
(default /output). With no input file present it reads stdin and writes
stdout, which is how the brief's sample command works locally.

Method: bitmask domains with queue-driven propagation (singleton eviction
from rows/columns, inequality bound trimming), hidden-single assignment
in changed rows/columns, and MRV branching. Deterministic.
"""

import os
import sys

_STRUCT = {}


def _struct(n):
    """Peers, row/column units and per-cell unit masks for size n (cached)."""
    s = _STRUCT.get(n)
    if s is None:
        peers = []
        for r in range(n):
            for c in range(n):
                row = [r * n + cc for cc in range(n) if cc != c]
                row += [rr * n + c for rr in range(n) if rr != r]
                peers.append(row)
        units = [[r * n + c for c in range(n)] for r in range(n)]
        units += [[r * n + c for r in range(n)] for c in range(n)]
        unit_mask = [(1 << (i // n)) | (1 << (n + i % n)) for i in range(n * n)]
        s = (peers, units, unit_mask)
        _STRUCT[n] = s
    return s


def solve_one(n, grid, ineq):
    nn = n * n
    full = (1 << (n + 1)) - 2  # bits 1..n
    dom0 = [full] * nn
    seeds = []
    for i, v in enumerate(grid):
        if v:
            dom0[i] = 1 << v
            seeds.append(i)
    peers, units, unit_mask = _struct(n)
    greater = [[] for _ in range(nn)]  # cells that must exceed this cell
    smaller = [[] for _ in range(nn)]  # cells that must be below this cell
    seen_seed = bytearray(nn)
    for i in seeds:
        seen_seed[i] = 1
    for a, b in ineq:  # a < b
        greater[a].append(b)
        smaller[b].append(a)
        if not seen_seed[a]:
            seen_seed[a] = 1
            seeds.append(a)
        if not seen_seed[b]:
            seen_seed[b] = 1
            seeds.append(b)
    degree = [len(greater[i]) + len(smaller[i]) for i in range(nn)]

    sys.setrecursionlimit(10000)

    def propagate(dom, stack, dirty):
        # Queue-driven arc consistency: a singleton evicts its value from
        # its row/column; an inequality trims the smaller cell below the
        # larger cell's maximum and the larger cell above the smaller
        # cell's minimum. A cell's outward effects depend only on whether
        # it is a singleton and on its smallest/largest remaining values,
        # so a shrunken cell is queued only when one of those changed.
        # When the queue drains, hidden singles are assigned in the units
        # (rows/columns) whose domains changed since their last scan;
        # `dirty` seeds that set (all units at the root, just the branch
        # cell's units below it, since the parent state is already closed).
        inq = bytearray(nn)
        for i in stack:
            inq[i] = 1
        while True:
            while stack:
                i = stack.pop()
                inq[i] = 0
                d = dom[i]
                if d == 0:
                    return False
                if d & (d - 1) == 0:  # singleton: evict from row/col
                    nd_bit = ~d
                    for j in peers[i]:
                        dj = dom[j]
                        if dj & d:
                            nj = dj & nd_bit
                            if nj == 0:
                                return False
                            dom[j] = nj
                            dirty |= unit_mask[j]
                            if not inq[j] and (nj & (nj - 1) == 0 or
                                               d == (dj & -dj) or
                                               d.bit_length() == dj.bit_length()):
                                inq[j] = 1
                                stack.append(j)
                lo = (d & -d).bit_length() - 1  # smallest value
                hi = d.bit_length() - 1          # largest value
                for j in greater[i]:  # j > i >= lo, so j > lo
                    dj = dom[j]
                    nj = dj & ~((1 << (lo + 1)) - 1)
                    if nj != dj:
                        if nj == 0:
                            return False
                        dom[j] = nj
                        dirty |= unit_mask[j]
                        if not inq[j] and (nj & (nj - 1) == 0 or
                                           (nj & -nj) != (dj & -dj)):
                            inq[j] = 1
                            stack.append(j)
                keep = (1 << hi) - 1  # values < hi
                for j in smaller[i]:  # j < i <= hi, so j < hi
                    dj = dom[j]
                    nj = dj & keep
                    if nj != dj:
                        if nj == 0:
                            return False
                        dom[j] = nj
                        dirty |= unit_mask[j]
                        if not inq[j] and (nj & (nj - 1) == 0 or
                                           nj.bit_length() != dj.bit_length()):
                            inq[j] = 1
                            stack.append(j)
            # Hidden singles: a value that fits in only one cell of a unit
            # must go there. ones/twos bit tricks find values occurring in
            # exactly one domain of the unit.
            scan = dirty
            dirty = 0
            changed = False
            u = 0
            while scan:
                if scan & 1:
                    unit = units[u]
                    ones = 0
                    twos = 0
                    for i in unit:
                        d = dom[i]
                        twos |= ones & d
                        ones ^= d
                    hidden = ones & ~twos
                    while hidden:
                        bit = hidden & -hidden
                        hidden ^= bit
                        for i in unit:
                            if dom[i] & bit:
                                if dom[i] != bit:
                                    if dom[i] & (dom[i] - 1) == 0:
                                        return False
                                    dom[i] = bit
                                    changed = True
                                    dirty |= unit_mask[i]
                                    if not inq[i]:
                                        inq[i] = 1
                                        stack.append(i)
                                break
                        else:
                            return False
                scan >>= 1
                u += 1
            if not changed:
                return True

    def search(dom):
        # MRV branch cell, tie-break on inequality degree
        best = -1
        best_cnt = 99
        best_deg = -1
        for i in range(nn):
            d = dom[i]
            cnt = d.bit_count()
            if cnt > 1 and (cnt < best_cnt or
                            (cnt == best_cnt and degree[i] > best_deg)):
                best = i
                best_cnt = cnt
                best_deg = degree[i]
                if cnt == 2 and degree[i] >= 4:
                    break
        if best < 0:
            return dom
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            nd = dom[:]
            nd[best] = bit
            if propagate(nd, [best], unit_mask[best]):
                res = search(nd)
                if res is not None:
                    return res
        return None

    if not propagate(dom0, seeds, (1 << (2 * n)) - 1):
        return None
    sol = search(dom0)
    return [d.bit_length() - 1 for d in sol]


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    out_lines = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        grid = nums[pos:pos + n * n]
        pos += n * n
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        vals = solve_one(n, grid, ineq)
        for r in range(n):
            out_lines.append(" ".join(map(str, vals[r * n:(r + 1) * n])))
    return ("\n".join(out_lines) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
        result = solve(data)
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as f:
            f.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
