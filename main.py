"""64-Maze Blitz solver v9 (resubmit) -- packed bit-parallel BFS + corridor walk.

v9 vs v1 (submitted 9 Des 12:16 WIB, 52.1 ms server): bit_count walk-entry
check only every 4th BFS level (16th after 4 checks -- v1 checked every
level while the frontier was small; bit_count on a ~14k-bit int costs
~1.4us, ~22% of total time); hwalk hoisted out of the vertical-jump path
(v1 recomputed (walk<<1)|(walk>>1) on every vertical step); walk membership
tests use a lazily built per-row `free` cache plus inlined walk-visited
tests instead of a big-int shift + function call per candidate; vertical
runs are found by scanning up to 4 rows with cached rowbits, falling back
to the bit-parallel column computation for longer runs. Semantics
unchanged: same walk entry/fold/abort logic; cross-checked against a flat
BFS on 6,650 random/spiral/snake/braided mazes, 0 mismatches.

Method
------
The whole grid is packed into ONE Python int, one bit per cell, with a zero
guard bit between rows (stride W = C + 1) so horizontal shifts never wrap.
One BFS level is then a handful of big-int ops instead of one Python step
per cell::

    nf = ((f << 1) | (f >> 1) | (f << W) | (f >> W)) & free

`free` holds the walkable cells not yet visited; each level is removed from
it with a single XOR (nf is always a subset of free).

When the frontier collapses to a single cell, the solver switches to a
corridor walk: it follows the corridor cell by cell, jumping whole straight
runs at once with bit tricks (per-row masks for horizontal runs, stride-W
bits for vertical runs). A jump stops at the first cell with a side opening,
a wall, or E. At a junction the walked segments are folded back into `free`
and the packed BFS resumes. The walk tracks its own visited set (per-row
bitmasks plus per-column bitmasks) and every candidate must still be in
`free`; a jump whose landing -- or whose landing's side neighbour -- is
already visited aborts the walk and the packed BFS recomputes the level
exactly. These guards are load-bearing: without them the solver can cycle
forever on loopy mazes (found by cross-checking against a flat BFS on
thousands of random, spiral, snake and braided mazes).

I/O (file based, per the bounty rules -- stdin is closed during grading):
reads the batch from $MAKEFUN_INPUT_DIR/<id>.in (or /input/<id>.in) and
writes the answers to $MAKEFUN_OUTPUT_DIR/<id>.out (or /output/<id>.out).
Python 3.13, standard library only, no network. Deterministic: two runs
produce byte-identical output.

Local results (VM, Python 3.12): practice test (40 mazes, ~212k cells)
~8 ms in-process, ~39 ms CPU per subprocess run; all kit examples pass.
v9 resubmit: 26% faster than v1 overall (practice 9.6 -> 8.1 ms,
serpentine 16.5 -> 10.2 ms, braided 27.6 -> 20.3 ms in-process).
"""
import os

_TAB = bytes([49]) * 256
_TAB = _TAB[:35] + b"0" + _TAB[36:]  # '#' -> '0', everything else -> '1'
HASH = 35

def solve_maze(rows, R, C, sr, sc, er, ec):
    W = C + 1
    walk = int(b"0".join(reversed([row.translate(_TAB) for row in rows])), 2)
    sbit = 1 << (sr * W + (C - 1 - sc))
    ebit = 1 << (er * W + (C - 1 - ec))
    f = sbit
    free = walk ^ sbit  # walkable and not yet visited
    d = 0
    chk = 3  # walk-entry check on level 1, then every 4th level (16th after 4 checks)
    cad = 4
    nchk = 0
    hwalk = (walk << 1) | (walk >> 1)  # cells with a horizontal neighbour
    rb_cache = [None] * R
    colmask = None
    maskC = (1 << C) - 1

    def rowbits(rr):
        v = rb_cache[rr]
        if v is None:
            v = (walk >> (rr * W)) & maskC
            rb_cache[rr] = v
        return v

    while True:
        d += 1
        nf = (f << 1 | f >> 1 | f << W | f >> W) & free
        if nf & ebit:
            return d
        if not nf:
            return -1
        chk += 1
        if chk < cad:
            free ^= nf
            f = nf
            continue
        chk = 0
        nchk += 1
        if nchk == 4:
            cad = 16
        if nf.bit_count() != 1:
            free ^= nf
            f = nf
            continue
        # ---------- corridor walk (single-cell frontier) ----------
        d_entry = d
        p = nf.bit_length() - 1
        r, b = divmod(p, W)
        c = C - 1 - b
        # previous-frontier neighbours of the entry cell (<= 2 cells)
        pr, pc, pr2, pc2 = -1, -1, -1, -1
        if c > 0 and (f >> (p + 1)) & 1:
            pr, pc = r, c - 1
        if c < C - 1 and (f >> (p - 1)) & 1:
            if pr < 0: pr, pc = r, c + 1
            else: pr2, pc2 = r, c + 1
        if r > 0 and (f >> (p - W)) & 1:
            if pr < 0: pr, pc = r - 1, c
            else: pr2, pc2 = r - 1, c
        if r < R - 1 and (f >> (p + W)) & 1:
            if pr < 0: pr, pc = r + 1, c
            else: pr2, pc2 = r + 1, c
        segs = [(0, r, b, b)]  # entry cell; the fold must remove it from free
        wvr = [0] * R  # walk-visited, per row (bit C-1-c)
        wvc = [0] * C  # walk-visited, per column (bit r)
        wvr[r] |= 1 << b
        wvc[c] |= 1 << r

        frc = [None] * R  # per-row `free` bits, built lazily during the walk

        aborted = False
        while True:
            # current-row free bits (cached; `free` is constant during a walk)
            frr = frc[r]
            if frr is None:
                frr = (free >> (r * W)) & maskC
                frc[r] = frr
            wvrr = wvr[r]
            cands = []
            # a candidate must still be in `free` (unvisited by the packed
            # BFS): after a junction resumes the BFS, a level-(k-1) cell can
            # sit next to the walk cell without being its predecessor, and
            # stepping onto it would fold it back into `free` forever.
            # visited(rr,cc) is inlined: wvr bit OR wvc bit.
            if c > 0 and rows[r][c - 1] != HASH and not (r == pr and c - 1 == pc) and not (r == pr2 and c - 1 == pc2) and not ((wvrr >> (b + 1)) & 1 or (wvc[c - 1] >> r) & 1) and (frr >> (b + 1)) & 1:
                cands.append((r, c - 1))
            if c < C - 1 and rows[r][c + 1] != HASH and not (r == pr and c + 1 == pc) and not (r == pr2 and c + 1 == pc2) and not ((wvrr >> (b - 1)) & 1 or (wvc[c + 1] >> r) & 1) and (frr >> (b - 1)) & 1:
                cands.append((r, c + 1))
            if r > 0 and rows[r - 1][c] != HASH and not (r - 1 == pr and c == pc) and not (r - 1 == pr2 and c == pc2) and not ((wvr[r - 1] >> b) & 1 or (wvc[c] >> (r - 1)) & 1):
                fru = frc[r - 1]
                if fru is None:
                    fru = (free >> ((r - 1) * W)) & maskC
                    frc[r - 1] = fru
                if (fru >> b) & 1:
                    cands.append((r - 1, c))
            if r < R - 1 and rows[r + 1][c] != HASH and not (r + 1 == pr and c == pc) and not (r + 1 == pr2 and c == pc2) and not ((wvr[r + 1] >> b) & 1 or (wvc[c] >> (r + 1)) & 1):
                frd = frc[r + 1]
                if frd is None:
                    frd = (free >> ((r + 1) * W)) & maskC
                    frc[r + 1] = frd
                if (frd >> b) & 1:
                    cands.append((r + 1, c))
            if not cands:
                return -1
            if len(cands) > 1:
                # junction: fold walked segments into free, resume BFS
                for seg in segs:
                    if seg[0] == 0:  # horizontal: (0, r, blo, bhi)
                        _, srow, blo, bhi = seg
                        free ^= (((1 << (bhi - blo + 1)) - 1) << (srow * W + blo))
                    else:  # vertical: (1, c, rlo, rhi)
                        _, scol, rlo, rhi = seg
                        bb = C - 1 - scol
                        n = rhi - rlo + 1
                        free ^= ((((1 << (n * W)) - 1) // ((1 << W) - 1)) << (rlo * W + bb))
                nf2 = 0
                for (cr, cc) in cands:
                    nf2 |= 1 << (cr * W + (C - 1 - cc))
                if nf2 & ebit:
                    return d + 1
                free ^= nf2
                f = nf2
                d += 1
                break
            nr, nc = cands[0]
            dr, dc = nr - r, nc - c
            steps = 0
            if dc:
                rb = rowbits(r)
                vert = 0
                if r > 0:
                    vert |= rowbits(r - 1)
                if r < R - 1:
                    vert |= rowbits(r + 1)
                if dc > 0:  # right: b decreases
                    mask = (1 << b) - 1
                    below = rb & mask
                    zeros = ~below & mask
                    olen = ((b - 1) - (zeros.bit_length() - 1)) if zeros else b
                    vb = vert & mask
                    steps = olen if not vb else min(olen, b - (vb.bit_length() - 1))
                else:  # left: b increases
                    mask = ((1 << C) - 1) ^ ((1 << (b + 1)) - 1)
                    above = rb & mask
                    zeros = ~above & mask
                    olen = (((zeros & -zeros).bit_length() - 1) - (b + 1)) if zeros else (C - 1) - b
                    va = vert & mask
                    steps = olen if not va else min(olen, (va & -va).bit_length() - 1 - b)
                if steps > 1:
                    bn = b - dc * steps
                    lnc = c + dc * steps
                    # landing must be unvisited (packed + walk) and its side
                    # neighbours must not be walk cells; else abort the walk
                    if not (frr >> bn) & 1 or ((wvrr >> bn) & 1 or (wvc[lnc] >> r) & 1):
                        aborted = True
                        break
                    if r > 0 and rows[r - 1][lnc] != HASH and ((wvr[r - 1] >> bn) & 1 or (wvc[lnc] >> (r - 1)) & 1):
                        aborted = True
                        break
                    if r < R - 1 and rows[r + 1][lnc] != HASH and ((wvr[r + 1] >> bn) & 1 or (wvc[lnc] >> (r + 1)) & 1):
                        aborted = True
                        break
                    if er == r and ((dc > 0 and c < ec <= c + steps) or
                                    (dc < 0 and c - steps <= ec < c)):
                        return d + abs(ec - c)
                    segs.append((0, r, bn, b) if dc > 0 else (0, r, b, bn))
                    wvr[r] |= ((1 << (steps + 1)) - 1) << (bn if dc > 0 else b)
                    pr, pc = r, c + dc * (steps - 1)
                    pr2, pc2 = -1, -1
                    c += dc * steps
                    b = bn
                    d += steps
                    if r == er and c == ec:
                        return d
                    continue
            else:
                # Vertical run: scan up to 4 rows with cached rowbits (cheap
                # for the short runs that dominate); fall back to the
                # bit-parallel column computation for longer runs. The scan
                # replicates its semantics exactly: steps = min(run length,
                # distance to the first cell with a horizontal neighbour).
                steps = None
                for _j in range(1, 5):
                    _rr = r + dr * _j
                    if _rr < 0 or _rr >= R:
                        steps = _j - 1
                        break
                    _rb = rowbits(_rr)
                    if not (_rb >> b) & 1:
                        steps = _j - 1
                        break
                    if (c > 0 and (_rb >> (b + 1)) & 1) or (c < C - 1 and (_rb >> (b - 1)) & 1):
                        steps = _j
                        break
                if steps is None:
                    if colmask is None:
                        colmask = ((1 << (R * W)) - 1) // ((1 << W) - 1)
                    colopen = (walk >> b) & colmask
                    hopen = (hwalk >> b) & colmask
                    if dr > 0:  # down
                        x = colopen >> (r * W)
                        t = x ^ (x >> W)
                        k = ((t & -t).bit_length() - 1) // W
                        h2 = (hopen >> (r * W)) >> W
                        steps = k if not h2 else min(k, 1 + ((h2 & -h2).bit_length() - 1) // W)
                    else:  # up
                        u = colopen & ((1 << (r * W)) - 1)
                        t2 = u ^ (u << W)
                        t2 &= (1 << (r * W)) - 1
                        k = (r - ((t2.bit_length() - 1) // W)) if t2 else 0
                        hu = hopen & ((1 << (r * W)) - 1)
                        steps = k if not hu else min(k, r - ((hu.bit_length() - 1) // W))
                if steps > 1:
                    lnr = r + dr * steps
                    frl = frc[lnr]
                    if frl is None:
                        frl = (free >> (lnr * W)) & maskC
                        frc[lnr] = frl
                    if not (frl >> b) & 1 or ((wvr[lnr] >> b) & 1 or (wvc[c] >> lnr) & 1):
                        aborted = True
                        break
                    if c > 0 and rows[lnr][c - 1] != HASH and ((wvr[lnr] >> (b + 1)) & 1 or (wvc[c - 1] >> lnr) & 1):
                        aborted = True
                        break
                    if c < C - 1 and rows[lnr][c + 1] != HASH and ((wvr[lnr] >> (b - 1)) & 1 or (wvc[c + 1] >> lnr) & 1):
                        aborted = True
                        break
                    if ec == c and ((dr > 0 and r < er <= r + steps) or
                                    (dr < 0 and r - steps <= er < r)):
                        return d + abs(er - r)
                    if dr > 0:
                        segs.append((1, c, r, r + steps))
                    else:
                        segs.append((1, c, r - steps, r))
                    wvc[c] |= ((1 << (steps + 1)) - 1) << (r if dr > 0 else r - steps)
                    pr, pc = r + dr * (steps - 1), c
                    pr2, pc2 = -1, -1
                    r += dr * steps
                    d += steps
                    if r == er and c == ec:
                        return d
                    continue
            # single step
            segs.append((0, r, C - 1 - nc, C - 1 - nc) if dc else (1, c, nr, nr))
            wvr[nr] |= 1 << (C - 1 - nc)
            wvc[nc] |= 1 << nr
            pr, pc = r, c
            pr2, pc2 = -1, -1
            r, c = nr, nc
            if dc:
                b = C - 1 - c
            d += 1
            if r == er and c == ec:
                return d
        if aborted:
            # walk hit a visited landing: discard it, redo this level exactly
            d = d_entry
            free ^= nf
            f = nf
        continue

def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outp = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(inp)[0]
    # Grader expects /output/<id>.out for input /input/<id>.in (scorer
    # looks up `${id}.out`; writing back `<id>.in` scores 0 on every case).
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    data = open(os.path.join(inp, name), "rb").read().split(b"\n")
    t = int(data[0]); i = 1; ans = []
    for _ in range(t):
        r, c = map(int, data[i].split()); i += 1
        rows = data[i:i + r]; i += r
        block = b"\n".join(rows)
        sp = block.find(b"S")
        ep = block.find(b"E")
        sr, sc = divmod(sp, c + 1)
        er, ec = divmod(ep, c + 1)
        ans.append(str(solve_maze(rows, r, c, sr, sc, er, ec)))
    open(os.path.join(outp, out_name), "w").write("\n".join(ans) + "\n")

main()
