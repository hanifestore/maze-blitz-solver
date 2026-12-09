# 64-Maze Blitz — fastest Python solver

[![make.fun · u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/hanifestore/maze-blitz-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/hanifestore/maze-blitz-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Entry for the make.fun bounty
[64-Maze Blitz: Fastest Python Solver Wins](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
($2, 3 places, free entry).

One Python 3.13 program (`main.py`, standard library only, no network).
It reads a batch of mazes from `<input>/<id>.in` — the only file in the
input directory — and writes one answer line per maze to
`<output>/<id>.out`. The directories are the `/input` and `/output`
mounts in a container; the harness also names them through the
`MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` environment variables
(which the process driver sets to the mounts' host directories), so
those are read first and `/input`, `/output` are the fallback.
Standard input is closed and standard output is not read, so the program
works purely on those two files. Every answer is the fewest 4-direction
steps from `S` to `E`, or `-1` if unreachable.

## Input format

```
T
R C
< R lines of exactly C characters: '.' open, '#' wall, 'S' start, 'E' exit >
... (repeated per maze)
```

Bounds (per the bounty rules): `1 ≤ T ≤ 64`, `2 ≤ R, C ≤ 120`,
at most 250,000 cells per test, exactly one `S` and one `E` per maze.

## Method

The whole grid is packed into ONE Python int, one bit per cell, with a
zero guard bit between rows (stride `W = C + 1`) so horizontal shifts
never wrap. One BFS level is then a handful of big-int ops instead of
one Python step per cell:

```
nf = ((f << 1) | (f >> 1) | (f << W) | (f >> W)) & free
```

`free` holds the walkable cells not yet visited; each level is removed
from it with a single XOR (`nf` is always a subset of `free`).

When the frontier collapses to a single cell, the solver switches to a
corridor walk: it follows the corridor cell by cell, jumping whole
straight runs at once with bit tricks (per-row masks for horizontal
runs, stride-`W` bits for vertical runs). A jump stops at the first cell
with a side opening, a wall, or `E`. At a junction the walked segments
are folded back into `free` and the packed BFS resumes. The walk tracks
its own visited set (per-row bitmasks plus per-column bitmasks) and every
candidate must still be in `free`; a jump whose landing — or whose
landing's side neighbour — is already visited aborts the walk and the
packed BFS recomputes the level exactly. These guards are load-bearing:
without them the solver can cycle forever on loopy mazes (found by
cross-checking against a flat BFS on 6,650 random, spiral, snake and
braided mazes, plus all kit examples and synthetic batches).

Everything is deterministic: no randomness, no clock reads, no
time-based cutoffs. Two runs over the same input write byte-identical
output.

## Local results

All three kit examples pass (answers match the reference exactly):

| case | mazes | answers | time (subprocess CPU) |
| --- | --- | --- | --- |
| ex1-brief | 2 | `8`, `-1` | ~32 ms |
| ex2-edges | 15 | `1, -1, 2, 2, 1, 119, 119, 6, 9, -1, -1, 8, 16, 4, 40` | ~31 ms |
| p1-practice | 40 | first five `110, 52, 185, 13, 8` | ~44 ms |

Practice test in-process: ~8 ms for all 40 mazes (~212,000 cells).
Synthetic hidden-like batches (in-process, all correct): serpentine
~10 ms, open ~5 ms, braided ~20 ms, dense ~6 ms. Three-case subprocess
total: ~100 ms CPU (min of 5 runs); a do-nothing program measures
~75 ms on the same machine, so the net is ~25 ms. For reference, the
flat-grid BFS from the bounty rules takes ~74 ms per subprocess run on
the practice test alone.

v9 (this resubmit) is ~26% faster than the v1 that scored 52.1 ms on the
dev leaderboard (rank 81/944): practice 9.6 -> 8.1 ms, serpentine
16.5 -> 10.2 ms, braided 27.6 -> 20.3 ms in-process. Changes vs v1:
walk-entry bit_count check every 4th level (16th after 4 checks),
hoisted hwalk, per-row `free` cache + inlined walk-visited tests,
vertical runs scanned up to 4 rows before the bit-parallel fallback.

## Files

- `main.py` — the solver (the only program file)
- `LICENSE` — MIT
- `README.md` — this file
