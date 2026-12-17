# Futoshiki Blitz: hidden-single queue propagation solves 60 hardest generated 8x8 minimal-clue puzzles in 61 ms, ~105x faster than sweep propagation

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Bradestudio/futoshiki-blitz-hidden-single-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Bradestudio/futoshiki-blitz-hidden-single-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Entry `Bradestudio/futoshiki-blitz-hidden-single-solver` for
https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989

`main.py` (Python 3.13, standard library only) reads a batch of Futoshiki
puzzles from `/input/<id>.in`, writes the solved grids to
`/output/<id>.out`, and also supports stdin to stdout for the brief's
sample check.

How it solves, and why it is fast:

- Each cell's candidates are a bitmask; propagation is queue-driven
  (only cells whose domain shrank are reprocessed), never a full sweep.
- A singleton value leaves its row and column; each inequality
  `a < b` trims `a` below `max(b)` and `b` above `min(a)`, so bounds
  travel through still-empty cells.
- Per-row/per-column candidate counts are maintained incrementally,
  so a value that fits in only one cell of a unit (a hidden single)
  is assigned the moment its count drops to one. This is the extra
  deduction beyond plain queue propagation.
- Branching is MRV (fewest candidates, inequality-degree tie-break)
  with values tried least-constraining first; the small domain/count
  lists are copied per guess. Deterministic output.

Measured locally (solve time only, Python startup excluded):

- All 3 public examples (41 puzzles) match the reference output
  exactly; 14.7 ms total.
- 120 generated minimal-clue puzzles (mostly 7x7/8x8, clues removed
  while the solution stayed unique): 64.5 ms, vs 1,281 ms for a
  sweep-propagation solver with the same branching (~20x).
- The 60 hardest of 400 generated minimal-clue 8x8 puzzles, ranked
  by sweep-solver time: 61.4 ms, vs 6,462 ms for the sweep solver
  (~105x). Every generated solution was verified against the known
  Latin square.
- Naked/hidden-pair scans, probing, dynamic-degree tie-breaks and
  transitive inequality edges were implemented and measured; each was
  slower on these sets, so none is used.
