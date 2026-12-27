# Exact Set Cover Benchmark — fast exact solver

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/krisl999/krisl999-exact-set-cover-benchmark/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/krisl999/krisl999-exact-set-cover-benchmark/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact solver for batches of set-cover instances (U ≤ 40 elements, M ≤ 64
subsets, T ≤ 64 instances): prints the minimum number of subsets covering
the universe, or -1 when impossible. Python 3.13, standard library only.
Reads `/input/<id>.in`, writes `/output/<id>.out` (stdin/stdout fallback
for local checks).

## How it works

- Subsets are Python-int bitmasks; parsing is a table-lookup pass.
- Duplicate, empty and dominated subsets are dropped first (grouped by
  size, since equal sizes never dominate each other); impossible
  instances are caught by the union check before that. Essential sets
  are forced and dominated elements dropped on structured instances;
  disconnected components are solved separately.
- Elements are renumbered rarest-first, so the branch element of a
  residual mask is its lowest set bit; branch options store positive
  complements, so a child residual is one AND.
- Decision search "can r subsets cover u?" for r from a lower bound up.
  Bounds: greedy cover above; packing, size and a SWAR gain bound (the r
  largest residual gains must reach the uncovered count, packed gains
  maintained incrementally, biased by the SWAR high bits, with a cache)
  below. r = 1/2/3/4 are specialized with the inner levels inlined;
  children are size-pruned in the parent, sibling dominance prunes
  supersets of failed siblings (r >= 5), the branch element is chosen
  dynamically among the 8 rarest residual elements (r >= 6), a cheap
  redundancy elimination tightens the greedy cover, and the greedy
  cover's subsets are tried first at the rarest elements' branches
  when the bound gap is at least 2. There is deliberately no fail
  memo: A/B measurement showed dict inserts/lookups for failed
  residuals cost ~8% more than rechecking those subtrees.
- Every choice above was A/B-tested on this bounty's practice/large/
  edges files plus synthetic hidden-style batches, with ablation of
  each kept item in the final combination (a renumber tie-break and an
  extra packing bound were merged, measured net-negative, and dropped).

## Local results

Official examples (ex1-brief, ex2-edges, p1-practice, p2-large) all match
the reference outputs exactly; in-process solve about 0 / 20 / 61 / 46 ms
and whole-run wall time locally about 23 / 44 / 86 / 69 ms including
Python start (limit 1.7 s per test). Six synthetic hidden-style batches:
294 -> 215 -> 191 ms across two optimization rounds. 1500 random small
instances match brute force, 92 synthetic batches match the previous
version's answers; `python3 test_main.py` passes.
