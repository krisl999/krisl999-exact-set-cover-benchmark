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
- Round 4 added: SWAR dominance scan, one-pass renumber + branch
  tables, SWAR greedy argmax, map-iterator parsing, child ordering by
  subset-size range (residual-size sort with a greedy-cover bonus on
  uniform instances, low-gain deferral otherwise), gated gap narrowing
  (min-conflict packing bound + budget-capped drop-3 local search on
  the greedy cover), and gated dual-feasible element weights
  (coordinate ascent from greedy-cover pricing; the residual weight
  sum rides in the high bits of the packed gains, so the extra prune
  is one integer compare per node).
- Round 5 (final) added exclusion branching: the i-th child branch
  forbids options 0..i-1, partitioning the search by the first tried
  option a cover uses and killing duplicate subtrees sibling dominance
  misses (nodes -12.5%); the dual-weight gate was extended to hard
  gap-3 instances (ub >= 10) and the dynamic branch scan widened
  8 -> 12. The duplicated dual search variants were merged back into
  the plain search (threshold as a default argument), cutting source
  59 -> 48 KB and per-run compile time by about a fifth, since every
  scored run compiles the source fresh.

## Local results

Official examples (ex1-brief, ex2-edges, p1-practice, p2-large) all match
the reference outputs exactly; in-process solve about 0 / 18 / 49 / 38 ms
(limit 1.7 s per test). Six synthetic hidden-style batches:
294 -> 215 -> 191 -> 180 -> 165 -> ~155 ms across five optimization
rounds. 2500 random small instances match brute force, synthetic
batches match the previous version's answers; `python3 test_main.py`
passes.
