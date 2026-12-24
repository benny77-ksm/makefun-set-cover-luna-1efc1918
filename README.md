[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/benny77-ksm/makefun-set-cover-luna-1efc1918/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/benny77-ksm/makefun-set-cover-luna-1efc1918/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

# Exact Set Cover Benchmark (Python)

Reads the sole `/input/<id>.in` file (or `$MAKEFUN_INPUT_DIR`) and writes
`/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`), one line per instance: the
minimum number of subsets covering the universe, or -1 if impossible.

Method per instance, with subsets as Python int bitmasks:

- drop empty/duplicate/dominated subsets, renumber elements rarest-first;
- greedy upper bound, tightened by an adaptive-width beam search branching
  on subsets covering the rarest uncovered element;
- lower bounds from the largest subset sizes and from element packings;
- exact branch-and-bound from above: depth-first search for a cover smaller
  than the current upper bound, branching on the rarest uncovered element,
  pruned by the size-prefix bound, packing bounds (both element orders),
  and a failed-state memo; budget 1 and 2 are checked directly.

Standard library only.
