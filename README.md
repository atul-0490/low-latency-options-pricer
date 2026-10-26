# Low-Latency Black–Scholes Options Pricer

A single-threaded C++20 engine that reprices European call options on a stream of market updates. It uses a table-driven normal CDF, cache-aligned per-option state and a quoting policy driven by profit feedback.

![C++](https://img.shields.io/badge/C%2B%2B-20-00599C) ![Contest](https://img.shields.io/badge/Low%20Latency%20Challenge-2026-orange)

## Overview

This is an entry for the 2026 Low Latency Challenge. The grader registers a set of call options (strike and expiry, grouped by underlying asset), then streams updates one at a time: frequent underlying-price ticks and occasional per-option volatility updates. After each update the solution may return Black–Scholes prices for any subset of options. Prices close to a hidden reference earn profit and prices too far away lose money. Only time spent inside `process()` counts against a 1-second budget per test, and the code must be single-threaded with no I/O.

The goal is therefore twofold: keep every call fast, and decide which options are worth quoting at all.

## Highlights

- **Table-driven normal CDF.** The exact CDF and PDF are precomputed on a 1/128 grid over [-9, 9]. Each lookup is refined with a 5th-order Taylor expansion around the nearest node, so `N(x)` costs one table load and a short polynomial, with no `erf` or `exp` on the hot path. A combined `normCdfPdf` returns N(d1) and φ(d1) together, which gives vega almost for free.
- **Per-option precomputation.** ln K, K·e^(−rT) and √T are computed once at registration. ln S is computed once per underlying tick and shared by every option on that underlying. Each reprice is then one division, a few multiply-adds and two table lookups.
- **Cache-friendly data layout.** Options are sorted into contiguous ranges per underlying with a counting sort, so an underlying tick reprices one contiguous slice of a 64-byte-aligned `Opt` array.
- **O(1) quote bookkeeping.** The set of actively quoted options is kept as a dense `Valuation` array with swap-remove activation and deactivation. The return value is a single contiguous copy.
- **Fast ID lookup.** `IdMap` uses a flat direct-indexed table when IDs are compact and falls back to open addressing with Fibonacci hashing otherwise.
- **Allocation hygiene.** Inside `createSolution()`, which is outside the timed budget, glibc `mallopt` raises the `mmap` threshold to 512 MB and disables heap trimming, and a 256 MB block is pre-faulted. Allocations inside `process()` then reuse memory that is already mapped, instead of paying for page faults or `mmap`/`munmap` calls.
- **Feedback-driven quoting policy.** Each option moves through a state machine (`NoVol`, `WaitS`, `Active`, `Stopped`) driven by the `previousScores` feedback:
  - an option whose quote loses money stops quoting until a fresh volatility arrives;
  - unchanged quotes are re-sent on every tick only while they are profitable in aggregate;
  - options with no volatility yet are quoted from a borrowed or prior σ, but only when vega × (assumed σ error) is below an absolute and relative price cap, as for deep in-the-money or near-expiry options.

  Each heuristic switches itself off if its sampled profit turns non-positive.
- **Robust inputs.** NaN, infinite or non-positive prices and volatilities, as well as zero expiry, are handled explicitly, so a bad input cannot crash `process()` or produce a NaN price.

## How it works

```
createSolution()   pre-fault heap, build N(x)/φ(x) table
registerOption()   buffer options
first process()    group options by underlying, build ID maps, precompute ln K, K·e^(−rT), √T

process(update, previousScores):
  1. map instrumentId -> dense index            (IdMap)
  2. apply previousScores                       (stop losing quotes, update carry/one-sided stats)
  3. 'U' update: ln S once, reprice active options of that underlying
     'V' update: reprice that option, (re)start its quoting cycle
  4. return active quotes (carry mode) or only the options just repriced
```

All the logic is in [`llc-2026/solution.cpp`](llc-2026/solution.cpp), a single file as the contest requires. Behaviour can be tuned at compile time with `-D` macros (`LLC_CARRY`, `LLC_ONE_SIDED`, `LLC_MAX_LOSSES`, `LLC_TRACK`, ...). `LLC_TRACK=1` turns on an experimental volatility tracker: it uses a dithered, adaptive-step search on the profit signal to follow σ drift between volatility updates. The tracker is off by default.

## Results

According to the commit history, the first full submission (`V1`) scored a **leaderboard total of 77.95**, summed over the 6 graded tests. The later commits record the score as unchanged ("same score").

## Getting started

Prerequisites: Linux with glibc (for `mallopt`) and `g++` 13 or newer.

```bash
cd llc-2026

# Build and run the local checker
g++ -std=c++20 -O3 -I template solution.cpp template/test_main.cpp -o check
./check
```

The checker in [`template/test_main.cpp`](llc-2026/template/test_main.cpp) runs these checks:
- every returned valuation follows the contest rules: known ID, finite, at most one per option per call, at most n + 64 per call;
- prices match an independent `long double` Black–Scholes reference;
- the solution survives malformed inputs;
- a simulated market with drifting volatility produces sensible quotes;
- a 1,000,000-call budget run reports median, p99 and max `process()` latency.

The contest grader compiles the submission with `g++-13 -std=c++20 -O3 -static`.

## Project structure

```
llc-2026/
├── solution.cpp          # the submission: Solution class + createSolution()
├── llc_math.hpp          # standalone Black–Scholes / normal-CDF helpers (incl. vega/volga expansion)
└── template/
    ├── api.hpp           # contest API (provided)
    ├── solution_template.cpp   # empty starter (provided)
    └── test_main.cpp     # local checker and latency benchmark
```

## Team & acknowledgements

Built by Atul Kumar.

Entry for the Low Latency Challenge 2026. The organisers provided the problem statement, `api.hpp` and `solution_template.cpp`. The organisers' minimal `test_main.cpp` runner was extended into the checker described above.
