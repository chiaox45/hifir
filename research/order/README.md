# Bounded first-level order exchanges

This research driver targets the real FP64 general kernel with 32-bit indices,
64-bit offsets and the default LP64 QRCP backend. It uses an isolated include
directory. No change to the installed headers, sparse dropping, pivot criteria,
terminal dispatch or GMRES is required. Build from the repository root with
Python 3.13, NumPy 2.5.5, SciPy 1.18.1, GCC and OpenBLAS.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B research/order/test_order.py
python3 -B research/order/overlay.py isolated
g++ -std=c++17 -O2 -DNDEBUG -fopenmp -Iisolated/src -Isrc -Iresearch \
  isolated/research/replay/stock.cpp -lopenblas -o isolated/probe
(cd isolated && ./probe --self-test)
```

The generator checks each insertion point for a unique match. The test feeds
separate row and column permutations through the hook twice from the original
inputs, then checks the same pairs at level two. No forced solver retry is used.

## Inputs and execution

Use the stock replay limits, including a virtual memory limit, a dense pair
limit and an external resource monitor. The driver writes into its working
directory. Use a fresh directory per process and retain stdout as `log`.
Exit 1 means the solve missed tolerance. Preserve its history and solution.
Stop on other nonzero exits. Each audit temporarily writes the factor arrays
to disk for byte comparisons. Include selection, verification and all retries
in the resource ledger.

For a smooth G1 square with subdivisions N and denominator D, supply the
absolute path CASE of the original export, the simultaneous permutation
14603 export at CASE-order and untouched stock replay outputs at CASE.off
and CASE-order.off. The panel helper uses these as read-only inputs. W is
an absolute path to an empty output directory for that geometry.

1. Run `isolated/probe CASE off stock` and `isolated/probe CASE trace stock` in
   W/1.off and W/1.trace respectively, using the absolute path to the probe.
   Run the evaluation below for arm 1 before continuing.
2. Run `python3 -B research/order/panel.py W --case CASE --n N --d D > W/plans.json`.
   This only reads the first attempt's order, eligibility and input-indexed
   scales from the stock trace. It writes a plan per selector. No solution,
   downstream factor or RHS data enter selection.
3. Repeat the two modes in W/ARM.off and W/ARM.trace in ascending arm order.
   Arm 2 uses CASE-order and stock. Arm 3 uses CASE and auto. Arms 4 through
   9 use CASE and W/planARM. Evaluate each pair before starting the next.
4. Evaluate with `python3 -B research/order/panel.py W --case CASE --n N --d D --arm ARM > W/ARM.json`.
   The development summary command `python3 -B research/order/panel.py ROOT`
   expects three W directories under ROOT named 1, 1000 and 10000.

## Interpretation

For eligible size m, exchange floor(m/64) disjoint pairs at distance floor(m/2).
Plans contain n and m, all n ordered row and column IDs, then sorted zero-based
positions in the first half. The reader rejects mismatched inputs or invalid
exchanges. It rebuilds both inverse maps. Selected positions depend on the
difference in the two endpoint scores, descending, with a fixed blind tie order.

* 4 uses the largest absolute coefficient on either axis.
* 5 uses the entrywise absolute sum of the initial off-pivot outer product
  divided by the absolute pivot, including couplings outside the eligible block.
* 6 through 8 use PCG64 permutations seeded 24611 through 24613.
* 9 uses the maximum triangle shape score over incident supports, computed
  as the sum of squared edge lengths divided by eight times the area.

The checker reconstructs both permutation chains, verifies the rectangular
couplings against the scaled matrix at each level, checks QR column scatter
and counts retained array capacities after the solve. The count includes the
dense backup and solver work buffers. Allocator metadata, process I/O, the
separate selector and transient storage belong in peak process measurements.
Factor slots include the terminal square once. Always inspect actual slots
and bytes separately from numerical outcomes. A tied ordering supplies one
observation. Pressure errors use the mass-centered gauge.

## Paired Stokes controls

Use the square generator with its original numbering. The optional
`--full-pressure` flag keeps every pressure equation. For discrete loads
it multiplies the full matrix by the original signs before any gauge
change. The reference command with the same flag uses two principal
solves and checks their zero lifts against every original equation.

With the build and resource limits above, run the following from the root
in fresh directories. Both orders support the same controls.

```sh
python3 research/stokes/assemble.py 36 1 smooth pin
python3 research/stokes/assemble.py 36 1 smooth full --full-pressure
mkdir bc ad
(cd bc && ulimit -v 3145728 && ../isolated/probe ../full trace stock project >log 2>audit)
(cd ad && ulimit -v 3145728 && ../isolated/probe ../pin trace stock ../full >log 2>audit)
python3 research/stokes/reference.py 36 1 smooth full --full-pressure --solution bc/solution.f64
```

The first replay always uses the exported system and unmodified inverse.
The optional final argument starts a second zero-start solve with the
same factor object. Use `project` only on a full system. This subtracts
the Euclidean pressure mean before and after each inverse call, including
cycle updates. Each `project` row gives the two removed means. A path
instead supplies a full system for a p0-pinned replay. The probe checks
its restriction, deletes the first pressure component on inverse input
and inserts zero on output. Geometry, compatibility and nullity checks
remain the caller's responsibility.

The `control` line separates the histories. Exit 0 or 1 and `solution.f64`
describe the first solve. Read both `solve` lines separately. Paired runs
write `baseSTEP.f64` and `controlSTEP.f64` at every true residual, including
the final one. Timings include checkpoint writes. Use the full export for
both control residuals. For field errors center with the consistent mass.
