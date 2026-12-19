# Fixed right-GMRES load pilot

Run from the HIFIR root on Linux x86-64 with GCC, LAPACK/OpenBLAS and Python 3.13 (tested with NumPy 2.5.5 and SciPy 1.18.1). Use the matching release i32 shared library with its default 64-bit CSR offsets and 17-entry parameter array. Do not substitute a different ABI.

```sh
export OMP_THREAD_LIMIT=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cmake --preset release
cmake --build --preset release --target hifir_i32_shared
g++ -std=c++17 -O2 -Wall -Wextra -fopenmp -Isrc bench/load/swap.cpp -o build-release/load-swap -lopenblas
build-release/load-swap
python bench/load/projection.py
(ulimit -v 2097152 && python bench/load/pilot.py build-release/libhifir/libhifir_i32.so > build-release/loads.json)
python bench/load/check.py < build-release/loads.json
```

The swap executable calls the actual example. Its nonzero stagnation flag, one product, zero reported iterations and two identity calls are expected. The second projection is absent. The Python controls separately test continuing through stagnation, zero loads, zero images, breakdown, two actions sharing a first direction, and signed loads sharing the first residual.

The pilot uses one fixed factor per drop tolerance for the 48 by 48 interior grid. All other numerical controls use library defaults. Within each family and split, consecutive rows share magnitudes. The generator uses seeds 13801 and 13802. Each split has 16 pairs per family. Timings cover the Python harness, C solves, two-pass Arnoldi, small least squares, physical trial updates and true residual checks at each step. Every arm stores preconditioned vectors to avoid a correction solve. The target is 1e-10 relative within 60 steps. Diagnostic GMRES(3) continues separately to step six when possible and checks against direct projection on the actual image columns.

The two policies reuse the first two steps. A ridge model estimates the difference in solve seconds between restart lengths 3 and 8. The blind policy computes the same features but selects by the fitted intercept alone. The fixed arms skip the model. The predictive test compares log first residual and its square with the same terms plus log second-to-first residual ratio and its square. Both regressions use unit ridge penalty after standardization. Endpoints use log10 residual ratios for steps 3 over 2 and 6 over 3. A ratio after convergence may be noise. Treat a score as inconclusive when over 10% of test endpoints reach the 1e-12 floor.

JSON contains both factors in order (default, 0.01). Each has C API stats and parameters, raw traces and five randomized timing repeats per arm. Times are wall seconds. Batch time charges setup and sums per-load medians, adding all calibration solves and fitting for either policy. The steady total omits common setup and calibration. Counts include all repeats. Timing-trained choices can vary. The checker validates successful runs, separates warmup and diagnostic work, checks policy trajectories against the selected fixed arm and reconstructs the held-out errors. The per-load minimum of the two recorded fixed medians is an optimistic retrospective comparison.

## Signed lower-column exchanges

The small calibration driver uses the C++ general FP64 QRCP path. The opt-in
API also works directly with a larger caller's own CSR matrix, memory checks
and solve driver. A zero-based setup direction is in original equation order.

```cpp
hif::LoadDrop guard;
guard.probes = {rhs};  // one or more std::vector<double> directions
hif::HoldTrace trace;
trace.load = &guard;
hif::DefaultHIF factor;
factor.factorize(A, options, 0, &trace);
```

Leave the pointer null for traced stock. Use separate objects per build.
The caller owns both objects. Keep the dense storage limit appropriate to
the run. The default 64 MiB limit covers only two dense matrices.
Ordinary Crout passes may exchange one retained live destination for an
omitted nonzero at least half its magnitude. For each pivot the retained
count equals stock on the current prefix. Later fill can differ. A column
with no live donor has no exchange. Dynamic deferral can move either
endpoint out of the triangular block. The pivot kernel always uses stock.

The marginal cost of omitting a contribution a at destination i with
previous omissions d is a dot (2d + a), summed over probes. Restore only
on strict improvement over the smallest magnitude live donor. This is a
local score. Setting `guard.absolute = true` takes absolute values in the
omission account only. Both versions propagate signed forward values.
The next load uses the committed leading solve and extracted E block.
The factorization timer surrounding the call includes that reduction.
Individual attempt timers end before the reduction.

Build from the repository root using the Python dependencies above. Use a
single thread and avoid fast math for this study. The bridge accepts only
trusted native arrays from the script and rejects n above 4096.

```sh
export OMP_THREAD_LIMIT=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p build-release
g++ -std=c++17 -O2 -Wall -Wextra -fopenmp -fPIC -shared -Isrc bench/load/guard.cpp -o build-release/guard.so -lopenblas
python bench/load/guard.py build-release/guard.so check
```

The check exercises all arms on a four-row fixture and inspects terminal QR
on a 16-row tridiagonal. Run calibration separately.

```sh
(ulimit -v 2097152 && timeout 900 python bench/load/guard.py build-release/guard.so calibrate > build-release/guard.jsonl)
```

Expect 81 paired blocks plus a final elapsed-time record. Preserve partial
outputs and exit status on failure. The single-threaded 48 by 48 Poisson
fixture uses two pairs per family from seed 13901. Setup 0 or 1 targets
that member of the first pair. Setup 2 uses the pair as a two-vector basis.
The four solve rows stay in generator order, with execution order recorded.
The second pair tests reuse. The wrong twin becomes a known direction when
solving for that twin. Inspect `matches_setup_probe` and
`equivalent_signed_arms` before interpreting contrasts. The stock arm uses
the same trace without a guard. Blind uses independent Rademacher directions.
Ones adds an alternating direction for two probes. The wrong basis uses
the next family. Absolute and signed use the same actual probes.

- `pass.attempt` indexes the attempt array. Keep retry work separate from
  committed changes. `numeric` counts restored numerical drops, the remaining
  swaps come from space limits. `block_in` and `block_out` count endpoints
  in the stored lower block. The first 32 exchanges per pass include original
  IDs. Cancellation compares net and unsigned omitted action over live slots.
- `L_added` and `L_removed` compare final triangular patterns to traced stock.
  The samples are (one-based level, 4096 times original pivot unknown plus
  original destination equation), with zero-based active IDs. Compare factor
  storage, per-level fill and terminal dimension across all three settings.
  Equal caps alone do not establish matched cost.
- Times are seconds. `single_s` and `four_s` include setup. `all_in_s` adds
  diagnostics and comparisons. Total calibration time includes the common
  input and reporting work. Peak RSS in KiB is cumulative across the process.
  Report each failure before summarizing paired timings.
- Solves reuse GMRES(8) above. Diagnostic actions are counted separately.
  The first three relative defect powers and direct image-space minima are
  distinct. Projector distances use the Frobenius norm in correction and
  image space, with SVD ranks at max(shape) times machine epsilon times the
  largest singular value. Distances compare to stock, or to the unscaled
  version of the same factor for the doubled-action control. Missing steps
  after breakdown stay absent. Inspect failed scale checks before attribution.

### Validate the calibration record

```sh
python bench/load/check_guard.py --check build-release/guard.so
python bench/load/check_guard.py < build-release/guard.jsonl
```

The first command uses four synthetic rows and rejects deliberately corrupted
counts, costs, probes and pattern differences. The second checks the full
sequence of settings, load hashes, arm order, trial costs, storage, exchange
samples, diagnostic bounds, scaled spaces and solve calls. Opposite single
setups give an internal replay. A signed build for one twin and the wrong
build for the other have the same setup load and must reproduce each other's
exchanges and residual curves. They are dependent observations.

Preserve any failed block. A successful report gives descriptive paired
time ratios, pooling the three families within each setting. Compare final
fill, duplicate directions, individual families and application counts
before interpreting a time difference. Checks on logged numbers cannot
independently establish a true residual or reconstruct an unrecorded factor.

The checker reconciles regular 60-application limit stops across the full
stream, prints their count and exits with failure if any occurred. Settings
with such stops have no solve-time ratio. Malformed records, breakdowns and
other unexpected failures stop the checker immediately.

## Offline single-exchange replay

From the repository root, use a fresh output path and a single thread.
The native bridge only accepts trusted inputs. The replay entry point has
a separate limit of 65,536 active equations. It preserves the stock dense
decision and rejects allocation of a dense FP64 pair above 64 MiB, including
when the trace is null. The original calibration interface is unchanged.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
mkdir -p build-release
g++ -std=c++17 -O2 -Wall -Wextra -fopenmp -fPIC -shared -Isrc bench/load/guard.cpp -o build-release/guard.so -lopenblas
python bench/load/test_replay.py
python bench/load/guard.py build-release/guard.so check
(ulimit -v 2097152 && timeout 90 python bench/load/replay.py build-release/guard.so build-release/sample --side 160 --seed 57000)
python bench/load/check_replay.py build-release/sample
python bench/load/report.py build-release/sample
```

Replace `--side N` (interior five-point Dirichlet grid) with `--case DIR`
for mixed inputs. Supply sorted zero-based square CSR with no explicit zeros
as little-endian arrays `ptr.i64`, `col.i32`, `val.f64`, effective load
`rhs.f64` and byte field tags `field.u8` in active order. Tags 0 through 4
identify x vertex, x edge, y vertex, y edge and pressure. The supplied
physical load gets a separate solve, outside the random twin comparison.

Each invocation uses five PCG64 streams at consecutive seeds starting at
the specified seed. They generate normalized absolute Gaussian magnitudes,
two independent sign patterns, a blind sign vector and the event sample.
The fourth setup probe alongside the twins and blind signs is normalized
ones. Each event records the incoming signed pivot load, previous signed
omissions and sums of absolute omissions at both destinations, after
scaling, permutation and committed reductions. Signed and unsigned scores
use identical forward propagation. Strictly positive omitted-minus-retained
marginal cost predicts a swap. Ties retain. A whole-vector sign flip is an
invalid wrong-load control.

### Reading records.jsonl

The first line pins the recipe and input hashes. Each following line covers
one build. Target -3 runs the default numerical parameters, -2 runs active
dropping without a trace, -1 traces the same stock decisions, and 0 scans
eligible columns without editing. Active dropping sets both tolerances to
0.01 and both fill multipliers to 3. Compare the three active no-edit paths
on final maps, L pattern, levels, storage, rank, probe actions, solutions,
exit flags and full residual histories. Treat missing `complete` as a partial
run. Preserve stderr and the exit code on any error.

A positive target indexes the scan starting at one, including attempts
discarded before pivot fallback. All other indices into arrays start at zero.
At most eight events are sampled uniformly without replacement, sorted
before execution. Each fresh setup exchanges one smallest retained live L
entry for the largest nonzero omitted live entry of at least half its
magnitude. Equal magnitudes prefer lower local slots. The selected entry
replaces the donor in place. All downstream work follows stock rules.
The driver checks matching prefix events, previous Schur fingerprints and
the stored pattern when the edited pass commits. The bridge uses native
byte FNV-1a fingerprints, split into two halves, for Schur structure and
structure plus values. Compare these within one ABI only. Pattern and map
hashes use original active IDs. The legacy exchange gain aggregates all
probes and is excluded from predictions.

Each solve uses zero-start right GMRES(16), two orthogonalization passes
and at most 96 factor applications. Verify the true residual at each step
against a relative tolerance of 1e-10. Store the original RHS, first-cycle
image columns and final iterate for scan and edits. Each common step has
a squared residual difference (stock minus forced swap), its change since
step one, and a separate image projector distance. Post-restart trajectories
have different starting residuals. The checker uses pivoted thin QR and
recomputes final residuals from the saved arrays. Times are seconds, RSS
is cumulative KiB. Setup, diagnostic, verification, and application times
are components of observed totals. Shared counterfactual labels do not
measure the runtime of a deployed rule.

The report displays forced swap and retain alongside actual, wrong,
absolute, ones, blind and magnitude decisions. Step-four capture uses only
common available pairs for every rule. Calls and failures use all matched
opportunities, even when one arm stops before four. Failed solves count
as 97 for the call contrast. To summarize one panel supply its eight output
directories in fixed order with `--bootstrap-seed SEED`. Use separate
invocations for distinct panels. Matrix means get equal weight and the
10,000 resamples keep each matrix intact. The force row is descriptive.
Inspect coverage and failures before interpreting thresholds. The report
does not establish validity of the supplied discretization.

The optional `--wide-products` switch accumulates the outer sparse
products, trial update and residual subtraction in NumPy long double.
It requires a wider mantissa than FP64. HIF inputs, factors, applications,
Arnoldi vectors, small least squares and returned iterates stay FP64.
This can change stopping steps on ill-conditioned systems. Choose one
mode before evaluating a panel and use it on every arm. The checker
reports native FP64 residuals that cross the stopping threshold on
the saved scan and edit solutions. Both modes require the image minimum
and verified residual to agree within 1e-10 absolute.
