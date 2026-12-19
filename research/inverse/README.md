# Signed inverse growth on nodal P1 meshes

This is a diagnostic of stock general FP64 Crout decisions. It never requests holds. Set `HoldTrace::observe` to receive one synchronous event per eligible candidate. Copy the event to keep it. Its attempt is the zero-based index into `trace.attempts`. Read retry and commitment from that vector after factorization. Threshold pivot searches can probe several alternatives. Only the actual post-swap candidate is counted. Diagonal rejects have no side records.

The position counts candidates, while the step counts preceding acceptances. Both start at zero. Source steps are compressed prefix positions. Original row and column IDs can differ. For each side the product is the retained coefficient times the earlier signed estimate. The largest absolute term wins, earliest step on ties. Its contribution to the triangular solve has the opposite sign. A zero count means no source. The estimator chooses the larger magnitude of 1 minus the signed sum and −1 minus that sum, preferring the former on ties.

## Linux smoke check

Build from the repository root with C++17 and OpenBLAS. Avoid fast math for this diagnostic. The program requires a bounded address space. The small example below uses 1 GiB and limits the two dense matrices to 8 MiB in total.

```sh
g++ -std=c++17 -O2 -DNDEBUG -Wall -Wextra -fopenmp -Isrc research/inverse/prefix.cpp -lopenblas -o prefix
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
(
  set -e
  ulimit -v 1048576
  for dim in 2 3
  do
    ./prefix "$dim" 5 35 thin stock 8 > "stock-$dim.jsonl"
    ./prefix "$dim" 5 35 thin trace 8 > "trace-$dim.jsonl"
    python3 research/inverse/check.py "trace-$dim.jsonl" "stock-$dim.jsonl"
  done
)
```

Arguments are dimension, active width, seed, shape (`regular`, `irregular`, `thin`), observation mode and matrix budget in MiB. The dimension limits of 448 and 100 per axis describe assembly bounds only. Budget sparse work, transient fill, Krylov vectors, dense workspace and trace separately. The assembly uses 9 or 27 doubles per active row for accumulation plus coordinates, masks and output CSR. The matrix wraps the driver's CSR storage.

Each square or cube follows axis permutations from one corner to its opposite. Irregular cases reflect intervals using MT19937 bits, then jitter interior coordinates outside the selected one-rings by up to 0.035 in each axis. Thin cases use exactly those draws and move isolated centers 0.98 along x. The boundary stays fixed and is eliminated. The assembly checks orientation relative to the reference simplex. The mark is incidence on an element with absolute edge determinant below 0.05 times diameter to the spatial dimension. The generator is lattice-based with varying connectivity. It does not cover arbitrary imported meshes. Active nodal row and column IDs coincide here.

## Reading the JSON Lines

The first record describes the mesh and stored row sizes. Each attempt reports pre-reset counts. In trace mode, both counts dual threshold exceedances, ties counts equal magnitudes, and empty counts acceptances without action on the selected side. Amplifying marked rejects count those for which removing the strongest marked term alone would reduce the magnitude of the sum with other terms fixed. This local calculation does not predict refactorization.

Each group contains counts and one sampled candidate with both sides (reservoir seed 827). Keys are attempt, upper indicator (lower on ties), deciles of eligible position and accepted step and predecessor step (all divided by eligible size), candidate and predecessor structural counts, then candidate mark. Use incoming row counts and original row marks on the lower side, columns for upper. The mark totals concern the strongest predecessor. On key or arena exhaustion, stop detailed sampling, mark every contrast unavailable and keep all exact outcome counts. The limit is 32,768 keys and 64 MiB including 64 KiB reserved for metadata and buffered output. The checker recomputes reject-weighted differences of marked fractions within common strata. No support gives null. Sampling only affects examples. Counts use every qualifying event.

The final record reports fill in slots, terminal size and rank, Linux peak RSS in bytes, and wall seconds. Total is setup plus one verified right-GMRES(30) solve, including instrumentation in trace mode, excluding assembly and serialization. The RHS is MT19937 seed 19 with signs from successive low bits. Require a zero flag and finite true relative residual at most 1e−8. The application count includes cycle corrections. Failures can leave partial files. Check exit status before comparing.

The legacy strip has its own assembly-only identity check. Build `grid` as in [holds](../holds/README.md) and run `./grid check-strip 8`. This verifies both the two active masks and P1 equals FD after row scaling by half the sum of adjacent horizontal spacings.

## Original ID transitions on small meshes

Use `ids` in place of `trace` to export every actual decision from one fully committed attempt (at most 4,096 active vertices). The driver checks the accepted sequence against both stored permutations. Serialization is inside setup in this mode. Do not compare these times. With stock records saved separately for the same options, the following is a small example inside the bounded shell above.

```sh
for shape in irregular thin
do
  ./prefix 2 8 35 "$shape" stock 8 > "$shape.stock"
  ./prefix 2 8 35 "$shape" ids 8 > "$shape.ids"
done
python3 research/inverse/transitions.py irregular.ids thin.ids irregular.stock thin.stock
```

The checker requires Python 3.10 or newer. It validates the mesh metadata, attempt totals, fill, terminal statistics, solve and residual against stock, then joins each axis by original active ID. Each two-letter count goes from irregular to thin. A means accepted, D diagonal reject and I inverse reject. The groups come from the thin mesh. Shifted vertices moved along x, incident vertices are other vertices in marked simplices, and clean vertices are the rest. A mismatch means the row and column IDs in a candidate differ in either run. Each axis includes all eligible candidates exactly once. The two axis totals describe the same decisions.

## Opt-in allocation checks

Compile this single translation unit with `-DHIF_PREFIX_ADMISSION` to check memory
before each general FP64 attempt, including AUTO retry and inherited pivoting.
Use Linux with readable procfs and the unified cgroup hierarchy. Set the address
limit externally and keep a separate pressure monitor. The compiled hooks apply
only to this driver. Never mix translation units compiled with different hooks.
The optional preflight calculator `screen.py DIM WIDTH PRIOR_STOCK...` reads a
complete previous stage, with matching `.ledger` files for multilevel inputs.
It does not launch jobs. Recheck each process separately. A successful screen
cannot guarantee later fill or allocations will fit.

Keep stdout as JSON Lines and redirect stderr to a separate file with suffix
`.ledger`. For each phase the arrays list gives the name, number of arrays,
elements per array, element bytes and page-rounded bytes **per array**. Vectors
for preprocessing and Crout are conservative allowances. Slot counts at entry
use the incoming matrix and compiled positive reserve multiplier. The input is
already mapped. Entry accounts for the counterpart and both factors. Later
checks use current virtual size plus outstanding requests. Growth adds the
entire replacement, since the original mapping is still live. The resident
screen treats all mapped pages as potentially resident. A failed check flushes
the verdict and exits 75 immediately. Preserve the incomplete stream.

For each attempt, `counts` precedes any reset. A discard has null commitment.
Only a `commit` record establishes progress, including a possible actual zero.
A refusal before retry has no new counts or commit. A dense refusal can follow
a valid commit. Never fill absent values with zero. On detail exhaustion,
`overflow` identifies the first omitted event. `omitted_total` includes that
event and is process-wide. The trace has no partial groups, and `matched` and
`difference` are both null. Observation times include bookkeeping.

## Bounded fixture checks

Set `EXPECTED_HOST` to the approved hostname. Verify the host before each build.
Use a free, isolated single-thread window and hold the study lock externally
throughout both builds and tests. From the repository root in a fresh output
directory use the following commands. The fixture flag enables synthetic
inputs, full permutation exports, and fault injection for this test only.
Omit it in a measurement build. Set `EXPECTED_HOST` to the approved hostname
before launch. The harness checks and records it before each child process.

```bash
set -eu
: "${EXPECTED_HOST:?set approved hostname}"
export EXPECTED_HOST
test "$(hostname)" = "$EXPECTED_HOST"
out=$(mktemp -d)
src=$PWD/research/inverse
flags=(-std=c++17 -O2 -DNDEBUG -Wall -Wextra -fopenmp -Isrc -DHIF_PREFIX_FIXTURES)
g++ "${flags[@]}" "$src/prefix.cpp" -lopenblas -o "$out/plain"
g++ "${flags[@]}" -DHIF_PREFIX_ADMISSION "$src/prefix.cpp" -lopenblas -o "$out/guarded"
(cd "$out" && python3 -B "$src/fixtures.py" ./plain ./guarded > commands.jsonl)
```

The harness limits each child to 2 GiB and 30 seconds. It uses an 8 by 8
nodal mesh and the 211-row retry block structure from `tests/test_holds.cpp`
without a planned hold. It sets the effective cap exactly equal to demand at a
selected pivot entry, tests size overflow without requesting the allocation,
and forces a dense-pair refusal. Entry markers are emitted only on the path
that proceeds to the counterpart or reserve. Compare guarded completion and
both detail limits with the unguarded stock arithmetic, including every
permutation, accepted and rejected counts, fill, terminal rank, applications
and recomputed residual.

The fixture harness also checks a synthetic 881-row matrix. The first 300
rows form weak-diagonal pairs. A 180-row star with center first creates fill
on retry and the remaining 401 rows are weak isolated diagonals. Standard
reserve and drop settings apply. Each growth row charges the entire replacement
against current virtual size. The old mapping is already included. The separate
`overlap_bytes` field is the payload of both buffers before page rounding.
U and L capacities refer to the value arrays, refreshed on installation.

The Schur check accounts for promoted scratch before numeric reserve. A
separate check precedes both survivor maps even when reset skips Schur.
At dense entry the estimate includes the matrix, backup, QR vectors, workspace
and conservative E and F bounds. Extraction still charges the pending backup
and workspace. The backup is checked again before the move and copy, then the
workspace query retains a 256 MiB minimum. Exact-boundary tests set the
effective cap only at the selected phase and attempt. They keep the hard
limit fixed. The fixture build exports pivot values and solution vectors to
the ledger for comparison with an unguarded build. These checks cover the
listed arrays and allowances, without claiming process-wide allocation tracing.
