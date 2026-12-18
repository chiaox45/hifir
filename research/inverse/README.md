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

Each group contains counts and one sampled candidate with both sides (reservoir seed 827). Keys are attempt, upper indicator (lower on ties), deciles of eligible position and accepted step and predecessor step (all divided by eligible size), candidate and predecessor structural counts, then candidate mark. Use incoming row counts and original row marks on the lower side, columns for upper. The mark totals concern the strongest predecessor. Abort at more than 32,768 keys. The checker recomputes reject-weighted differences of marked fractions within common strata. No support gives null. Sampling only affects examples. Counts use every qualifying event.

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
