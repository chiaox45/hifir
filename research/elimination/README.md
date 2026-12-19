# Signed Crout fronts and a fixed-factor diagnostic

This isolated extension of the order probe targets the real general kernel,
32-bit indices, 64-bit offsets, little-endian FP64, and the original-numbered
P2/P1 square with the first pressure pinned. It leaves the installed headers
and solver defaults alone. Use a new working directory for every execution.
The output contains full factor and vector data.

## Replay

Use the order probe build environment (Python 3.13, NumPy 2.5.5, SciPy 1.18.1,
GCC and LP64 OpenBLAS). From the repository root run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B research/elimination/test_patch.py
python3 -B research/elimination/instrument.py isolated
g++ -std=c++17 -O2 -DNDEBUG -fopenmp -Iisolated/src -Isrc -Iresearch \
  isolated/research/replay/stock.cpp -lopenblas -o isolated/front
(cd isolated && ./front --self-test)
```

Follow the replay and order memory limits, including a virtual memory
limit, headroom monitor, dense-pair cap and one thread. Account separately
for output storage, the patch and probes. Use small problems with checked
resource bounds. Keep stdout as `log` and stderr as the allocation audit.
Exit 1 preserves a tolerance miss. Stop on any other nonzero exit.

1. Choose a smooth square export CASE, stock or auto as ORDER, and
   a verified unmodified order trace REF of the same input and order.
   Verify uninstrumented parity first. Run `isolated/front CASE trace ORDER`
   in DIR using absolute paths. Run
   `python3 -B research/elimination/check.py CASE DIR REF ORDER`.
2. Optional diagnostic inputs must be selected **before** the trace.
   Supply four disjoint equally sized one-dimensional integer arrays of
   logical pressure vertex IDs named site, band, ordinary and random in
   MASK.npz. Place the concatenated active IDs (in this order) in
   DIR/sample.i32 as raw int32 before step 1. For N subdivisions, active ID
   equals logical ID plus 2(2N-1)² minus one. Exclude logical zero.
   Use at most 1,024 samples total.
3. For a checked, multilevel trace without a first-level retry, run
   `python3 -B research/elimination/patch.py CASE DIR MASK.npz repair`
   or use `reverse` to flip the sign. Keep the JSON output.
   Run `isolated/front CASE off ORDER` from each of the four emitted
   subdirectories. Do not reuse patches across cases or orderings.
   Verify all l-prefixed factor files against the baseline. Check the
   map identity below on the saved columns before interpreting outcomes.

## Observations

The inherited event records identify the current row and column separately.
Each preceding bounds line gives the accepted prefix length, inverse threshold
and both signed estimates. Diagonal rejects have no estimates. They carry
zero placeholders. Parse attempts including retries. A discarded attempt
does not advance the maps.

Each 24-byte fronts.bin record has four int32 fields followed by one double.
They give zero-based attempt, accepted step within attempt, original active
destination, tag and signed multiplier after diagonal scaling. Tags 0, 1, 2
encode numerical drop, space drop and keep for the L column (row IDs).
Add three for the U row (column IDs). Within each update the order is the
pre-filter workspace order. Kept entries precede any extra Schur-tail
dropping. The checker rebuilds both retained leading triangles and checks
both axes through commits. It requires nonempty leading blocks. This
observer does not cover the specialized symmetric kernel.

The optional sample.i32 list selects unit right-hand sides. action.f64
contains their images in column-major order. residualK is the original
system residual after the update at step K. All vector files use FP64.

## Meaning of the intervention

Gather the original matrix after applying the incoming row and column
scales, using the committed permutations. On this arm alone, solve the
leading block against the selected coupling columns and compare the exact
Schur columns with the actual next input. Undo both scales. D.npy holds
the resulting exact minus computed principal block in mask order. The
reported before and after norms are full output Frobenius norms on the
selected columns of this first Schur, in original units. The principal
block repair is exact by construction. Rows outside it remain unchanged.

Let R select the active pressure coordinates, G denote the fixed
preconditioner action and W = G R. For signed change B = ±D use

    Z = W (I + B Rᵀ W)⁻¹ B
    G' = G - Z Rᵀ G
    (I + W B Rᵀ) G' = G

The small system is solved directly. Check the last identity on common
columns using the measured actions. patch.i32 holds the ordered indices
and Z.f64 stores column-major Z. For invertible G this changes its
represented operator by R B Rᵀ. The test freezes all downstream factors.
It cannot reveal how a rebuilt hierarchy would react. Equal panel sizes
match solve counts for setup and dense dimensions per application.
Realized total work depends on iteration count. This is a diagnostic
oracle with access to accurate sparse solves.

## All output rows of selected columns

If a pressure column repair must include trailing velocity rows, let V be
the entire unscaled reference minus computed panel, lifted to the original
equation coordinates with zeros on eliminated rows. This changes the
represented operator by V Rᵀ. The pressure and velocity output scales
must both be undone. Compute W = G V and use Z = W (I + Rᵀ W)⁻¹.
A panel-only helper supplies W without forming G.

```sh
python3 -B research/elimination/response.py isolated
g++ -std=c++17 -O2 -DNDEBUG -fopenmp -Iisolated/src -Isrc -Iresearch \
  isolated/research/replay/response.cpp -lopenblas -o isolated/response
```

In a clean directory write V as directions.f64 in column-major order, one
to 1,024 columns. Run `isolated/response CASE off ORDER` using absolute
paths and the same resource limits. Compare the l-prefixed arrays with
the baseline and use responses.f64 as W. Supply the new Z.f64 and the
same patch.i32 and sample.i32 format to the original front driver in
off mode. Check (I + W Rᵀ) G′ = G on common probes. Report panel norms
as well as rank. This is a column change with no symmetry constraint.
