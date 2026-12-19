# Schur action diagnostics for a pressure-pinned square

This standalone observer extends the [order replay](../order/README.md).
It supports FP64 general Crout levels with nonempty leading and trailing
blocks, no pivot fallback, original square numbering, pressure zero removed
and every remaining pressure retained through level one. It leaves the
installed headers, decisions and solver unchanged. A failure of a solve,
support check, trace comparison or construction identity invalidates the
dependent diagnostic. Run the small case first.

## Reproduction

Use the order replay compiler, Python and library versions, a fresh output
directory for each arm and the same single-thread, admission and resource
limits. From the source root, with CASE an absolute path to a Stokes export,
BASE an untouched order trace directory ending in .stock.trace or .auto.trace
for the same arm, and ARM either stock or auto, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B research/schur/test_actions.py
python3 -B research/schur/capture.py isolated
g++ -std=c++17 -O2 -DNDEBUG -fopenmp -Iisolated/src -Isrc -Iresearch \
  isolated/research/replay/stock.cpp -lopenblas -o isolated/capture
mkdir trace
(cd trace && ulimit -v 3145728 && ../isolated/capture "$CASE" trace "$ARM" > log 2> audit)
python3 -B research/schur/measure.py "$CASE" "$BASE" trace "$MASKS"
```

Exit 1 from the C++ replay denotes exhaustion. Preserve that run and
check the exit code against the baseline. Stop on other nonzero exits.
MASKS is a preselected NumPy archive. Its field array matches field.u8.
The keys site, band, ordinary and random hold distinct positive logical
pressure vertex numbers per group. For each group g, g_r0, g_r1 and g_r2
are disjoint arrays of original active IDs for the core and two rings,
including both velocity components. Logical vertex i has active index
nu+i-1 with nu the velocity count. Supply the same masks to both arms.

## Meaning of the outputs

All actions use Euclidean coordinates of the original pinned system.
The ordered level has scaled blocks [H F; E C], leading dimension m,
tail dimension t. The trace stores incoming-indexed scales s,t_col and
local gathers p,q. Accumulate the row and column weights independently by
multiplying before each gather, then taking the committed suffix. If
R and T are these diagonal tail weights, evaluate each scaled operator
on T^-1 x and divide its output by R. Position labels remain the two
ordered lists of original IDs.

* Compare the actual S against S* = C - E solve(H,F) on its own input.
  The observer records pre/post construction tails (CSR left, CSC right)
  and S (CSR) as cLEVEL{preL,preU,postL,postU,S}{ptr,ind,val} in the order
  driver's binary format. Check the full sparse product and the subsequent
  sparse input or column-major QR backup. E,F saved for application are
  checked against the scaled input separately.
* With unit triangular L,U and diagonal D, the ideal tails for the
  incomplete solve are M = E U^-1 D^-1 and N = D^-1 L^-1 F.
  The leading contribution to S - S* is E H^-1 F - M D N. If pre-drop
  tails are M+a and N+b, add -a D N, -M D b and -a D b. Repeat this
  three-term expansion about the pre-drop tails for the extra changes.
  The signed sum retains cancellation. The Gram matrix of vectorized
  actions gives every inner product in names order. Diagonal square
  roots alone cannot measure net effects.
* In the common pressure space, compare the condensation of the actual
  first S to -B solve(K,B^T) using separate original pressure gathers.
  To solve the exact remaining velocity problem, insert its RHS on the
  retained velocity rows, put zeros on eliminated rows, solve with K and
  restrict to retained velocity columns. Block elimination gives the
  inverse action of the exact velocity Schur block. Check its velocity
  equation and two-stage pressure result against the direct action.
  This is a consistency check sharing a K factorization. No dense Schur
  inverse is formed.
* At later levels, recompute the reference for the cumulative eliminated
  sets directly from the original matrix. The difference of the local
  reference and this cumulative reference measures inheritance. Its sum
  with the local error gives the total error on this arm's surviving axes.

metrics.json records Frobenius norms over selected columns or probes,
their ratio to the corresponding reference norm, separate ring norms
in field order 0 through 4, and true residual projections at cycle ends.
Level one uses all pressure coordinate columns in each mask and 32
common unnormalized random sign probes for the whole pressure domain.
Deeper levels restrict 32 original-space sign probes to surviving columns
of each core or the entire tail. Zero surviving columns have no estimate.
A random-probe norm is the norm on this panel, so divide by sqrt(32)
for a Frobenius estimate. Neither panel norms nor relative errors bound
inverse amplification.

actions.npz stores first-level row and column IDs, first errors and
common pressure errors and references. Only common actions share the
same output space across arms. repair.npz contains the **opposite**
sign S* - S on the first-level principal pressure blocks ordered by
the corresponding *_ids. This is a local diagnostic. It excludes
off-block interactions and the effect of downstream refactorization.
