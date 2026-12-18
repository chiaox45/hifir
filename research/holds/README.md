# Matched-pair holds in general FP64 HIF

Pass a per-call trace to opt in. The fourth argument defaults to null. The usual call performs no mask work or checks. Only the general kernel with no prescribed leading block and an actual double QRCP backend accepts this trace.

```cpp
hif::HoldTrace trace;
trace.rows = {3, 7};
trace.cols = {5, 9};
hif::DefaultHIF M;
M.factorize(A, hif::DEFAULT_PARAMS, 0, &trace);
```

Each position names a paired equation and unknown in **zero-based active input coordinates**. Supply two unique lists of equal length. Establish the pairing at assembly, including constraint expansion where applicable. The driver handles eliminated Dirichlet nodes only. Set `trace.first_only = true` to release both lists after the first committed level.

After scaling, matching and ordering, stably move every eligible pair with either member reserved to the tail. Never promote a previously excluded pair. This can withhold more positions than requested when matching separates partners. Both Crout kernels restrict pivots to the remaining prefix. They keep trailing couplings. An AUTO retry reuses the incoming IDs. On commitment, independently compose both final permutations with the incoming maps and discard the eliminated prefix. An attempt reset to zero eliminations uses the identity. Check the surviving sets again after handing the dense matrix to QRCP and before column pivoting. The driver also walks the stored permutations backwards after timing.

The trace retains the most recent call. A successful all-incomplete factorization with an empty or released mask can have no QR input. The default 64 MiB `dense_bytes` limit covers the two square FP64 matrices, checked before sparse-to-dense conversion. It excludes LAPACK work and sparse storage. The runner also limits virtual memory. Like other validation errors a rejected budget triggers `hif_error`. Discard partial factors after any error.

## Linux replay

Use a free logical CPU in place of 6 if needed. From the repository root, with GCC, OpenBLAS and Python 3 available, run

```sh
g++ -std=c++17 -O3 -DNDEBUG -Wall -Wextra -fopenmp -Isrc research/holds/grid.cpp -lopenblas -o grid
taskset -c 6 python3 research/holds/run.py run ./grid > rows.jsonl
python3 research/holds/run.py summary rows.jsonl > paired.csv
```

The suite uses one thread, separate processes, five shuffled blocks per grid, uniform and degree-stratified draws without replacement, and one fixed Rademacher vector from MT19937 seed 19. The assembly tables are common inputs. For each arm, timing starts before feature selection and mapping to active indices and ends after recomputing the true residual. Stock uses identical instrumentation with empty requests. The random comparators include selection of the target size and sampling. The solver is the example fixed right GMRES with restart 30, internal tolerance 1e-9 and limit 300. Require a zero flag and true relative residual at most 1e-8. The example reports its own iteration counter. Calls include cycle corrections.

The square has unit spacing with d subdivisions on each axis. The strip moves column d/2+1 left by 0.98. The uniform corner removes the upper right quadrant. P1 uses triangle stiffness from rotated edge vectors divided by the doubled area for each gradient, integrated over the triangle. Mark the incident cells of a horizontal edge shorter than 0.1 or of the reentrant vertex. FD uses the nonuniform three-point second derivative along x and standard second difference along y. Mark centers adjacent to a short edge or one axial step from the corner. Patch additionally includes the active axial stencil footprint. The geometry-only relabel control independently shuffles both assembly tables, forces asymmetric preprocessing, and checks the operator and mapped sets. Deep is a separate control at d=96 with dense_thres=1 and c_d=0. No other cutoff changes.

## Reading a record

* Times are wall seconds. Factor includes retries, Schur and QRCP. QR times the factorization after dense handoff. Schur times only the kernel. Solve includes all applications and final residual verification. Total includes marking. RSS is process peak in bytes through verification.
* Fill is HIF nnz including dense slots. Divide by input nnz for a ratio. Terminal density is terminal_nnz divided by s squared for nonzero s. Rank is the computed QRCP rank. Levels includes the dense solve when present.
* Attempts include discarded work. Pre is the eligible count after preprocessing, before holds. Pre minus eligible counts additional matched pairs withheld. Divide diagonal and inverse by eligible when positive. Accepted is before reset. Retry implies zero commitment. Divide committed by incoming n for progress. Sum seconds over retry rows for discarded time.
* Summary ratios divide geometry by each named arm within a block. Wins and losses count ratios at most 0.9 and at least 1.1. Inspect successes before using ratios. Reuse projects seven additional solves with the same measured cost.
