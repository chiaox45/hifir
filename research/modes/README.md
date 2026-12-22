# Small fixed-factor mode controls

These research-only scripts extend the [order replay](../order/README.md)
and [full-pressure assembly](../stokes/README.md). Use the latter with the
unpinned changes from PR #14 at 8e482b9. Run on Linux with little-endian
FP64, 32-bit indices, 64-bit offsets, LP64 OpenBLAS and extended long double.
The test uses Python 3.13, NumPy 2.5.5 and SciPy 1.18.1. From the repo root,
use fresh output directories.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
ulimit -v 3145728
python3 -B research/modes/instrument.py isolated-modes
g++ -std=c++17 -O2 -DNDEBUG -fopenmp -Iisolated-modes/src -Isrc -Iresearch \
  isolated-modes/research/replay/stock.cpp -lopenblas -o isolated-modes/probe
(cd isolated-modes && ./probe --self-test)
python3 -B research/modes/test_modes.py isolated-modes/probe calibration
```

The test uses sparse direct references on six meshes. It also compares
the quotient oracle with a dense SVD of the original small matrices at
N=6 only. Its HIF scaling test uses a seeded 512-row synthetic sparse
matrix. The first update is checked independently by projecting the load
onto AGb. This fixture measures implementation accuracy only.

## Contracts

* `control.matched` returns the original operators, scalar P2 stiffness
  and consistent mass after wall elimination, unpinned P2/P1 system,
  smooth load and field tags. Both velocity restrictions must equal K.
  The optional nonuniform mesh alternates widths 5h/4 and 3h/4 at fixed
  height h. The maximum sum of squared edge lengths divided by eight
  times area is 25/24 independently of refinement.
* `spaces.smallest` uses a sparse inverse on the Euclidean quotient for
  symmetric operators. Its eigenvectors are right singular vectors with
  singular values equal to the absolute eigenvalues. Request extra modes
  to check the cluster boundary. Inspect eigen-residuals and charge
  factorization and extraction to discovery. This is a small-grid oracle.
* `spaces.images` takes active fields by column and returns a Euclidean
  orthonormal basis of their residual images plus singular values. Test
  null vectors separately. Match field count and image rank before
  comparing image angles. Pressure field errors use the consistent mass
  mean, a separate operation from orthogonalization in residual space.
* `control.export` writes the original matrix, common load and field tags
  in replay format, plus a row per probe in images.f64. Run
  `probe CASE trace stock` or `probe CASE trace auto` from a fresh
  directory under the replay resource limits. The existing order trace
  gives actual preprocessing per attempt. Exit 1 preserves a solve miss.
  The probe applies the same G after the baseline solve, saving gJ.f64
  and agJ.f64 for zero-based row J. Times following `apply` are seconds.
* A history marker requests separate diagnostic solves with cG for
  c=1, 2, 1.3. Each saves the full iterate after every inner step by an
  extra application, leaving the Arnoldi recurrence and cycle stopping
  criterion unchanged. Use `control.history` for true residual and field
  errors. It checks unscaled cycle endpoints and final solution against
  the baseline. Read baseline counts before the first replay marker.
  The baseline solve time includes checkpoint writes. Use an unmodified
  replay for timing comparisons. Diagnostic work and storage grow with
  steps and problem size, so keep this option to small controls.
