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

## Paired panel

The following commands use the same environment, limits and isolated build as
above, plus GNU time. Launch from a fresh directory under the research runner
with one CPU, serialized with other references. Set R to the absolute source
root and P to the isolated probe. Keep the original outputs for audit.

```sh
mkdir dev held
python3 -B "$R/research/modes/panel.py" dev "$P" dev
python3 -B "$R/research/modes/bands.py" dev held/bands.json
sha256sum held/bands.json
```

Record the bands and their digest before exposure. For a reproduction pass
the recorded local digest as SHA. The script checks it before assembly.

```sh
python3 -B "$R/research/modes/panel.py" held "$P" held "$SHA"
python3 -B "$R/research/modes/rescore.py" held/32-scalar
```

The panel uses the original smooth Stokes load and unit scalar volume load.
An alternate mesh remaps x by adding 0.2 sin(2πx)/(2π) before midpoint
construction. The scalar-only comparison builds uniform triangles without
the multiple-of-six restriction of the tent warp. Modes and actions are in
original active coordinates. The pressure oracle uses sparse B Bᵀ on the
Euclidean quotient, then mass centers for scoring. The velocity oracle
applies the inverse of the restricted squared velocity stiffness via a
sparse saddle solve and verifies projected eigen-residuals. No pressure
Schur complement is assembled. Compare only if the cluster boundary,
field count and image ranks agree. Check the recorded residuals.

Read meta.json for reference, spectra, image angles and discovery cost,
stock.json and auto.json for order, timings, action decompositions and
true histories. Factor and scale digests hash sorted basenames and their
contents. For raw actions the columns in case/images.f64 follow the order
in data.npz, followed by the normalized load. The diagnostic replay
keeps a single HIF instance for stock B, smooth R, sham S and algebraic C.
The five rows of arms.f64 are the smooth image, algebraic image, sham
direction and the two inverse images respectively. Each arm's time record
contains the pass flag, seconds per apply averaged over 100 calls and one
solve time in seconds without diagnostic checkpoint writes. Arm setup is
separate and excludes discovery. Raw time files give process peak KiB.
The independent calculation in rescore.py is an author self-check.
