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
