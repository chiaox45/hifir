# Bounded terminal QR experiments

From the repository root on Linux with OpenBLAS, build and run a small case.

```sh
g++ -std=c++17 -O3 -DNDEBUG -Wall -Wextra -fopenmp -Isrc research/terminal/terminal.cpp -lopenblas -o terminal
(ulimit -c 0 && ulimit -v 1048576 && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./terminal 2 32 base 2 64)
```

Arguments are dimension, interior width, mode, RHS count (1–8) and MiB for the two dense matrices (1–512). The separate address limit must be at most 12 GiB. Use an external timeout and admit workloads only after checking live headroom and measured sparse fill and peak memory on smaller cases. Budget for CSR construction and copy, factorization, 30 FP64 basis vectors plus scratch, and LAPACK workspace in addition to the dense cap. The caps alone cannot guarantee sufficient RAM.

Include `stencil.hpp` to call `research::stencil(dim,width)` for the same sorted CSR regular control. Interior widths are 4–448 in 2D and 4–100 in 3D. Zero-based ID x + width*y (+ width²*z) uses interior coordinates starting at zero. The unit lattice Laplacian has diagonal 2*dim, face neighbors −1, and eliminated homogeneous Dirichlet boundaries. For n = width^dim the exact slot count is n + 2*dim*(width−1)*width^(dim−1).

| Mode | dense_thres | c_d |
| --- | ---: | ---: |
| base | default | default |
| threshold | 1 | default |
| scale | default | 0 |
| mid | 512 | 0 |
| deep | 1 | 0 |
| adaptive | logs default | logs default |

Adaptive replaces the size test only. For remaining dimension s, remaining fraction f and mean stored Schur row length d, switch when s²(1−f³) ≤ 16d² and both dense arrays fit. This heuristic compares avoided cubic work with one sparse pass assuming unchanged progress. Both paths preserve mandatory stops and independent fill. A mandatory dense conversion above budget fails before allocation.

Each JSON line describes an attempt or a verified RHS. Retry rows have no dispatch. Size and fill predicates can overlap. The fill limit applies to ceil(rho*s²), independent of stored Schur slots. A zero-size stop needs no actual QR. Attempt seconds include Schur and any QR factor time. LDU seconds are nested in apply within solve. Total sums setup and all solves through that row including residual checks, excluding assembly, signed load generation (MT19937 seed 19) and printing. RSS is process high water in bytes. Use actual calls including cycle corrections. Keep the example solver flag even when stagnation breaks before its iteration increment. A failed solve exits nonzero after emitting its record. Check process status and expected RHS count before using any timing.
