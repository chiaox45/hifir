# Stock right-GMRES replay

Linux LP64 little-endian, C++17 and OpenBLAS. Run from the repository root
in a fresh directory tree. Use NumPy and SciPy for generation and checking.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -std=c++17 -O2 -DNDEBUG -fopenmp -Isrc research/replay/stock.cpp -lopenblas -o stock
python3 research/stokes/assemble.py 12 1 smooth case
for mode in off trace
do
  mkdir "$mode"
  (cd "$mode" && ulimit -v 3145728 && ../stock ../case "$mode" > log 2> audit)
done
python3 research/replay/check.py case off trace
```

Input is sorted zero-based CSR (ptr.i64, col.i32, val.f64), rhs.f64 and
field.u8 in active order. Use a fresh output directory for each invocation.
Both modes retain allocation checks. Off passes a null trace. Trace records
attempt, position, original row and column, their field codes and decision
(0 accepted, 1 diagonal, 2 inverse). Join by zero-based attempt ordinal.
Attempt columns are level, pivot, retry, incoming, preprocessed, eligible,
accepted, diagonal, inverse and committed. Excluded IDs require set differences
against incoming IDs, separately per axis. Discard retry acceptances.
Terminal columns are QR entry, survivor count and rank. Factor columns are
levels, slots and setup seconds including any event output.

Each zero-start solve uses default factors and right GMRES(30) with two
modified Gram-Schmidt passes, at most 300 steps. Estimate rows give inner
step and projected relative residual. True rows give step, cumulative inverse
calls (including cycle updates) and original relative residual at each
restart or early cycle end. Solve rows give success and seconds. Check
solution.f64 separately for forward accuracy. The checker compares successful
histories, counts and vector bytes and recomputes residuals by field.

Exit 1 indicates the step budget ended above 1e-9. Treat admission refusal
(75), invalid inputs, breakdowns and other process failures separately.
Use a bounded virtual address space, at most 12 GiB. The matrix plus dense
backup limit is 64 MiB through 50176 rows and 512 MiB above that size.
These are ceilings. Forecast from smaller cases before increasing size.
