# Stock factor and pressure proxy replay

This is an observer for real double, general Crout without retries or pivoting.
The generated driver returns immediately after the factor audit. It never
applies the preconditioner. No production source or default is changed.
Use the single-thread Linux environment in [the parent README](../README.md)
with assertions enabled in Python. Allow 12 GiB address space and at least
15 GiB free disk. Run in a fresh scratch tree. Start in the repository, with
the two unmerged revisions available and PHASE_V pointing to the verified
read-only solver archive including analysis/RESULTS and analysis/final.
Use a durable CPU runner and serialize the commands with other large references.

```sh
set -eu
out=$(mktemp -d)
git archive 8e482b9cbf61dff383fb8d0698c92e25f99dce57 src research | tar -xC "$out"
git archive a432aeca5b07e835f837d6c073d3cc5a313b24ee research/schur | tar -xC "$out"
git archive HEAD research/modes/trace | tar -xC "$out"
ln -s "$(realpath "$PHASE_V")" "$out/phase-v"
cd "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
ulimit -v 12582912
t=research/modes/trace
python3 -B "$t/observe.py" isolated
g++ -std=c++17 -O2 -DNDEBUG -fopenmp -Iisolated/src -Isrc -Iresearch isolated/research/replay/stock.cpp -lopenblas -o isolated/probe
(cd isolated && ./probe --self-test)
python3 -B "$t/reuse.py"
python3 -B "$t/locator.py" 72 150
python3 -B "$t/corroborate.py"
for n in 72 150; do
    python3 -B "$t/factors.py" "$n" "n$n"
    python3 -B "$t/validate.py" "$n"
done
python3 -B "$t/decisions.py" 72 150
```

* Start with PR #14 and keep its order overlay. Import only
  `research/schur` from [PR #12](https://github.com/chiaox45/hifir/pull/12)
  at `a432aec` for Schur capture.
* reuse.py regenerates unpinned B inputs and evaluates archived cycle
  endpoints against the existing discrete references. locator.py forms
  restricted pressure actions by velocity solves, retaining the selected
  columns and adjacent control columns only. corroborate.py checks selected
  actions by a different LU ordering and a separate pair assembly.
* Each traceJslots file has 24-byte little-endian records of four int32s
  and one float64. These give the accepted pivot ordinal, incoming level
  destination ID, side (0 lower, 1 upper), stage (0 dropped by threshold,
  1 dropped by capacity, 2 retained) and signed scaled entry before filtering.
  J starts at one. Indices start at zero. Remap destinations with lJip or
  lJiq. Pre/post tail blocks record a subsequent filter. Count explicit
  zeros separately. traceJdiag uses two int32s and two float64s for pivot,
  initial eligible position and diagonal before and after the update.
  Map the latter position through aJrp and aJrq on the respective axes.
  It can include unchanged values. Previously deferred slots live outside
  the set of future eligible positions.
* validate.py reconstructs stored factors, diagonal updates and the sparse
  Schur construction, then checks the next input or existing terminal backup.
  decisions.py uses the stock level parameters to recheck diagonal rejection,
  thresholding and capacity including the largest-magnitude rule up to ties.
  Growth decisions use the logged estimates. Diagonal rejects carry zero
  placeholders in those fields. These tests check a realized history. They
  cannot certify a different path after a basis, pivot or threshold change.
