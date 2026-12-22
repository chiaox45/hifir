# Coordinate controls on the distorted square

Run from a fresh scratch tree on the Linux environment specified in
[the parent](../README.md). Python assertions, extended long double,
LP64 OpenBLAS and one thread are required. This research overlay does
not edit installed headers. Use a durable CPU runner with large
references and jobs serialized, 12 GiB address space per process,
900 CPU seconds per process, and ample archive space for slot traces.
The input assets are access controlled. Never upload them to this repo.

## Prepare

From the repository, set PHASE_V to the verified full-pressure solver
archive and FREEZE to the verified signed controls directory. The base
is PR #14. Use `research/schur` from
[PR #12](https://github.com/chiaox45/hifir/pull/12) at `a432aec` for
Schur capture and only the graph selector module from #16.

```sh
set -eu
out=$(mktemp -d)
git archive 8e482b9cbf61dff383fb8d0698c92e25f99dce57 src research | tar -xC "$out"
git archive a432aeca5b07e835f837d6c073d3cc5a313b24ee research/schur | tar -xC "$out"
git show 2965faa7a6f7899440c998a4b16f9bd3ec396c4f:research/stokes/thin_space.py > "$out/thin_space.py"
git show HEAD:research/modes/trace/observe.py > "$out/observe.py"
git archive HEAD:research/modes/basis | tar -xC "$out"
ln -s "$(realpath "$PHASE_V")" "$out/phase-v"
ln -s "$(realpath "$FREEZE")" "$out/fixed"
cd "$out"
unset TARGET CALIBRATE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
ulimit -v 12582912
ulimit -t 900
(cd fixed && sha256sum -c SHA256SUMS && sha256sum -c inputs.sha256)
python3 -B test_basis.py
bash build probe1
python3 -B basis.py 150-10000-A
bash execute 150-10000-A:B:stock:cal 150-10000-A:B:stock:calid
python3 -B calibration.py
sha256sum basis.py driver.py observe.py build calibration.py calibration.json execute dispatch fixed/SHA256SUMS thin_space.py probe1/probe > before.sha256
```

The generated driver keeps the original-coordinate GMRES(30) loop.
It captures the [signed factor records](../trace/README.md) before
applying the fixed inverse to the loads and signed action panel. The
two calibration passes each run the first cycle for B and its two
coordinate conjugations. The second also applies the identity order
plan. Keep the numerical resolution flags when interpreting outcomes.

## Panel and diagnostics

After calibration, run these in sequence, each heavy command under
the runner limits. Keep all exit logs, including failed attempts.

```sh
for p in 150-10000-A 150-10000-K 72-{10000,1000,1}-{A,K} 150-{1000,1}-{A,K}; do
  if test "$p" != 150-10000-A; then python3 -B basis.py "$p"; fi
  bash dispatch "$p"
done
python3 -B order.py
bash probes
mkdir scores
for p in {72,150}-{1,1000,10000}-{A,K}; do python3 -B score.py "$p"; done
python3 -B replay.py .
for w in {72,150}-10000-{A,K}/*-nat 150-10000-A/B-stock-cal; do
  python3 -B events.py "$w"
  python3 -B loss.py "$w"
done
```

A denotes the full unpinned saddle system and K the scalar restriction.
The driver factors once per arm and ordering, with three consecutive
zero-start solves on identical operators. Literal file names beginning
B, R or S followed by 0, 1 or 2 and a dash encode the load and step
of saved iterates. The twelve .g files per arm are inverse actions,
in original coordinates. The probes command computes missing B actions
on newly checked stock factors without repeating the archived solves.
The conditional common order is a separate diagnostic only. Its plan
retains each arm's matched pair set and ordered static tail or stops.
Do not replace a natural outcome by a common-order one.

The score script checks B factor digests, reconstructs true checkpoints
and fields, and retains the exact steps for comparing projected output.
The paired table uses blank values for nonshared steps. The replay
script independently rescores the primary using sparse CSR arrays,
frozen signs, raw actions, physical iterates and stored factor dimensions.

For saved severe captures, events.py locates the earliest signed
nonzero filtered coefficients with direct support on the right,
plus candidate and diagonal records. Tail pivot order is reported
within the tail stage. loss.py saves scaled coordinate maps, signed
local Schur discrepancies including cross terms and the reduced-load
discrepancy. The matched no-drop reference compares a sparse leading
solve with one further residual correction on that same split.
The denominator sums the norms of the retained C action and the two
elimination products. A zero surviving vector has no detectable
restricted action. Neither script restores a dropped entry or
identifies a single-entry cause.
