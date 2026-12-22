# Affine P2/P1 Stokes and P1 Poisson inputs

These standalone Python 3 scripts use NumPy and SciPy. The commands below
use Python 3.13, NumPy 2.5.5 and SciPy 1.18.1. Use single-thread BLAS.
Keep larger sparse factorizations inside an appropriate memory and time
limit. No library changes or installed components are needed.

From the repository root, use a fresh case directory name.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
src=research/stokes
python3 "$src/test_stokes.py"
python3 "$src/check.py" 12 1 10 100 1000 10000 --element --spectrum
python3 "$src/assemble.py" 12 10000 smooth case
python3 "$src/reference.py" 12 10000 smooth case
```

To compare a [replay](../replay/README.md), append
`--solution off/solution.f64` to the reference command. Repeat identical
generation options. The checker requires the same CSR, load, fields,
geometry, mapping and known solution, when present. Use `--poisson` for
the continuous P1 scalar control, `--pin I` to remove pressure vertex I
(default 0) or `--order S` for a simultaneous permutation with seed S.
The latter permutes an already computed load without redoing its sums.

## Geometry and files

The first two arguments are subdivisions n (a multiple of six, 6 through
150) and denominator d (one of 1, 10, 100, 1000, 10000). Vertex (i,j)
has ID j(n+1)+i. Split each square SW-SE-NE, SW-NE-NW. Move the lattice
vertically by (1-1/d) a(x) max(0,1/3-|y-1/2|), where a interpolates
(0,-1,-1,0,1,1,0) at multiples of 1/6. The integer grid has scale n²d.
Use its exact integer cofactors in element gradient products before FP64
division. Construct P2 midpoints from the moved endpoints.

Files are little-endian headerless arrays except for map.npz. Offsets
and indices start at zero. CSR ptr.i64, col.i32 and val.f64 have sorted
columns and no explicit zeros. rhs.f64 includes the Dirichlet lift.
exact.f64, if present, contains the active reference coefficients.
field.u8 codes 0 through 4 denote x vertex, x edge, y vertex, y edge,
pressure. Code 5 denotes scalar P1.

map.npz stores nodes (vertices then edge midpoints), edges (sorted vertex
pairs in lexicographic order), cells (three vertices then edges 01, 12,
20), fixed (velocity Dirichlet mask), pin and ids. Before elimination,
the two velocity components each span all nodes, followed by pressure on
vertices. P1 uses only vertices. Read ids in this full order to get the
corresponding active row and column or -1 for constraints. Each solver
permutation must be composed with the appropriate axis separately.

Optional external input uses the [SU2 QuickStart](https://su2code.github.io/docs_v7/Quick-Start/)
[mesh_NACA0012_inv.su2](https://github.com/su2code/SU2/blob/master/QuickStart/mesh_NACA0012_inv.su2)
with SHA-256 `9094b51c2628d3bb4c865d774b2308dbb59a213ad19c007cfcd7d57e7aaeebeb`.
Supply the mesh yourself via `--su2 PATH`. Use first argument 0 for the
original triangulation or 1 for a conforming four-way midpoint split of
every triangle, splitting boundary segments too. Both airfoil and farfield
segment arrays are included in the map. Prescribe velocity on both.
For d=1 retain coordinates. For d=10 or 10000, traverse vertices in ID
order and select interior stars that share no triangle. Move each center
in +x by (1-1/d) of the distance to the first incident area zero. Verify
the resulting area ratios. For example use the following commands.

```sh
python3 "$src/check.py" 0 1 --su2 mesh_NACA0012_inv.su2
python3 "$src/assemble.py" 0 1 swirl air --su2 mesh_NACA0012_inv.su2
```

## Operators and checks

Use viscosity one, scalar gradient stiffness on each velocity component,
negative weak divergence B and its transpose, and an empty pressure block.
For affine barycentric shapes the normalized product integral matrix is
(I+11ᵀ)/12. The gradient of a quadratic is affine, so its values at the
three vertices and that same matrix integrate stiffness and divergence.
Assemble B before dividing by the common scale. Use analytic zeros for
vertex/opposite-edge stiffness and off-vertex pressure/vertex coupling.
Discard exact assembled zeros only. Distortion can change the nonzero graph.

- `patch` prescribes (x²,-2xy), pressure x+y-1 up to gauge and forcing
  (-1,1). Eliminate prescribed values in both momentum and continuity.
  The check reports assembled absolute maxima and the maximum row ratio
  |r|/(|A||x|+|b|). The optional element check uses physical FP coordinates,
  midpoint quadrature, local velocity differences and full pressure.
  Each reported pair is the momentum and full continuity maximum.
- `smooth` uses ψ=x²(1-x)²y²(1-y)² and no slip. The force is -Δu+∇p
  for u=(ψ_y,-ψ_x), p=x+y-1. P1 uses -Δψ. A 5 by 5 Gauss rule under
  the Duffy transform integrates the polynomial products.
- `swirl` uses (-y,x), or 1 for Poisson, with homogeneous Dirichlet data.
- `discrete` uses a Rademacher coefficient vector in full order (NumPy
  default_rng, `--seed`, default 19), restricted to free entries and
  shifted to the selected pressure gauge, then multiplied by the system.

The spectrum check applies S=B K⁻¹ Bᵀ with sparse scalar velocity solves.
For pressure mass M and m=M1, adding mmᵀ/(1ᵀm) to S moves the constant
generalized eigenvalue to one and leaves the M-mean-zero space unchanged.
Report three smallest Ritz values, M⁻¹ residual norms against the original S
and normalized mean overlaps. The inf-sup estimate is the square root
of the smallest nonconstant eigenvalue. At most 169 pressures also get
a dense nullity check and an explicit restricted solve. Larger results
are estimates. Unconverged spectra cannot rule out extra near-null modes.

The reference uses SuperLU with COLAMD and two residual corrections.
It reports original and extended accumulation residuals and absolute
residual norms by field. Verify that long double has extra precision on
the target platform. The alternate solve pins the final pressure vertex
(or the first if a nonzero vertex was pinned). Compare relative velocity
gradient and pressure mass errors after mass centering. The omitted
continuity residual is absolute. Known-vector errors measure reference
accuracy. Trial errors use the discrete direct solution. Accuracy and
residual convergence are separate diagnostics.

Run `python3 research/stokes/fields.py case trace/log` on a complete event
trace. Each vector is indexed by field code. The checker subtracts eligible
IDs from incoming IDs separately for each axis to recover static exclusions.
It removes accepted IDs only on committed attempts and reports remaining
IDs by field before the terminal solve. The counts do not identify the
preprocessing algorithm. Read that from a separate INFO log if needed.

### Thin P2 components on the unpinned Phase V square

Run `python research/stokes/test_thin_space.py` for the element, permutation
and least-squares checks. For the paired diagnostic run
`python research/stokes/thin_space.py /data/CL-182/solver` with NumPy and
SciPy. It reads private unpinned smooth exports and saved step-30 iterates
from the Phase V harness at 8e482b9cbf61dff383fb8d0698c92e25f99dce57.
The Python diagnostic runs directly on the integration branch with those
files. It neither builds factors nor runs an intervention.

Each JSON line describes one square. The graph uses negative off-diagonals
on positive-diagonal rows of the original symmetric matrix. Its threshold
is exploratory and depends on scaling. At unity it should find no edges.
On distorted inputs the check requires exact equality with the geometric
constraint edges in both components. Counts of pairs and chains are per
scalar field. For each image space the three fractions are Euclidean norm
ratios of projections of the load, AMD residual and AUTO residual, in that
order. The columns are component indicators mapped by the full operator.
For a fraction f the best relative residual attainable by adding only those
fields to that iterate is sqrt(1-f²). This does not constrain a refactorization
or a new Krylov search. Only a small Gram matrix is densified.
