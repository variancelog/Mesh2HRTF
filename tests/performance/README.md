# NumCalc performance regression checks

These tests build the current solver and the pinned Mesh2HRTF v1.3.0 reference
(`e45d0436a6fbeca3db13828cbae23ca109225be3`) with the same compiler. They use
generated data and require Python 3, NumPy, GNU Make, and GCC with OpenMP.

From the repository root:

```sh
python3 tests/performance/check.py --work-dir /tmp/mesh2hrtf-perf-check
```

The work directory must not already exist. The script exports only the small
NumCalc source directory from Git; it does not clone another repository or
download head meshes. Build output, solver logs, and `report.json` stay in that
directory. `--reference-source /path/to/v1.3.0/NumCalc/src` can supply the exact
reference sources on a machine without the Git checkout. `--cxx g++` selects the
compiler. Both versions must use the same compiler and floating-point flags.

Coverage:

- 48 ILU inputs: sizes 7, 31, 97, and 257; TBEM, SLFMM, and direct MLFMM;
  scanning degrees 0–3; unsorted sparse rows and duplicate columns. Compare every
  L/U index, factor, and preconditioner result at 17 significant digits.
- Pulsating sphere (512 triangles): rigid boundary and complex admittance with
  both signs of the imaginary part; TBEM, SLFMM, and direct MLFMM; evaluation
  radii 0.12 m and 1.5 m around a 0.1 m sphere; one and eight threads.
- Byte-for-byte comparison of `pEvalGrid`, `pBoundary`, and `vBoundary` against
  the reference. Velocity-enabled builds also compare `vEvalGrid`. Default
  pressure-only builds must omit that file in fresh output directories.
- The direct MLFMM near-evaluation cases must exercise the near integration
  path. OpenMP diagnostics must report the requested team size for FMM cases.
- 24 additional comparisons cover mixed triangle/quadrilateral meshes,
  reflected clusters, adaptive expansion on/off, and a 1/4/1 kHz sequence in
  the same process. All cases also compare iteration counts and residuals.

For bounded Linux timings, `benchmark.py` accepts a solver executable, an
input-only project template, a reference `be.out/be.1` directory, and a fresh
work directory. The template contains `NumCalc/source_1/NC.inp`; shared geometry
may be symlinked. It supports `--processes`, `--threads`, and `--copies`, assigns
disjoint CPU sets, checks field hashes and convergence, and writes `report.json`.
Set `--expected-rss-gib` to reserve memory per process; the default total memory
ceiling is 112 GiB. A `STOP` file in the work directory terminates only that
benchmark's child processes. `--pause-control` can point to a campaign JSON file
whose `allow_fullband` must remain false. The helper requires `psutil` and
Linux `taskset`; it never changes the production campaign state.

These are correctness checks, not speed benchmarks. They do not establish
convergence of a particular head mesh or guarantee identical output across
different compilers, CPUs, or floating-point options.

`--malloc-arenas N` optionally sets `MALLOC_ARENA_MAX` only in each solver child.
It preserves the parent environment and defaults to no override. This is a
glibc-specific experiment option; report it separately from the thread count.
Run the lightweight resource/environment guard tests with:

```sh
python3 -m unittest discover -s tests/performance -p test_benchmark.py
```

### Multilevel columns

Run the following check from the repository root, with an unused subdirectory
on a volume with space for temporary builds and synthetic inputs.

```sh
python3 -B tests/performance/check_multilevel.py --work-dir "$TMPDIR/columns" --cxx g++
```

The direct multilevel path stores T columns once per cluster and S column
bases once per row. Matrix values and row pointers still follow CSR order.
Use a clean build with `OPTIM="-O2 -ffp-contract=off -DNUMCALC_COMPACT_TS=0"`
to reproduce expanded columns. The test builds both modes, verifies column
lookup on irregular and empty rows, and requires at least two populated levels
on three synthetic problems. It compares convergence, pressure, velocity and
the in-process storage estimator, with and without adaptive expansion.

Regression builds explicitly disable contraction for both the upstream and
candidate compilations. On arm64 with GCC 15 the unchanged versions could
otherwise produce different last digits in CGS residuals. This option affects
the test build only. The production Makefile still accepts user OPTIM flags.

The sparse direct and single-level FMM coefficient offsets use signed
64-bit entries. Direction-vector indices, DOFs, dense systems, auxiliary
matrix dimensions and the selected ILU pattern remain bounded by signed
32-bit dimensions. Count products are checked before array sizing. The
estimator reports integer storage in 32-bit units, including both words
of each row pointer. Existing log consumers can still multiply that count
by four. It estimates matrix storage, not the full solver RSS.

`check_multilevel.py` also runs a no-allocation arithmetic probe for
the signed 32-bit boundary, invalid vector dimensions, large CSR offsets
and byte overflow. Rebuild every translation unit after changing the
row-pointer ABI. The ILU probe builds independent reference and candidate
executables with their own headers and globals.

The direct multilevel traversal stores near lists and generates the D
interaction rows from the children of near parents, in ascending column
order. It does not materialize a dense cluster-pair mask or retain the
complementary lists of all far clusters. Single-level FMM still uses its
original far lists. The same row generator drives the RAM estimate and D
assembly. The cluster probe checks it against 80 dense synthetic graphs
including empty interaction rows and noncontiguous children.

The multilevel check also builds the original 32-bit CSR solver from
`05ea287`. In a shallow checkout, pass its original source directory
using `--reference-source`. Test hooks run in the temporary copies of all
three builds. They compare the full-precision complex vectors produced at
every CGS step and check the explicit residual against the RHS before the
final right preconditioner solve. The report contains vector sizes, digests
and residuals. These instrumented builds perform an extra matrix product and
write per-row data, so use a separate, uninstrumented build for timing.

### Directional translation columns

Direct multilevel D now uses the sorted source-cluster lists that coefficient
assembly already owns. A row has one fixed direction. Its source vector
column is the source cluster number times the level direction count, plus
that direction. The matrix keeps every complex coefficient and its CSR row
offsets. The coarsest transposed multiply and single-level FMM keep their
existing access patterns.

`NUMCALC_COMPACT_D` defaults to the value of `NUMCALC_COMPACT_TS`. Set it
explicitly to zero or one to test the two choices independently. The
multilevel check exercises all four combinations and requires the reduction
in integer storage to equal exactly one 32-bit column per D coefficient.
The translation probe exercises noncontiguous neighbours, empty rows,
reflected source indices, offsets above INT_MAX and invalid counts.
A clean rebuild is required after changing preprocessor options.

### Paired matrix-vector rows

The opt-in flag `NUMCALC_PAIR_ROWS` controls independent two-row products on
the compact direct multilevel path. Use 0 to disable pairing (default), 1 to
pair S, 2 to pair T, or 3 to pair both. T reuses the gathered vector entry
only within a cluster. Each S row reads its own contiguous angular segment
and starts from the existing output. Unpaired rows use the original loop.
No pair crosses an OpenMP work partition. These operations need no additional
matrix-sized buffers.

Use the same compiler flags with `-ffp-contract=off` on both sides to check
bitwise equivalence. Contraction can otherwise affect the last digits on
platforms with FMA. The multilevel test runs all pairing combinations in
serial and parallel, checks intermediate vectors and residuals against the
unmodified baseline, and probes empty rows and group boundaries.

### Row-oriented incomplete LU

`NUMCALC_ROW_ILU=1` selects an experimental numeric factorization on the
original sorted, thresholded pattern. Each row visits its lower pivots in
ascending order. For a given output entry, this subtracts exactly the same
products in the same order as the column-based implementation. Entries
outside the selected pattern receive no updates. Strict U temporarily uses
row order, then an in-place permutation restores the existing column layout
before either triangular solve. The permutation reuses discarded symbolic
indices. The RAM estimate includes an additional integer map and a bound of
one complex row for work space.

The default remains 0. To compare the candidate with the upstream factors,
solutions and fields, run the main regression with `--row-ilu`, optionally
adding `--pair-rows 3`. The multilevel suite also checks the combination,
and `row_ilu_probe.cpp` verifies 224 small cases against an independent
masked dense Crout loop, including triangular, disconnected, banded and
nonsymmetric patterns and duplicate input indices. All bitwise comparisons
use a common compiler and disable floating-point contraction.

### Physical guesses for right-preconditioned solvers

`NC_FrequencySeed.h` provides opt-in building blocks for a caller that owns
a sequence of compatible physical solutions. It makes no file or network
requests, and the NumCalc executable does not enable extrapolation by default.
The caller must verify geometry, unknown ordering, source and boundary setup
and keep all products at the target frequency.

For one to three equally spaced lower frequencies, combine the solutions
in descending frequency order using `weight`. Evaluate the new operator
without applying the right preconditioner to that physical guess. The
`residual` helper computes the initial scaled and original residuals with
the unchanged RHS denominators. If either norm worsens or becomes nonfinite,
it restores the cold residual. For an accepted guess, solve for a correction,
apply the current right preconditioner to the correction only, and add the
physical guess before the explicit final residual check. The frequency
probe checks these steps with nontrivial scaling and a complex system.

### Shared near-field column patterns

Build with `NUMCALC_COMPACT_N=1` to keep one list of near column IDs per
original target cluster for direct multilevel FMM. Each coefficient row
retains its original 64-bit CSR offset, plus a separate 64-bit start in
the column table. The integer storage change is the number of shared IDs
plus twice the number of rows minus the original near entry count, in
32-bit units. The default is 0. Single-level FMM uses full CSR in either
build. Use clean builds whenever changing flags.

The builder follows the explicit owner for each row. Equal lengths or
adjacent rows do not imply equal column lists. Assembly, matrix-vector
products, symbolic selection and both numeric ILU implementations use the
same column lookup. The independent probe checks nonconsecutive rows,
distinct patterns of equal length, empty rows, multiple degrees of freedom,
large coefficient offsets and malformed input. The multilevel suite checks
the reported storage change, full-precision products and repeated solves
with both ILU implementations. Add `--compact-near` to `check.py` to test
the option with the main regression suite.

### Physical Arnoldi columns

`NC_RightBasis.h` is an optional helper for a right-preconditioned Arnoldi
driver. It stores the exact preconditioned direction used by each operator
product and accumulates the physical update directly. A restart discards the
old columns. A restart length of m and n equations require space for up to
n·m additional complex values. The main CGS driver is unchanged.

The `right_basis` probe checks complex updates, nonzero starting iterates,
disjoint output ranges, rejected columns, restart and size overflow. A
two-dimensional example checks cancellation when a poorly conditioned
linear transformation is applied after combining the basis vectors.
