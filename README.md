# The golden ratio and the spacings of multiples modulo p: computational artifact

Code and data for the paper

> Prashant Chaudhary and Kapil Khandelwal, *The golden ratio and the spacings of
> multiples modulo p*, arXiv:2611.40197 [math.NT], 2026. https://arxiv.org/abs/2611.40197

## Identifiers

- Cite this version (1.0.0): https://doi.org/10.5281/zenodo.23194312
- All versions: https://doi.org/10.5281/zenodo.23194311
- Preprint: arXiv:2611.40197, https://doi.org/10.48550/arXiv.2611.40197
- Published version: not yet accepted
- Repository: https://github.com/methodtrace/2026-spacings-of-multiples, tag `v1.0.0`

The repository recomputes every computational statement made or relied on in the paper: the
worked examples and stated numbers, finite checks of the identities and inequalities on explicit
ranges, and the three computer-assisted proofs. Every check uses exact integer or rational
arithmetic; logarithms, square roots and the golden-ratio constant enter only through rational
interval bounds, so a passing inequality check is a proof for the cases it covers.

## Requirements and running

Python 3.9 or later, standard library only. Nothing to install.

```sh
sh run_all.sh            # default bounds: about 60 seconds on two cores
sh run_all.sh --quick    # small bounds: about 12 seconds
```

`run_all.sh` deletes and rewrites `outputs/`, runs every check and certificate verifier, writes
`outputs/MANIFEST.sha256` (SHA-256 of every output file, sorted by path) and compares it with
`expected/MANIFEST.sha256` (or `expected/MANIFEST-quick.sha256` with `--quick`). It exits with
status 0 only if every check passes and the manifest matches; a missing expected manifest counts
as a failure. Each script can also be run alone,
for example `python3 checks/check_golden.py --quick`; each writes one JSON summary to `outputs/`
and exits with a nonzero status on any failure.

The checks and the three certificate chains run in parallel, one process each. Observed runtimes:
see `COMPUTATIONS.md`. The outputs are identical under Python 3.11, 3.12, 3.13 and 3.15, and the quick suite's under 3.9; a continuous-integration workflow (`.github/workflows/quick.yml`) runs the
quick suite on Linux and macOS and compares it with `expected/MANIFEST-quick.sha256`.

## Running on a particular machine

`harness/` holds the scripts that run the suite on a given machine and keep a record of the run
(`harness/run_local.sh` on any machine, `harness/cluster_job.sh` for a Grid Engine cluster). The
harness never changes the code, the data or the outputs; see `harness/README.md`.

## Determinism

Every output is byte-for-byte reproducible: integer and exact rational arithmetic only; JSON
with sorted keys, fixed separators and a trailing newline; no timestamps, timings, paths, host
names or floating point numbers; no randomness (sampled rows and pairs are chosen by fixed
arithmetic rules). Running the suite twice, from different directories or with different
Python versions, produces identical bytes; the committed manifests in `expected/` record them.

## Layout

```
README.md            this file
COMPUTATIONS.md      table: each computational statement, range, script and output file
LICENSE              Apache-2.0 (code)
LICENSE-DATA         CC BY 4.0 (outputs and certificate data)
NOTICE               copyright and license summary
CITATION.cff
run_all.sh           runs everything, writes and compares the manifest
src/semigroup_mass/  the package
  engines/
    gap_oracle.py      independent gap computation, used as an oracle for the mass
  exact.py           rational interval bounds for log, sqrt and C_g; polynomials
  semigroup.py       Apery sets, membership, conductor, gaps, mass by the definition
  twogen.py          phi, Phi, insertion numbers, blocks, Euclid chain and quadratic form
  action.py          the subtractive Euclidean path and the action formula
  report.py          deterministic JSON reports
checks/              one script per topic (see below)
certificates/        the three computer-assisted proofs and their verifiers
tools/write_manifest.py
harness/             scripts that run the suite on a particular machine and record the run
expected/            committed manifests of the default and quick runs
outputs/             written by the run (JSON summaries, the p = 221688 table, the manifest)
```

## Checks, by topic

Results are named by short descriptive names with the LaTeX label in parentheses (theorem numbers
are not stable). `COMPUTATIONS.md` gives the ranges and counts for each statement.

| Script | Results checked |
|---|---|
| `checks/check_mass.py` | the mass by definition against an independent gap oracle (def:mass); affine law in the larger generator with slope Phi(p,r)/p and intercept (cor:affine) and the M(13,q) example of the introduction; small examples (ex:mass-small) |
| `checks/check_two_generators.py` | insertion identities (eq:insertion); rectangles and the count of empty periodic boxes (lem:rect); blocks (lem:block); symmetries (prop:sym) and the phi_{7,2}, phi_{7,4} example; the values printed for p = 13 and p = 21; Euclidean step (thm:euclid-step); slope and intercept (cor:affine); complement identities (prop:complement); link identity (rem:link); splitting (a splitting identity (extra check)); reciprocity (thm:reciprocity); integrated reciprocity (lem:integrated); quadratic form (thm:closed-form) and the 16/7 example; the mass as a sum along the chain (cor:slope-intercept); M(p,q)^2 <= Phi(q,p) Phi(p,q) (cor:cauchy); slope and intercept from the chain (cor:affine with thm:closed-form) |
| `checks/check_extremes.py` | length bound (eq:length); maximum and harmonic lower bound (thm:extremes); comparison with the digit sum, both decompositions and the constant 59/25 (thm:pq, app:pq); the observed range of the comparison for p <= 600, with every pair attaining either end (rem:pq-range); digit-sum bounds (prop:order); restrictions on minimizers (prop:minimizers); the Dedekind example of Section 1 and p <= F_{Sigma+1} (Section 6) |
| `checks/check_golden.py` | the constant C_g; the negative residual at (17/10, 17/10) and the worked example (8, 5); action identity, logarithm identity, boundary range, step counts and reversed path (prop:action); outside-square inequality (lem:outside), stencil inequality (lem:stencil), discharging (lem:discharge) and no-flip margin (lem:noflip) at every step met; golden-ratio inequality, the explicit Lipschitz step and Fibonacci limit data (thm:golden); the bounds and the series for the second-order constant c_F, and m(F_n) = Phi(F_n, F_{n-1}) for n <= 28 (rem:fib-second-order); the p <= 3000 with m(p) > C_g p^2 log p (rem:scale); cocycle formula (eq:cocycle); the exact constants and polynomial identities of the appendix proofs (app:golden, app:sparse, app:penalty, app:typical) |
| `checks/check_sparse.py` | no-flip penalty inequality Phi(p,r)/p^2 >= C_g log(p/2) + 1/8 + 1/(4p) + N_0/1080000 (lem:noflip, used for thm:sparse); penalty inequality (thm:penalty) as a consistency check; the word count behind its bound O((log X)^69), on short words (app:penalty); the scale statements of rem:scale (10^83, 10^900000, the one-defect value) |

## Computer-assisted proofs

| Directory | Paper result | What is computed | Verification |
|---|---|---|---|
| `certificates/minimizer_221688/` | minimizers of Phi versus minimizers of the digit sum at p = 221688 (prop:counterexample) | `compute.py` evaluates Phi(p,r) for all 73872 units by the quadratic form (thm:closed-form) and writes the full table to `outputs/certificates/minimizer_221688_units.csv` (about 1.7 MB, regenerated on every run and covered by the manifest) | `verify.py` recomputes every row by a different exact formula (the grouped action along the subtractive path), checks the unit count against Euler's totient, evaluates the two representative values directly from the definition of phi and 128 units by the insertion identity, and asserts the statement |
| `certificates/mixed_stencil/` | mixed stencil margin S_FN > 1/100 in the penalty theorem (thm:penalty, app:penalty) | all 1296 degree-(8,8) Bernstein coefficients of the displayed polynomial on 16 boxes, exactly; least 89018097/32768 | `verify.py` uses the polynomial as displayed; `verify_independent.py` rederives it from the six logarithm arguments with separate polynomial code, checks it against the stencil bound built from the definitions of Gamma and of the rational majorant at 144 rational points, and redoes the Bernstein conversion by binomial expansion |
| `certificates/transfer_73_125/` | the transfer-matrix step of the 73/125 upper bound (thm:typical-upper, app:typical) | positive integer vector h with T h < (999/1000) h for the 65536-state, 262144-edge transfer matrix on eight-digit words over {1,2,3,4} | `verify.py` checks every row in exact integer arithmetic with directed rounding; `audit.py` re-proves 163 rows with independent tail, cost and exponential bounds. The vector (`positive_vector.json`, 0.9 MB) was found by power iteration in floating point and stored; `generate.py` (not run by `run_all.sh`) carries out the same procedure and writes a candidate vector of its own, which need not equal the stored one. The proof uses only the stored vector; its SHA-256 is recorded in `certificate.json` and checked |

Imported published theorems, as in the paper:

- `minimizer_221688` and `mixed_stencil` rely on no imported theorem; the identities and
  inequalities they use are proved in the paper.
- `transfer_73_125` itself relies on no imported theorem, but the result it serves,
  the 73/125 bound (thm:typical-upper), combines it with Kan 2021, Thm. 1.4 with formulas
  (1.6)-(1.8) (almost all admissible denominators have many numerators with digits in an alphabet of Hausdorff dimension greater
  than (sqrt 40 - 4)/3) and Pollicott and Vytnova 2022, Thm. 4.14 (the dimension of the alphabet
  {1,2,3,4} is 0.788945557483 +- 10^-12). The arithmetic around these citations is checked in
  `checks/check_golden.py`.
- The paragraph before that theorem (all digits at most 5 for almost all p) uses Huang 2015,
  Thm. 1.6 and Rem. 1.7, with Pollicott-Vytnova 2022, Thm. 4.12; it involves no computation beyond the constant checked in
  `checks/check_golden.py`.

## License

Code: Apache License 2.0 (`LICENSE`). Outputs and certificate data: CC BY 4.0 (`LICENSE-DATA`). Copyright: `NOTICE`.
Please cite the release using `CITATION.cff`.
