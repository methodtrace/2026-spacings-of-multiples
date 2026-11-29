# Computations behind the paper

This table maps every computational statement of the paper to the script that reproduces it,
the range checked at the default bounds, and the output file (all under `outputs/`). Counts are
the numbers of passed instances in the default run (`sh run_all.sh`); every output also records
its bounds. "Stated" means the exact value printed in the paper is asserted. Results are named by
descriptive names with LaTeX labels; theorem numbers are not used.

Conventions: "reduced pairs p <= P" means all 1 <= r < p <= P with gcd(p, r) = 1.
Logarithms and C_g = tau^2/(10 log tau) are used only through rational interval bounds (artanh
series with explicit tail bounds, integer square roots); all other arithmetic is exact.

## Default and quick bounds, and runtime

| Script | Default bounds | Quick bounds | Default runtime |
|---|---|---|---|
| `checks/check_mass.py` | generators in [2,18], 2 to 4 of them; p <= 40, 12 terms per class | [2,9]; p <= 12, 6 terms | 0.7 s |
| `checks/check_two_generators.py` | p <= 60, q <= 400 (both orders); reciprocity n, a <= 100; definition cross-checks n <= 40; rectangles n <= 16; empty boxes n <= 10 | 20, 120; 30; 20; 9; 7 | 4.5 s |
| `checks/check_extremes.py` | reduced pairs p <= 300; 2000 larger pairs (p in [10^4, 10^6], fixed rule); all units p <= 600 for rem:pq-range | p <= 40; 100 pairs; p <= 100 | 15 s |
| `checks/check_golden.py` | action identity p <= 100; local lemmas p <= 200; golden inequality p <= 3000 (all units); Fibonacci n <= 90; m(F_n) for n <= 28 | 40; 40; 200; 40; 18 | 64 s |
| `checks/check_sparse.py` | reduced pairs p < 200; word count for lengths <= 5, excess <= 7 | p < 100; 4, 6 | 1.1 s |
| `certificates/minimizer_221688/compute.py`, `verify.py` | all 73872 units of 221688; 128 units by the insertion identity | same | 1.3 s + 12 s |
| `certificates/mixed_stencil/verify.py`, `verify_independent.py` | 16 boxes, 1296 coefficients | same | 0.4 s + 0.5 s |
| `certificates/transfer_73_125/verify.py`, `audit.py` | all 65536 rows; audit 163 rows | same | 7.9 s + 1.1 s |
| **Total** (`sh run_all.sh`, in parallel) | | | **about 70 s on two cores** (quick: about 15 s) |

Runtimes: one core of a 2-core Linux machine, Python 3.13 (per script); the total is the wall time of the parallel
run on the same machine. The outputs are identical under Python 3.11, 3.12, 3.13 and 3.15 (full and quick suites) and 3.9 (quick suite); per-script runtimes were measured at an earlier version.

## Sections 2 and 4: the mass

| Label | Statement | Range checked | Script | Output |
|---|---|---|---|---|
| def:mass | the mass by definition equals the mass from an independent gap oracle | 2899 generating sets (822 distinct semigroups, both counts stated) with 2 to 4 generators in [2,18] | `check_mass.py` | `mass.json` |
| cor:affine | M(p,q) = alpha q + beta on q = r mod p, alpha = Phi(p,r)/p, beta = M(r,p) - r Phi(p,r)/p | p <= 40, q = r and q = cp + r for c <= 12 | `check_mass.py` | `mass.json` |
| introduction | M(13,q) = 237, 435, 633, 831 for q = 18, 31, 44, 57; Phi(13,5) = 198 (stated) | | `check_mass.py` | `mass.json` |
| ex:mass-small | M(2,q) = (q-1)/2; Phi(p,1) = binom(p+1,3); M(p,q) = (q-1)/p binom(p+1,3) for q = 1 mod p; Phi(3,1) = Phi(3,2) = 4 (stated); M(3,q) = (4q-4)/3, (4q-5)/3 | q < 400; p <= 40; q < 600 | `check_mass.py` | `mass.json` |

## Sections 3 and 4: spacings, the Euclidean step, and reciprocity

| Label | Statement | Range checked | Script | Output |
|---|---|---|---|---|
| eq:insertion | lambda = L_j R_j; sum lambda = binom(n,2); Phi = sum j lambda | all units, n <= 40, against the definition of phi (490 pairs) | `check_two_generators.py` | `two_generators.json` |
| lem:rect | rectangle formula for Phi; n Phi(n,a) = number of empty periodic boxes, counted one by one with widths and heights up to n + 1 | n <= 16 (80 pairs); n <= 10 (32 pairs) | same | same |
| lem:block | both block formulas, either order of generators | coprime p <= 60, q <= 400 (14644 pairs, incl. q < p) | same | same |
| prop:sym | phi_{p,r} = phi_{p,-r}; Phi(p,r) = Phi(p,r*) | n <= 40 | same | same |
| after prop:sym | (phi_{7,2}) = (21,11,5,3,2,1,0), (phi_{7,4}) = (21,9,6,4,2,1,0), 2* = 4, sums 43 (stated) | | same | same |
| introduction, after prop:sym | (phi_{13,5}) = (78,38,23,17,11,9,7,5,4,3,2,1,0); Phi(13,r) = 364, 239, 214, 214, 198, 239 for r = 1..6 and symmetrically; phi_{13,1}(h) = binom(14-h,2); the least Phi(21,r) is 629, attained exactly at r = 8, 13 (stated) | | same | same |
| thm:euclid-step, cor:affine, prop:complement | M(p,q) = c Phi(p,r) + M(r,p); the intercept, eq:complement, eq:mass-only | 2 <= p < q, p <= 60, q <= 400 (13144 pairs) | same | same |
| rem:link | M(a,b) + M(b,2b-a) = 2 Phi(b,a) - binom(b,2) | coprime a < b <= 100 (3043) | same | same |
| (extra) splitting identity, not in the paper | lambda_{N,a}(1) = an, the two index families, partition of [1, N-1] | coprime n, a <= 100 (6087 pairs, 597080 indexed checks) | same | same |
| thm:reciprocity | Phi(n+a,a) = Phi(n,a) + Phi(a,n) + 2M(a,n) + binom(n+a,2) | 6087 pairs | same | same |
| lem:integrated | both cases, incl. Phi(q,1) = binom(q+1,3) | q <= 400, p < min(q, 61) (13543 + 399) | same | same |
| P(n,s,c) | closed form of sum binom(jn+s, 2) | n <= 12, s <= n, c <= 12 (1170) | same | same |
| thm:closed-form | Phi(q,p), M(p,q), Phi(p,q) from the Euclid chain | 13144 pairs (q > p) against the insertion formula; 14644 masses against the gap runs of <p,q>, which are compared with a second routine from the definition for pq <= 600 (1715 pairs) | same | same |
| cor:cauchy | M(p,q)^2 <= Phi(q,p) Phi(p,q); every P_i >= 0 | 13144 pairs (q > p) | same | same |
| after thm:closed-form | 16/7 = [2;3,2]: (P_i) = (156,34,1), (u_i) = (1,2,7), (v_i) = (0,1,3), Phi(16,7) = 341, M(7,16) = 89, Phi(7,16) = 43 (stated) | | same | same |
| cor:slope-intercept, cor:affine | M(p,q) = sum c_i Phi(n_i, n_{i+1}); alpha, beta from the chain | 1101 (p, r); 13144 pairs | same | same |

## Sections 5 to 8: partial quotients, extremes, and the minimum

| Label | Statement | Range checked | Script | Output |
|---|---|---|---|---|
| eq:length | K <= log p / log tau (checked exactly as tau^K <= p) | reduced pairs p <= 300 (27397) and 2000 larger pairs | `check_extremes.py` | `extremes.json` |
| thm:extremes | p^2 (H_p - 1)/2 <= Phi <= binom(p+1,3), equality iff r = +-1; alpha <= (p^2-1)/6 | same | same | same |
| thm:pq | -p^2 min(K/6, K/12 + 59/50) <= Phi - p^2 S/6 <= 121/288 K p^2; the bound -K p^2/6 is better exactly when K <= 14 | same; K < 60 | same | same |
| rem:pq-range | (Phi - p^2 S/6)/(K p^2) over all units, 2 <= p <= 600: least -1/12 at (2,1) only; largest 9257/65712 = 0.14087... at (592,81) and (592,95) only (stated; every pair attaining either end is kept) | all units p <= 600 | same | same |
| app:pq | block bounds; the record decomposition Phi = sum C_i and -p^2/6 <= C_i - a_i p^2/6 <= 7p^2/12; sum_{j=2}^{20} 1/F_j + 2/F_21 + 2/F_22 = 21724319459128235137204000223387/9205445844772861394529630892080 < 59/25 (stated); max a(5a+11)/(12(a+1)^2) = 121/288 | 155532 blocks | same | same |
| C_g | C_g = 0.5440502191... (stated, 10 decimals certified) | | `check_golden.py` | `golden.json` |
| prop:action | action identity; sum Lambda = log(p/2) (as a product identity); boundary in [1/8 + 1/(4p), 1/4 - 1/(4p) + 1/(2p^2)]; S - 2 steps and E - 1 no-flips for r <= p/2; reversed path is the path of U_* or V_*, = +-r^{-1} | reduced pairs p <= 100 (3043) | same | same |
| lem:outside | Gamma > kappa Lambda when max(x,y) >= 2 (checked in the stronger rational form Gamma >= kappa (f(x)+f(y))/2) | all 117276 such states for p <= 200 | same | same |
| lem:stencil | three-point sum >= 0 | all 6626 interior flip-flip steps, p <= 200 | same | same |
| lem:discharge | sum rho >= (1/3) sum of nonnegative rho; negative residuals lie in (1,2)^2 between two flips | 6116 units, 548 negative residuals, p <= 200 | same | same |
| lem:noflip | rho > 1/360000 at no-flip states | 105468 states, p <= 200; least lower bound 0.00013035 | same | same |
| thm:golden | Phi(p,r) >= C_g p^2 log(p/2) + p^2/8 + p/4, equality at p = 2 | every unit for p <= 3000 (2736187 pairs; m(p) for 2998 values of p); least margin m(p)/p^2 - bound = 0.00649 at p = 5 | same | same |
| thm:golden (Lipschitz step) | numerator of dGamma/dx in [-5/2, -5/4] and denominator >= 16 on [3/2,2]^2; 5/(16 tau) < 1/5; |sum Gamma - (n-3) tau^2/10| <= 5/(16 tau) along the Fibonacci paths (tested at both ends of a rational enclosure of tau against 5/(16 tau_upper)); U_* V_* = F_{n-1} F_{n-2} | exact; n <= 40 | `check_golden.py` | `golden.json` |
| rem:fib-second-order | -0.242324032 < c_F < -0.242324031 from rational bounds on the series (k <= 80) and a tail bound below 2^-100; c_F < -0.022 from the Lipschitz bound; the tail bound 2^-100 of the series checked exactly; 1/8 - C_g log 2 > -0.2522; m(F_n) = Phi(F_n, F_{n-1}) for 3 <= n <= 28 | exact | same | same |
| thm:golden (Fibonacci) | path states x_j = F_{n-j-1}/F_{n-j-2}, y_j = F_{j+3}/F_{j+2}, all flips but the last, ratios in [3/2, 2]; Phi(F_n,F_{n-1})/F_n^2 - C_g log F_n bounded and converging (to -0.2423240318...); ratio Phi/(F_n^2 log F_n) recorded at n = 10, 20, ..., 90 (0.4847, ..., 0.5383, approaching C_g at rate 1/log F_n) | n <= 40 (paths), n <= 90 (limit) | same | same |
| app:golden, app:sparse, app:penalty, app:typical | constants: 2.236067^2 < 5 < 2.236068^2, log tau > 0.4812, C_g < 5441/10000, C_g < 5.236068/9.624 < kappa - 1/30000, C_g < 3/4, C_g > 1/2, log 2 < 1733/2500, D < 8648003/31250000 < 277/1000, log 3 < 11/10, 11/9 - kappa 11/5 = 11341/450000 > 1/40, 103/3 > 31, 281/4, 1/log tau < 25/12, log 1000 < 7, 7/800 + 25/(12 * 999) < 1/90, log 7 < 39/20, log(7/6) < 31/200, 13/20 + 31/96 < 39/40, 2 * 0.7889 - 0.001 - 197/125 = 1/1250, (sqrt 40 - 4)/3 < 0.7889, 8 * 15/4 = 30, the constant 2.605 of the Huang paragraph; polynomial identities: the quintic N'D - ND', P_d, P_1, P_2 and their shifted forms, the discriminant -58879958258204/729, 7116637/9, the stencil rational part and logarithm combination, the NN stencil identities and both derivative numerators, S_NN(2,2) = 11/9 - C_g log 9, the SL_2 matrix identities | exact | same | same |
| sec:golden (examples) | Gamma(17/10,17/10) = 289/1152 with negative residual and Gamma/Lambda in (0.5422, 0.5423); the (8,5) path: steps, states, costs 61/256, 9/32, 61/256, sum 97/128, boundary 21/128, Phi(8,5) = 59 (stated) | | same | same |
| eq:cocycle | Phi/p^2 = sum g(a_i, xi_i, omega_i) - (p+r+v-1)/(4p) and prod (a_i + u_i) = p, for the canonical and the terminal-one expansion | reduced pairs p <= 100 (6086 expansions) | same | same |
| lem:noflip, thm:sparse | Phi(p,r)/p^2 >= C_g log(p/2) + 1/8 + 1/(4p) + N_0/1080000, strict for p >= 3; N_0 = E - 1 | reduced pairs p < 200 (12151); least residual 0.00649 at (p,r) = (5,2) | `check_sparse.py` | `sparse.json` |
| thm:penalty (consistency) | Phi/p^2 >= C_g log p + (E-1)/250 - D + 1/(4p) | same; least residual 0.02707 at (5,2) | same | same |
| thm:penalty, app:penalty (counting at eps = 0) | E <= 70; for r < p/2 the first and last digit of p/r are at least 2; the words of length k >= 2 with these digits at least 2 and excess at most e number binom(k+e-2, e-2); sum_{k=2}^{L} binom(k+68,68) = binom(L+69,69) - 70 | reduced pairs p < 200; k <= 5, e <= 7 (by enumeration); L <= 200 | same | same |
| rem:scale | the p <= 3000 with m(p) > C_g p^2 log p are exactly [506] (interval comparison for every p); m(506)/(506^2 log 506) = 0.54531... < C_g + 1/750 | exact | `check_golden.py` (full suite) | `golden.json` |
| rem:scale | the final majorant L e^{1/31} X^theta (32e)^{D_1} of app:sparse exceeds X for X <= 10^900000: (1 - theta) 900000 log 10 < D_1 log(32e) | exact | `check_sparse.py` | `sparse.json` |
| rem:scale | one-defect word [2; 1^40, 2, 1^40, 2]: Phi/p^2 - C_g log p = -0.22044... | interval evaluation, used in no proof | `check_sparse.py` | `sparse.json` |
| Section 1 (Reciprocity) | s(8,65) = s(18,65) = 0, Phi(65,8) = 12048, Phi(65,18) = 8875 | exact | `check_extremes.py` | `extremes.json` |
| Section 6 (last paragraph) | p <= F_{Sigma(p,r)+1} for reduced pairs p <= 300, equality at (F_n, F_{n-1}) for n < 30 | exact | `check_extremes.py` | `extremes.json` |
| rem:scale | the explicit count 70 + sum_{2 <= k <= A log X} binom(k+68, 68) behind thm:penalty is at least X for 2 <= X <= 10^83 (constant on each [tau^K, tau^(K+1)); K <= 396 against tau^(K+1), K = 397 against 10^83) | exact | `check_sparse.py` | `sparse.json` |
| rem:scale | multi-defect words [2; (1^30, 2)^(k+1)]: each further interior 2 adds 0.02188... to Phi/p^2 - C_g log p, and k = 11 gives -0.00163... | interval evaluation, used in no proof | `check_sparse.py` | `sparse.json` |
| prop:order | p^2 (S-1)/8 + p/4 <= Phi <= p^2 (S/2 - 3/4) - p/4 + 1/2 | reduced pairs p <= 300 and 2000 larger pairs | `check_extremes.py` | `extremes.json` |
| prop:minimizers (app:minimizers) | digit-sum, digit and residue restrictions for Phi(p,r) <= H (checked with H = Phi(p,r), which implies all H) | same | same | same |
| prop:counterexample | m(221688) = 326994450836 at exactly {65003, 91645, 130043, 156685}, digit sum 29; Sigma_min(221688) = 28 at exactly {84859, 84883, 136805, 136829}, each Phi = 327143115683; the two continued fractions (all stated); the difference 148664847 (recorded, not in the paper); m(p)/(p^2 log p) = 0.5405... and below C_g (stated) | all 73872 units, two formulas; two values from the definition; 128 units by the insertion identity | `certificates/minimizer_221688/` | `certificates/minimizer_221688_table.json`, `certificate_minimizer_221688.json`, `certificates/minimizer_221688_units.csv` |
| thm:penalty, app:penalty (mixed stencil) | all 1296 Bernstein coefficients positive, least 89018097/32768 (stated) | 16 boxes | `certificates/mixed_stencil/` | `certificate_mixed_stencil.json`, `certificate_mixed_stencil_independent.json` |
| thm:typical-upper, app:typical | the parameters lambda = 999/1000, t = 4, s = 197/125, c = 73/125, M = n = 4 asserted by both programs (not read on trust from certificate.json); every weight exponent in [-8, 8]; T h < (999/1000) h for the 65536-state, 262144-edge matrix; beta = 489/125; largest certified upper bound for a row ratio 0.99868075... | all rows; 163 rows independently | `certificates/transfer_73_125/` | `certificate_transfer_73_125.json`, `certificate_transfer_73_125_audit.json` |
