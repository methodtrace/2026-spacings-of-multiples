#!/usr/bin/env python3
"""Two-generator theory: insertion identities, rectangles, blocks, symmetries, the Euclidean
step and intercept, splitting and reciprocity, the quadratic form along the continued
fraction, and the link identity.

Paper results: eq:insertion, lem:rect (the double sum and the count of empty periodic boxes),
lem:block, prop:sym, thm:euclid-step, cor:affine, prop:complement, rem:link, a splitting identity (extra check),
thm:reciprocity, lem:integrated, thm:closed-form, cor:slope-intercept, cor:cauchy, and the
worked values for p = 13 and p = 21.
"""
import os
import sys
from math import comb, gcd
from fractions import Fraction as F

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "src"))

from semigroup_mass.report import Checker, standard_parser
from semigroup_mass.semigroup import two_generator_runs, mass_from_runs, mass_definition
from semigroup_mass.twogen import (
    phi_sequence, phi_definition, Phi_definition, Phi_insertion, Phi_rectangles, insertion_numbers,
    mass_block, mass_block_lambda, P_sum, P_closed, euclid_chain, quadratic_form, Phi, mass)


def empty_boxes(n, a):
    """Number of empty periodic boxes of the lattice {(i, ia)} in (Z/nZ)^2, counted one by one:
    quadruples (x, y, W, H), x, y in Z/nZ, W, H >= 1, such that no i in x + [0, W) has ia in
    y + [0, H). W and H run up to n + 1; a box of width or height at least n is never empty."""
    count = 0
    for W in range(1, n + 2):
        for H in range(1, n + 2):
            for x in range(n):
                images = {((x + i) * a) % n for i in range(W)}
                for y in range(n):
                    if not any((y + h) % n in images for h in range(H)):
                        count += 1
    return count


def main():
    args = standard_parser(__doc__).parse_args()
    if args.quick:
        PMAX, QMAX, NREC, NDEF, NRECT, NBOX = 20, 120, 30, 20, 9, 7
    else:
        PMAX, QMAX, NREC, NDEF, NRECT, NBOX = 60, 400, 100, 40, 16, 10
    ck = Checker("two_generators", "Two-generator identities on all coprime pairs in the stated ranges",
                 {"p_max": PMAX, "q_max": QMAX, "reciprocity_n_a_max": NREC,
                  "definition_cross_check_n_max": NDEF, "rectangles_n_max": NRECT,
                  "empty_boxes_n_max": NBOX, "mass_second_routine_pq_max": 600})

    # eq:insertion and the definition of phi
    for n in range(1, NDEF + 1):
        for a in range(0, n):
            if gcd(n, a) != 1:
                continue
            seq = phi_sequence(n, a)
            ck.equal("phi by definition = phi by insertion lambda = L_j R_j",
                     seq, [phi_definition(n, a, h) for h in range(1, n + 1)], (n, a))
            lam = [L * R for (L, R) in insertion_numbers(n, a)]
            ck.equal("eq:insertion sum lambda = binom(n,2)", sum(lam), comb(n, 2), (n, a))
            ck.equal("eq:insertion Phi = sum j lambda(j)", Phi_insertion(n, a), Phi_definition(n, a), (n, a))
            ck.equal("prop:sym phi_{p,r} = phi_{p,-r}", phi_sequence(n, (-a) % n), seq, (n, a))
            if n >= 2:
                ck.equal("prop:sym Phi(p,r) = Phi(p,r*)", Phi_insertion(n, pow(a, -1, n)), Phi_insertion(n, a), (n, a))
            if n <= NRECT:
                ck.equal("lem:rect", Phi_rectangles(n, a), Phi_definition(n, a), (n, a))
            if n <= NBOX:
                ck.equal("lem:rect n Phi(n,a) = number of empty periodic boxes (counted one by one)",
                         empty_boxes(n, a), n * Phi_definition(n, a), (n, a))
    ck.stated("phi_{7,2}(1..7)", phi_sequence(7, 2), [21, 11, 5, 3, 2, 1, 0])
    ck.stated("phi_{7,4}(1..7)", phi_sequence(7, 4), [21, 9, 6, 4, 2, 1, 0])
    ck.stated("inverse of 2 modulo 7", pow(2, -1, 7), 4)
    ck.stated("Phi(7,2) = Phi(7,4)", [sum(phi_sequence(7, 2)), sum(phi_sequence(7, 4))], [43, 43])
    # The values printed for p = 13 and p = 21 (introduction and after prop:sym).
    ck.stated("phi_{13,5}(1..13)", [phi_definition(13, 5, h) for h in range(1, 14)],
              [78, 38, 23, 17, 11, 9, 7, 5, 4, 3, 2, 1, 0])
    ck.stated("Phi(13,r) for r = 1..12", [Phi_definition(13, r) for r in range(1, 13)],
              [364, 239, 214, 214, 198, 239, 239, 198, 214, 214, 239, 364])
    ck.stated("phi_{13,1}(h) = binom(14-h,2), h = 1..13", [phi_definition(13, 1, h) for h in range(1, 14)],
              [comb(14 - h, 2) for h in range(1, 14)])
    values21 = {r: Phi_definition(21, r) for r in range(1, 21) if gcd(21, r) == 1}
    least21 = min(values21.values())
    ck.stated("least Phi(21,r) over the units, and where it is attained",
              [least21, sorted(r for r in values21 if values21[r] == least21)], [629, [8, 13]])

    # P(n, s, c)
    for n in range(1, 13):
        for s in range(0, n + 1):
            for c in range(0, 13):
                ck.equal("P(n,s,c) closed form", P_closed(n, s, c), P_sum(n, s, c), (n, s, c))

    # Pairs p <= PMAX, q <= QMAX in both orders.
    ndef = 0
    for p in range(1, PMAX + 1):
        for q in range(1, QMAX + 1):
            if gcd(p, q) != 1 or (p == 1 and q == 1):
                continue
            runs = two_generator_runs(p, q)
            M = mass_from_runs(runs)
            if p * q <= 600:
                ndef += ck.equal("mass from the gap runs = mass by a second routine from the definition (pq <= 600)",
                                 M, mass_definition([p, q]), (p, q))
            ck.equal("lem:block first form", mass_block(p, q), M, (p, q))
            ck.equal("lem:block second form", mass_block_lambda(p, q), M, (p, q))
            ck.equal("thm:closed-form M(p,q)", mass(p, q), M, (p, q))
            if 2 <= p < q:
                c, r = divmod(q, p)
                PhiPR = Phi_insertion(p, r)
                MRP = mass(r, p)
                ck.equal("thm:euclid-step", M, c * PhiPR + MRP, (p, q))
                beta = MRP - F(r * PhiPR, p)
                ck.equal("cor:affine intercept", F(M) - F(PhiPR, p) * q, beta, (p, q))
                ck.equal("eq:complement", MRP + mass(p - r, p), PhiPR - comb(p, 2), (p, q))
                ck.equal("eq:mass-only", M, (c + 1) * MRP + c * mass(p - r, p) + c * comb(p, 2), (p, q))
                # thm:closed-form and cor:slope-intercept
                ch = euclid_chain(q, p)
                A, B, C = quadratic_form(q, p)
                ck.equal("thm:closed-form Phi(q,p)", A, Phi_insertion(q, p), (q, p))
                ck.equal("thm:closed-form Phi(p,q)", C, PhiPR, (p, q))
                ck.check("thm:closed-form every P_i >= 0", all(P >= 0 for P in ch["P"]), (q, p))
                ck.check("cor:cauchy M(p,q)^2 <= Phi(q,p) Phi(p,q)", M * M <= Phi_insertion(q, p) * PhiPR, (p, q))
                ck.equal("cor:slope-intercept M(p,q) = sum c_i Phi(n_i, n_{i+1})", M,
                         sum(ch["c"][i - 1] * (Phi_insertion(ch["n"][i], ch["n"][i + 1]) if ch["n"][i] > 1 else 0)
                             for i in range(1, ch["K"] + 1)), (p, q))

    ck.record("pairs_with_mass_compared_by_the_second_routine", ndef)

    # cor:affine read through thm:closed-form: alpha and beta from the chain of (p, r) of (p, r)
    for p in range(2, PMAX + 1):
        for r in range(1, p):
            if gcd(p, r) != 1:
                continue
            ch = euclid_chain(p, r)
            K = ch["K"]
            alpha = F(sum(ch["P"][i - 1] * ch["u"][i] ** 2 for i in range(1, K + 1)), p)
            beta = F(sum((-1) ** i * ch["P"][i - 1] * ch["u"][i] * ch["n"][i] for i in range(1, K + 1)), p)
            ck.equal("thm:closed-form with cor:affine: alpha = sum P_i u_i^2 / p", alpha, F(Phi_insertion(p, r), p), (p, r))
            ck.equal("thm:closed-form with cor:affine: beta = sum (-1)^i P_i u_i n_i / p", beta, mass(r, p) - r * alpha, (p, r))

    # splitting identity (extra), thm:reciprocity, lem:integrated, rem:link
    nrec = 0
    nsplit = 0
    for n in range(1, NREC + 1):
        for a in range(1, NREC + 1):
            if gcd(n, a) != 1:
                continue
            N = n + a
            nrec += 1
            lamN = [None] + [L * R for (L, R) in insertion_numbers(N, a)]
            idx = {1}
            ck.equal("splitting identity (extra check, not in the paper) lambda_{N,a}(1) = an", lamN[1], a * n, (n, a))
            lam_n = [None] + [L * R for (L, R) in insertion_numbers(n, a % n if n > 1 else 0)] if n > 1 else [None]
            lam_a = [None] + [L * R for (L, R) in insertion_numbers(a, n % a if a > 1 else 0)] if a > 1 else [None]
            for k in range(1, n):
                j = (k * N) // n + 1
                idx.add(j)
                nsplit += ck.equal("splitting identity (extra check, not in the paper) first family", lamN[j], lam_n[k], (n, a, k))
            for k in range(1, a):
                j = (k * N) // a + 1
                idx.add(j)
                nsplit += ck.equal("splitting identity (extra check, not in the paper) second family", lamN[j], lam_a[k], (n, a, k))
            ck.equal("splitting identity (extra check, not in the paper) indices partition [1, N-1]", (sorted(idx), n - 1 + a - 1 + 1),
                     (list(range(1, N)), N - 1), (n, a))
            ck.equal("thm:reciprocity", Phi_insertion(N, a),
                     Phi(n, a) + Phi(a, n) + 2 * mass(a, n) + comb(N, 2), (n, a))
    ck.record("reciprocity_pairs", nrec)
    ck.record("splitting_index_checks", nsplit)
    for q in range(2, QMAX + 1):
        for p in range(1, min(q, PMAX + 1)):
            if gcd(p, q) != 1:
                continue
            c, s = divmod(q, p)
            if s > 0:
                rhs = Phi(s, p) + P_closed(p, s, c) + c * c * Phi(p, s) + 2 * c * mass(s, p)
            else:
                rhs = P_closed(1, 0, q)
                ck.equal("lem:integrated terminal case Phi(q,1) = binom(q+1,3)", rhs, comb(q + 1, 3), q)
            ck.equal("lem:integrated", Phi_insertion(q, p), rhs, (q, p))
    for b in range(2, NREC + 1):
        for a in range(1, b):
            if gcd(a, b) == 1:
                ck.equal("rem:link M(a,b) + M(b,2b-a) = 2 Phi(b,a) - binom(b,2)",
                         mass(a, b) + mass(b, 2 * b - a), 2 * Phi_insertion(b, a) - comb(b, 2), (a, b))

    # The worked example 16/7 = [2; 3, 2].
    ch = euclid_chain(16, 7)
    ck.stated("16/7 partial quotients", ch["c"], [2, 3, 2])
    ck.stated("16/7 (P_1, P_2, P_3)", ch["P"], [156, 34, 1])
    ck.stated("16/7 (u_1, u_2, u_3)", ch["u"][1:4], [1, 2, 7])
    ck.stated("16/7 (v_1, v_2, v_3)", ch["v"][1:4], [0, 1, 3])
    ck.stated("Phi(16,7)", Phi_definition(16, 7), 341)
    ck.stated("M(7,16)", mass_definition([7, 16]), 89)
    ck.stated("Phi(7,16)", Phi_definition(7, 16 % 7), 43)
    ck.finish()


if __name__ == "__main__":
    main()
