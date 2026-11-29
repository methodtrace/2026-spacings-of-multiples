#!/usr/bin/env python3
"""The mass of a numerical semigroup, and the affine law on residue classes.

Paper results: the definition of the mass (def:mass), checked against an independent gap
oracle; the affine law with slope Phi(p,r)/p and intercept M(r,p) - r Phi(p,r)/p
(cor:affine), with the example M(13,q) of the introduction; and the small examples
(ex:mass-small).
"""
import os
import sys
from itertools import combinations
from math import comb, gcd
from fractions import Fraction as F

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "src"))

from semigroup_mass.report import Checker, standard_parser
from semigroup_mass.semigroup import mass_definition, gcd_list, two_generator_mass
from semigroup_mass.engines import gap_oracle
from semigroup_mass.twogen import Phi_definition, phi_definition, Phi, mass


def main():
    args = standard_parser(__doc__).parse_args()
    G, PMAX, CMAX = (9, 12, 6) if args.quick else (18, 40, 12)
    ck = Checker("mass", "mass by definition and by a gap oracle, affine law in the larger generator, small examples",
                 {"generators_max": G, "generator_count": "2..4", "two_generator_p_max": PMAX,
                  "progression_terms_per_class": CMAX})

    # def:mass on every semigroup <g_1..g_k>, 2 <= g_i <= G, k <= 4, gcd 1.
    # Different generating sets can generate the same semigroup; the distinct semigroups are
    # counted by their gap sets.
    nsg = 0
    distinct = set()
    for k in (2, 3, 4):
        for gens in combinations(range(2, G + 1), k):
            if gcd_list(gens) != 1:
                continue
            nsg += 1
            md = mass_definition(gens)
            oracle_gaps = gap_oracle.gaps(gens)
            distinct.add(tuple(oracle_gaps))
            ck.equal("mass: definition = independent gap oracle", md, gap_oracle.mass_from_gaps(oracle_gaps), gens)
    if G == 18:
        ck.stated("generating sets checked", nsg, 2899)
        ck.stated("distinct semigroups among them", len(distinct), 822)
    else:
        ck.record("generating sets checked", nsg)
        ck.record("distinct semigroups among them", len(distinct))

    # cor:affine and the intercept formulas, on every coprime 2 <= p <= PMAX and q = cp + r.
    for p in range(2, PMAX + 1):
        for r in range(1, p):
            if gcd(p, r) != 1:
                continue
            alpha = F(Phi_definition(p, r), p)
            beta = mass(r, p) - r * alpha
            ck.equal("affine law holds at q = r", alpha * r + beta, mass(r, p), (p, r))
            for c in range(1, CMAX + 1):
                q = c * p + r
                ck.equal("cor:affine M(p,q) = alpha q + beta", alpha * q + beta, two_generator_mass(p, q), (p, q))

    # The example of the introduction: M(13,q) for q = 18, 31, 44, 57, with steps Phi(13,5) = 198.
    ck.stated("M(13,q) for q = 18, 31, 44, 57", [mass_definition([13, q]) for q in (18, 31, 44, 57)],
              [237, 435, 633, 831])
    ck.stated("Phi(13,5)", Phi_definition(13, 5), 198)

    # ex:mass-small
    for q in range(3, 400, 2):
        ck.equal("ex:mass-small (i) M(2,q) = (q-1)/2", two_generator_mass(2, q), (q - 1) // 2, q)
    for p in range(2, PMAX + 1):
        ck.equal("ex:mass-small (ii) Phi(p,1) = binom(p+1,3)", Phi_definition(p, 1), comb(p + 1, 3), p)
        ck.equal("phi_{p,r}(1) = binom(p,2) and phi_{p,r}(p) = 0",
                 (phi_definition(p, 1, 1), phi_definition(p, 1, p)), (comb(p, 2), 0), p)
        for c in range(1, CMAX + 1):
            q = c * p + 1
            ck.equal("ex:mass-small (ii) M(p,q) = (q-1)/p binom(p+1,3)", F(q - 1, p) * comb(p + 1, 3),
                     two_generator_mass(p, q), (p, q))
    ck.stated("ex:mass-small (iii) Phi(3,1)", Phi_definition(3, 1), 4)
    ck.stated("ex:mass-small (iii) Phi(3,2)", Phi_definition(3, 2), 4)
    for q in range(4, 600):
        if q % 3 == 1:
            ck.equal("ex:mass-small (iii) M(3,q) = (4q-4)/3", 3 * two_generator_mass(3, q), 4 * q - 4, q)
        elif q % 3 == 2:
            ck.equal("ex:mass-small (iii) M(3,q) = (4q-5)/3", 3 * two_generator_mass(3, q), 4 * q - 5, q)
    ck.equal("Phi(1,r) = 0", Phi(1, 5), 0)
    ck.finish()


if __name__ == "__main__":
    main()
