#!/usr/bin/env python3
"""Check every input form entry against the original Dicke word-overlap formula."""
from fractions import Fraction as Q
from math import comb, lcm
import json

from problem import INPUTS, RETENTION, SLOPES, TARGETS, integer_form, sector_data
from verify import require


def audit(copies):
    entries = 0
    for state in INPUTS:
        scale = lcm(*(q.denominator for q in state))
        a, b, d = [int(q * scale) for q in state]
        a_powers, b_powers, d_powers = ([base**j for j in range(copies+1)]
                                         for base in (a, b, d))
        binomial = [[comb(i, j) for j in range(i+1)] for i in range(copies+1)]
        for ell in range(copies//2 + 1):
            s, multiplicity, metric = sector_data(copies, ell)
            determinant_factor = multiplicity * (a*d-b*b)**ell
            form, den = integer_form(state, copies, ell)
            require(den == scale**copies, "input denominator")
            for i in range(s+1):
                for j in range(s+1):
                    count = sum(binomial[i][h] * binomial[s-i][j-h]
                                * a_powers[s-i-j+h] * b_powers[i+j-2*h] * d_powers[h]
                                for h in range(max(0, i+j-s), min(i, j)+1))
                    require(form[i][j] == determinant_factor*metric[i]*count,
                            f"overlap formula at {(copies, ell, i, j)}")
                    entries += 1
    return {"copies": copies, "weighted_forms": len(INPUTS)*(copies//2+1),
            "exact_entries_compared": entries}


def main():
    require(RETENTION == Q(4118, 4165), "retention")
    require(SLOPES == (Q(21, 50), Q(1), Q(50, 21), Q(1, 2)), "slopes")
    require(INPUTS[-1] == (Q(4, 5), Q(8236, 20825), Q(1, 5)), "fourth input")
    require(TARGETS[-1] == tuple(Q(v, 430566217) for v in (345387296, 171514700, 85178921)),
            "fourth target")
    print(json.dumps([audit(copies) for copies in (75, 76)], indent=2))


if __name__ == "__main__":
    main()
