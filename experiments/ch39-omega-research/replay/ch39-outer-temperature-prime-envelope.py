"""Enclose prime-prefix competitors on one closed inverse-temperature interval."""
import argparse
import json
from math import isqrt
from pathlib import Path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
K = 10_000_000
TILES = 120


def envelope(tile):
    if not 0 <= tile < TILES:
        raise ValueError("temperature tile outside range")
    ctx.prec, ctx.threads = 144, 1
    record = json.loads((HERE / "ch39-outer-four-form-stable-crossing.json").read_bytes())
    prefix = json.loads((HERE / "ch39-outer-four-form-prime-selection.json").read_bytes())
    n = record["ordinal"]
    if n != 2852211511 or prefix["ordinal"] != n or prefix["prime_ceiling"] != K:
        raise ValueError("upstream angle and prime cutoff")
    lo, hi = arb(40 + tile) / 100, arb(41 + tile) / 100
    r = lo.union(hi)
    gamma = acb.zeta_zero(n).imag
    angle = arb(record["angle_nanoturns"]) / 10**9
    pi = arb.pi()
    arm = (acb(0, 2*pi*angle).exp()-1) * (arb(21)*20000000/29)
    s = abs(arm)
    omega = acb(-arb(1)/2, arb(3).sqrt()/2)
    rotations = [arm*z for z in (acb(1), omega, omega.conjugate())]

    def projections(p):
        phase = acb(0, gamma*arb(p).log()).exp()
        return [(phase*z).real for z in rotations]

    center = max(projections(2))
    def normalized(proj, interval):
        return sum(m*((v-center)*interval).exp()
                   for v, m in zip(proj, (7, 6, 6)))/19

    first = [projections(p) for p in (2, 3, 5)]
    short = [normalized(v, r) for v in first]
    three = sum(short)/3
    two = short[0]
    protected = max(three.lower(), two.lower())
    # For r>0 all unnormalised Bessel coefficients are positive.
    # Bound I0 and peak at the upper endpoint and the scaling at the lower.
    s_hi = s*hi
    moment = arb(prefix["unweighted_harmonic_cap"])
    peak = (7*s_hi.exp()+12*(-s_hi/2).exp())/19
    bessel = s_hi.bessel_i(0)
    remainder = 2*(s_hi*arb(1).cosh()-17).exp()/(1-(-arb(1)).exp())
    tail = (-center*lo).exp()*((1-moment)*bessel+moment*peak+remainder)
    sieve = bytearray([1])*(K+1)
    for p in range(2, isqrt(K)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((K-p*p)//p+1)
    count = 0
    total = arb(0)
    runner = arb(0)
    for p in range(2, K+1):
        if sieve[p]:
            count += 1
            value = short[count-1] if count<=3 else normalized(projections(p),r)
            total += value.upper()
            if count not in (1,3):
                runner = max(runner,(total/count).upper())
    if count!=prefix["prime_count"]:
        raise ArithmeticError("incomplete sieve")
    def difference(interval):
        a,b,c = [normalized(v, interval) for v in first]
        return (2*a-b-c)/3
    def derivative(interval):
        rows=[sum(m*(v-center)*((v-center)*interval).exp()
                  for v,m in zip(proj,(7,6,6)))/19 for proj in first]
        return (2*rows[0]-rows[1]-rows[2])/3
    # Use interval Taylor comparison when the leading normalized terms cancel.
    middle = (lo+hi)/2
    slope = derivative(r)
    diff = difference(middle)+slope*(r-middle)
    others_excluded = protected>max(runner,tail.upper())
    winner = "unresolved"
    if others_excluded:
        if diff>0:
            winner="pure_two"
        elif diff<0:
            winner="first_three"
        elif (slope>0 or slope<0) and difference(lo)*difference(hi)<0:
            winner="one_switch"
        else:
            winner="one_or_three"
    return dict(tile=tile,ratio_endpoints_over_100=[40+tile,41+tile],
                winner=winner,unweighted_prefix_candidates=[1,3],
                candidates_floor=protected.str(14),other_short_cap=runner.str(14),
                long_cap=tail.upper().str(14),normalized_difference=diff.str(14),
                normalized_slope=slope.str(14),left=difference(lo).str(14),right=difference(hi).str(14))


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("tile",type=int)
    print(json.dumps(envelope(cli.parse_args().tile),indent=2))
