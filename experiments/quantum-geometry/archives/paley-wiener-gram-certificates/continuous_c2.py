#!/usr/bin/env python3
"""Certify the first continuous C2 threshold, including zero-count jumps."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import acb, arb, ctx
import verify_cycle10 as replay


def extra_ordinates(task):
    first, count, bits = task
    ctx.prec = bits
    zeros = acb.zeta_zeros(first,count)
    assert all(z.real == arb(1)/2 and z.imag.is_finite() for z in zeros)
    return replay.encode([z.imag for z in zeros])


def isolation(horizon, heights, bits):
    count = replay.nzeros(arb(horizon))+1
    first = len(heights)+1
    tasks = [(j,min(1200,count-j+1),bits) for j in range(first,count+1,1200)]
    with ProcessPoolExecutor(max_workers=10) as executor:
        for batch in executor.map(extra_ordinates,tasks):
            heights.extend(replay.decode_ball(g) for g in batch)
    assert all(a < b for a,b in zip(heights,heights[1:]))
    assert heights[-2] < horizon < heights[-1]
    return heights


def score(T, count, jet):
    p = 4
    return 2*jet**2*replay.bpt_bracket(replay.bpt_components(T,count),arb(p))/T**p


def first_threshold(index, heights, constants):
    z = replay.points(index)[0]
    basis = replay.ShiftedBasis([z],arb(1)/2,"unweighted",constants)
    basis.prepare_targets()
    vectors, _, jets, _, _ = basis.solve(arb(1),[[acb(1)],[acb(0,1)]])
    jet_factor = 1+z.real**2+4*z.real*constants[1]+4*constants[2]
    pi = replay.pi
    half = arb(1)/4
    first_T = 2*pi
    first_zero = heights[0]
    first_sphere_T = (first_zero**2-half).sqrt()
    p = 4
    # The sign of theta'(T) is the sign of
    # -p(L(T)-n) - (H(T) - 2p a1)/T, where H=(p+1)(2p a(T)+b).
    # Its derivative is negative for every T >= first_sphere_T,
    # since log(T/(2pi)) increases and the positive correction decreases.
    a1 = arb(".059")
    b = a1+arb(1)/150
    error_slope = (p+1)*2*p*a1
    error_at_first = (p+1)*(2*p*(arb("2.067")+a1*first_sphere_T.log())+b)
    correction = error_at_first-2*p*a1-error_slope
    assert correction > error_slope/2
    assert p*(first_sphere_T/(2*pi)).log()/(2*pi) > correction/first_sphere_T**2
    # Check the initial no-zero interval directly, where the derivative
    # argument need not apply.
    samples = [first_T+j*(first_sphere_T-first_T)/256 for j in range(257)]
    assert all(score(a.union(b),0,jets[0]) > replay.eps for a,b in zip(samples,samples[1:]))

    product, support = acb(1), arb(0)
    for k,(current,following) in enumerate(zip(heights,heights[1:]),1):
        product *= (pi*z/(2*current)).cos()
        support += pi/(2*current)
        target = 1/product
        jet = jet_factor*sum(abs(target.real*a+target.imag*b)
                             for a,b in zip(vectors[0],vectors[1]))
        Tleft = (current**2-half).sqrt()
        Tright = (following**2-half).sqrt()
        assert Tleft < current < Tright
        for a,b,n in ((Tleft,current,k-1),(current,Tright,k)):
            at_a, at_b = score(a,n,jet),score(b,n,jet)
            if at_a < replay.eps:
                cutoff = (a**2+half).sqrt()
                return dict(case=index,K=k,cutoff_infimum=cutoff,attained=True,A_cos=1+support,
                            head_boundary_count=n,score_at_left=at_a,score_at_right=at_b)
            assert at_a > replay.eps
            if at_b > replay.eps:
                continue
            assert at_b < replay.eps
            lo, hi = a.upper(), b.lower()
            assert score(lo,n,jet) > replay.eps and score(hi,n,jet) < replay.eps
            while hi-lo > arb("1e-11"):
                mid = (lo+hi)/2
                if score(mid,n,jet) < replay.eps:
                    hi = mid
                elif score(mid,n,jet) > replay.eps:
                    lo = mid
                else:
                    raise ArithmeticError("threshold requires more zero digits")
            return dict(case=index,K=k,cutoff_infimum=(lo.union(hi)**2+half).sqrt(),
                        attained=False,A_cos=1+support,head_boundary_count=n,
                        score_at_left=score(lo,n,jet),score_at_right=score(hi,n,jet))
    raise ArithmeticError("The isolated list ends before the continuous threshold")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prec",type=int,required=True)
    parser.add_argument("--limit",type=int,default=26000)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    replay.initial_state(args.prec)
    constants = replay.jet_constants()
    heights = isolation(args.limit,replay.isolated(1069),args.prec//3)
    args.output.with_suffix(".zeros.json").write_text(json.dumps(replay.encode(heights)))
    result = [first_threshold(i,heights,constants) for i in (1,2,3)]
    for row in result:
        replay.print_row("C2 continuous",row)
    args.output.write_text(json.dumps(replay.encode(result),indent=2)+"\n")


if __name__ == "__main__":
    main()
