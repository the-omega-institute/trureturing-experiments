"""Interval test of the two lowest reference atoms under bounded dilation."""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_series, ctx


def certify(replay_dir):
    limit = 1000
    ctx.prec = 96
    first, second = (z.imag for z in acb.zeta_zeros(1, 2))
    cutoff = limit * second
    heights = []
    while not heights or not heights[-1] > cutoff:
        heights.extend(z.imag for z in acb.zeta_zeros(len(heights) + 1, 512))
    assert all(a < b for a, b in zip(heights, heights[1:]))
    ratio = second / first
    min_gap = None
    closest = None
    next_index = 1
    candidates = 0
    for index, height in enumerate(heights[1:], 2):
        if height > limit * first:
            assert height > limit * (first + arb("1e-8"))
            break
        assert height < limit * first
        candidates += 1
        target = height * ratio
        while heights[next_index] < target:
            next_index += 1
        assert heights[next_index-1] < target < heights[next_index]
        for j in (next_index - 1, next_index):
            gap = abs(heights[j]-target)
            assert gap > arb("0.00003563")
            if min_gap is None or gap < min_gap:
                min_gap, closest = gap, (index,j+1)
            elif not gap > min_gap:
                raise ArithmeticError("minimum is not isolated")
    assert candidates == 15114 and closest == (3388, 5405)
    assert min_gap < arb("0.00003564")
    assert limit * (1+ratio) * arb("1e-8") < min_gap
    print("certified height count, candidates above unit scale",len(heights),candidates)
    print("closest indices and distance",closest,min_gap.str(15))

    flavor = run_path(str(replay_dir / "ch39-chiral-neutral-flavor-phase.py"))
    ctx.prec, ctx.cap = 140, 3
    s = arb_series([arb(1)/2, 1], prec=3)
    xi = s*(s-1)/2*(-s*arb.pi().log()/2).exp()*(s/2).gamma()*s.zeta()
    first_weight = 1/(first**2*(xi[2]/xi[0]))
    frequency = flavor["geom"]["b"]-flavor["geom"]["a"]
    cosine = arb(816)/arb(667443).sqrt()*(frequency*first).cos()
    phase = acb(0,cosine.acos()/3).exp()
    ub = flavor["reference_readout"]()(phase)[2]
    contribution = first_weight * ub**2
    assert contribution > arb(".003733")**2
    assert arb(".21663") < first_weight < arb(".21664")
    assert arb(".00005887") < contribution < arb(".00005888")
    assert arb(816)**2 < 667443
    print("first atom, ub contribution and window ceiling",first_weight.str(15),
          contribution.str(15),(arb(".003733")**2).str(15))


if __name__ == "__main__":
    certify(Path(__file__).parent)
