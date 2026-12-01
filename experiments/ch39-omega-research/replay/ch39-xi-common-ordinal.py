"""Certify cell agreement for independent readers of one inverse-square zeta ordinal."""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_series, ctx


def exact_floor(x):
    floor = x.floor().unique_fmpz()
    assert floor is not None
    return int(floor)


def agreement_bounds(weights, cells):
    capacity = arb(1)/cells
    assert weights[-1] < capacity
    upper, row_upper = arb(1), arb(1)
    for weight in weights:
        if weight < capacity:
            break
        assert weight > capacity
        full = exact_floor(cells*weight)
        remainder = weight-full*capacity
        upper += capacity-weight
        row_upper += (full*capacity**2+remainder**2)/weight-weight
    return upper, row_upper


def counting_terms(height):
    # Hasanalizade, Shen and Wong, arXiv:2107.06506, Corollary 1.2, T >= e.
    main = height/(2*arb.pi())*((height/(2*arb.pi())).log()-1)
    error = arb(".1038")*height.log()+arb(".2573")*height.log().log()+arb("9.3675")
    return main, error


def pack_remainders(cells, weights, dyadic_lower):
    scaled = [cells*w for w in weights]
    assert scaled[-1] < 1
    full = [exact_floor(x) for x in scaled]
    slots = [arb(1) for _ in range(cells-sum(full))]
    assert dyadic_lower > 4*len(slots)
    pieces = sorted((x-k for x,k in zip(scaled,full,strict=True)), key=float, reverse=True)
    for piece in pieces:
        # Only a candidate choice uses midpoints. The actual capacity comparison is rigorous.
        dest = max(range(len(slots)),key=lambda j:float(slots[j]))
        assert slots[dest] >= piece
        slots[dest] -= piece


def certify(directory):
    family = run_path(str(directory/"ch39-six-of-seven-arrival-times.py"))
    ctx.prec,ctx.cap = 192,3
    z = family["xi"](arb_series([arb(1)/2,1],prec=3))
    mass = z[2]/z[0]
    heights = [zero.imag for zero in acb.zeta_zeros(1,300)]
    weights = [1/(mass*h*h) for h in heights]
    assert heights[-1] > 500
    base = arb(500)
    low, low_error = counting_terms(base)
    high, high_error = counting_terms(2*base)
    dyadic_lower = high-low-low_error-high_error
    # The main difference derivative increases. The positive error derivatives decrease.
    assert (2*base/arb.pi()).log()/(2*arb.pi()) > arb(1)/2
    assert (2*arb(".1038")+2*arb(".2573")/base.log())/base < arb(".01")
    print("dyadic count lower at height 500",dyadic_lower.str(15))

    rates = [arb(2)/5,4-(arb(66)/5).sqrt()]
    first = (186,246)
    for cells in range(2,513,2):
        upper,row_upper = agreement_bounds(weights,cells)
        if cells <= max(first):
            pack_remainders(cells,weights,dyadic_lower)
        for rate,threshold in zip(rates,first,strict=True):
            target = rate+(1-rate)/cells
            if cells < threshold:
                assert row_upper > target
            else:
                assert row_upper < target
            if cells == threshold:
                print("first exclusion",cells,row_upper.str(17),target.str(17))
    # For larger M the simple upper bound decreases; the target exceeds the locking rate.
    assert agreement_bounds(weights,512)[0] < min(rates)
    zeta_half = (arb(1)/2).zeta()
    assert arb("1.46") < -zeta_half < arb("1.461")
    assert arb(".97356") < -2*zeta_half/3 < arb(".97358")


if __name__ == "__main__":
    certify(Path(__file__).resolve().parent)
