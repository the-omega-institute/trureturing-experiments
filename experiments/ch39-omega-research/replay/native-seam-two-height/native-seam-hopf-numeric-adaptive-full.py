"""Certify the 0.675 epsilon full-range numerical decoder."""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
ZERO_REFERENCES = (
    (0, 47, (-40, 30, 4)),
    (48, 52, (-7986, 5963, 812)),
    (53, 55, (-8013, 5932, 781)),
    (56, 143, (-8000, 5949, 777)),
    (144, 183, (-8013, 5932, 781)),
    (184, 310, (-8000, 5949, 777)),
    (311, 320, (-7986, 5970, 759)),
    (321, 326, (-7986, 5963, 812)),
    (327, 329, (-40, 30, 4)),
)


def main():
    ctx.prec = 160
    source = run_path(str(ROOT / "native-seam-hopf-numeric-full-range.py"))
    chi = 1-2*arb(-2).exp()
    upper = arb.pi()/4
    lower = upper-arb(".132")
    cutoff = chi.acos()
    buffer_bound = arb(".033")
    coefficient = arb(".675")
    assert arb(".9")-arb(".8") > 2*coefficient*buffer_bound
    assert arb(".6") > 2*coefficient*buffer_bound
    sine_factor = 2-8*buffer_bound**2/6
    assert arb(2).sqrt()*sine_factor > 2*coefficient
    assert set(index for lo, hi, _ in ZERO_REFERENCES for index in range(lo, hi+1)) == set(range(330))

    for branch, default in source["REFERENCES"].items():
        for index in range(330):
            reference = default if branch != "0" else next(
                ref for lo, hi, ref in ZERO_REFERENCES if lo <= index <= hi
            )
            left, right = arb(index)/10000, arb(index+1)/10000
            lo, hi = lower+2*left, upper-2*left
            values = source["candidates"](branch, reference, lo, hi, cutoff)
            assert all(value > -chi for _, value in values)
            for (name1, value1), (name2, value2) in combinations(values, 2):
                if source["common_center"](name1, name2):
                    continue
                assert (value1-value2).abs_lower() > 2*coefficient*right

            norm = arb(sum(c*c for c in reference)).sqrt()

            def derivative_guard(p, q, end):
                start_derivative = -p*lo.sin()+q*lo.cos()
                end_derivative = -p*end.sin()+q*end.cos()
                derivative_floor = arb(".009")
                assert (start_derivative > derivative_floor and end_derivative > derivative_floor
                        or start_derivative < -derivative_floor and end_derivative < -derivative_floor)

            # The possibly arbitrary first report on a -A label is always
            # inverted from the second read, even in the -A report class.
            invalid_end = hi if branch == "-A" else hi.min(cutoff)
            if not lo > invalid_end:
                for k, sign in product((1, 2), (-1, 1)):
                    derivative_guard(-arb(reference[0])/norm, sign*arb(reference[k])/norm,
                                     invalid_end)
            if branch == "0":
                for sign_j, sign_k, swap in product((-1, 1), (-1, 1), (False, True)):
                    p = sign_j*arb(reference[1])/norm
                    q = sign_k*arb(reference[2])/norm
                    derivative_guard(q if swap else p, p if swap else q, hi)
                assert (arb(2).sqrt()*abs(reference[1]-reference[2])/norm*sine_factor
                        > 2*coefficient)
    print("All 2310 buffered report classes certify signed-overlap noise 0.675 epsilon.")
    print("Angle inversion uses derivative magnitude greater than .009 in 2 theta.")


if __name__ == "__main__":
    main()
