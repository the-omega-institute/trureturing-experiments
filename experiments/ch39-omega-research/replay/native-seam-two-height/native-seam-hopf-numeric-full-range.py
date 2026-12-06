"""Certify six adaptive numeric references over the full buffered angle range."""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


REFERENCES = {
    "none": (0, 13, 6),
    "+i": (-11, 21, 11),
    "+A": (-5, 41, 20),
    "-A": (0, 13, 6),
    "+B": (8, 29, 22),
    "-B": (0, 27, 20),
    "0": (-40, 30, 4),
}


def value_range(constant, p, q, lower, upper):
    """Range of a sinusoid on an interval shorter than a quarter turn."""
    if not p and not q:
        return constant
    first = constant+p*lower.cos()+q*lower.sin()
    last = constant+p*upper.cos()+q*upper.sin()
    result = first.union(last)
    low_derivative = -p*lower.sin()+q*lower.cos()
    high_derivative = -p*upper.sin()+q*upper.cos()
    if low_derivative > 0 and high_derivative > 0 or low_derivative < 0 and high_derivative < 0:
        return result
    magnitude = (p*p+q*q).sqrt()
    if low_derivative > 0 and high_derivative < 0:
        return result.union(constant+magnitude)
    if low_derivative < 0 and high_derivative > 0:
        return result.union(constant-magnitude)
    return result.union(constant+magnitude).union(constant-magnitude)


def candidates(branch, reference, lower, upper, cutoff):
    norm = arb(sum(c*c for c in reference)).sqrt()
    i, j, k = (arb(c)/norm for c in reference)
    zero = arb(0)
    values = [("axis -i", -i)]
    invalid_upper = upper if branch == "-A" else cutoff.min(upper)
    if not lower > invalid_upper:
        for index, sign in product((1, 2), (-1, 1)):
            p, q = -i, sign*(j, k)[index-1]
            values.append((("invalid", index, sign), value_range(zero, p, q, lower, invalid_upper)))
    if branch == "+i":
        values.append(("axis +i", i))
    if branch in ("+A", "+B", "-B"):
        sign_i = 1 if branch[0] == "+" else -1
        for index, sign in product((1, 2), (-1, 1)):
            p, q = sign_i*i, sign*(j, k)[index-1]
            if branch[-1] == "B":
                p, q = q, p
            values.append((("numeric", index, sign), value_range(zero, p, q, lower, upper)))
    if branch == "0":
        for index, sign in product((1, 2), (-1, 1)):
            values.append((("axis", index, sign), sign*(j, k)[index-1]))
        for sign_j, sign_k, swap in product((-1, 1), (-1, 1), (False, True)):
            p, q = sign_j*j, sign_k*k
            if swap:
                p, q = q, p
            values.append((("plane", sign_j, sign_k, swap), value_range(zero, p, q, lower, upper)))
    return values


def common_center(left, right):
    return isinstance(left, tuple) and isinstance(right, tuple) and left[0] == right[0] == "plane" and left[:3] == right[:3]


if __name__ == "__main__":
    ctx.prec = 160
    root = Path(__file__).resolve().parent
    prior = run_path(str(root / "native-seam-hopf-numeric-only.py"), run_name="__main__")
    chi = prior["chi"]
    upper_angle = arb.pi()/4
    lower_angle = upper_angle-arb(".132")
    cutoff = chi.acos()
    assert lower_angle < cutoff < upper_angle
    assert lower_angle.sin() > arb(".6") and lower_angle.cos() < arb(".8")
    coefficient = arb(".4")
    assert arb(".9")-arb(".8") > 2*coefficient*arb(".033")
    assert arb(2).sqrt()*(2-8*arb(".033")**2/6) > 2*coefficient
    # For the four diagonal pairs in the x=0 branch, the closest points
    # approach the limiting diagonal from opposite sides.
    plane = REFERENCES["0"]
    norm = arb(sum(c*c for c in plane)).sqrt()
    assert (plane[1]*lower_angle.sin()-plane[2]*lower_angle.cos())/norm > arb(".009")
    assert (plane[1]*upper_angle.cos()-plane[2]*upper_angle.sin())/norm > arb(".009")
    assert arb(2).sqrt()*(plane[1]-plane[2])/norm*(2-8*arb(".033")**2/6) > 2*coefficient
    # Invalid planar inputs need angle inversion from the second read,
    # since their first report may give no information about the slope.
    derivative_floor = arb(".009")
    for branch, reference in REFERENCES.items():
        norm = arb(sum(c*c for c in reference)).sqrt()
        invalid_upper = upper_angle if branch == "-A" else cutoff
        for index, sign in product((1, 2), (-1, 1)):
            p = -arb(reference[0])/norm
            q = sign*arb(reference[index])/norm
            first = -p*lower_angle.sin()+q*lower_angle.cos()
            last = -p*invalid_upper.sin()+q*invalid_upper.cos()
            assert first > derivative_floor and last > derivative_floor or first < -derivative_floor and last < -derivative_floor

    radius = prior["prior"]["prior"]["radius"]
    rho = 4*radius
    assert arb(".131") < rho < arb(".132")
    sharp_limit = 2*chi*(arb.pi()/4-rho).sin()/(arb.pi()/4-2*rho).cos()
    assert arb("1.02280") < sharp_limit < arb("1.02282")
    assert (arb.pi()/4-3*rho/2).cos() > chi
    certified = 0
    for branch, reference in REFERENCES.items():
        for unit in range(330):
            left = arb(unit)/10000
            right = arb(unit+1)/10000
            values = candidates(branch, reference, lower_angle+2*left, upper_angle-2*left, cutoff)
            assert all(value > -chi for _, value in values), (branch, unit)
            for (name1, value1), (name2, value2) in combinations(values, 2):
                if common_center(name1, name2):
                    continue
                assert (value1-value2).abs_lower() > 2*coefficient*right, (branch, unit, name1, name2)
            certified += 1
    assert certified == len(REFERENCES)*330
    print("All seven first-report classes admit a valid numeric second reference at error 0.4 epsilon.")
    print("The full-range three-read upper limiting coefficient is", sharp_limit)
