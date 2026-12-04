"""Verify the fixed-start clock domain for the reflected reverse on a pinned band."""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx


def main():
    ctx.prec = 90
    source = Path(__file__).resolve().parent
    geometry = run_path(str(source/"waist-right-loop-correction.py"))
    dot, cross = geometry["dot"], geometry["cross"]
    add, scale = geometry["add"], geometry["scale"]
    cosine_sine = geometry["cosine_sine"]
    a, sin_a = cosine_sine(arb(1)/18)
    b, sin_b = cosine_sine(arb(1)/21)
    start, first, second = (a, 0, sin_a), (1, 0, 0), (b, sin_b, 0)

    def overlaps(parameter):
        c, sin_c = cosine_sine(parameter)
        end = (b*c, sin_b*c, sin_c)
        overlap = dot(start, end)
        total_cosine = (a*b-sin_a*sin_b)*c-(sin_a*b+a*sin_b)*sin_c
        difference_cosine = 2*overlap-total_cosine
        assert 0 < overlap < 1 and -1 < total_cosine < 1 and 0 < difference_cosine < 1
        sum_half_cosine = ((1+total_cosine)/2).sqrt()
        sum_half_sine = ((1-total_cosine)/2).sqrt()
        difference_half_cosine = ((1+difference_cosine)/2).sqrt()
        difference_half_sine = ((1-difference_cosine)/2).sqrt()
        leg_cosines = (
            sum_half_cosine*difference_half_cosine-sum_half_sine*difference_half_sine,
            sum_half_cosine*difference_half_cosine+sum_half_sine*difference_half_sine,
        )
        twice = scale(1/sin_c, add(scale(c, end), scale(-1, second)))
        transverse_twice = cross(end, twice)
        results = {}
        for order, (first_cosine, second_cosine) in enumerate((leg_cosines, leg_cosines[::-1])):
            assert 0 < first_cosine < 1 and 0 < second_cosine < 1
            for mounting in (-1, 1):
                joint = scale(1/(1-overlap**2), add(
                    add(scale(first_cosine-overlap*second_cosine, start),
                        scale(second_cosine-overlap*first_cosine, end)),
                    scale(-mounting*(overlap-total_cosine), cross(start, end)),
                ))
                once = scale(1/(1-second_cosine**2).sqrt(),
                             add(scale(second_cosine, end), scale(-1, joint)))
                transverse_once = cross(end, once)
                assert 0 < abs(dot(start, cross(first, joint)))
                for sign in (-1, 1):
                    values = []
                    for point in (start, first, second, joint, end):
                        radial = scale(dot(end, point), end)
                        tangent = add(scale(dot(twice, point), transverse_once),
                                      scale(dot(transverse_twice, point), once))
                        reflected = add(radial, scale(sign, tangent))
                        values.append(dot(start, reflected))
                    results[order, mounting, sign] = values
        return results

    center, radius = arb(11)/24, arb(1)/1000
    minimum = arb(1)
    cells = 64
    for index in range(cells):
        left = center-radius+2*radius*index/cells
        right = center-radius+2*radius*(index+1)/cells
        for (_, mounting, sign), values in overlaps(left.union(right)).items():
            if sign == -mounting:
                minimum = min(minimum, *(value.lower() for value in values))
    assert minimum > arb(1)/2
    print("Certified all four reflected-reverse clock domains on the pinned band:", minimum)
    for index in range(8):
        left = 1-arb(8-index)/8000
        right = 1-arb(7-index)/8000
        boundary = overlaps(left.union(right))
        assert boundary[1, -1, -1][0] < arb("-0.20")
        assert boundary[1, -1, 1][3] < arb("-0.07")
    print("Certified failure of both reflection signs for the short-first negative mounting near z=1.")
    assert overlaps(arb(829820)/10**6)[1, -1, 1][3] > 0
    assert overlaps(arb(829821)/10**6)[1, -1, 1][3] < 0
    m, probe = arb(39)/377, arb(4)/5
    assert (m+probe)/(1-m*probe) < 1
    assert sin_a > a*sin_b and (a*b)**2 > sin_a
    cosine, sine = cosine_sine(probe)
    assert (arb(71816)/71825*cosine+arb(471)/1105*sine)**2 < arb(1)/2
    print("Bracketed the unique short-first negative mounting cutoff in (0.829820, 0.829821).")


if __name__ == "__main__":
    main()
