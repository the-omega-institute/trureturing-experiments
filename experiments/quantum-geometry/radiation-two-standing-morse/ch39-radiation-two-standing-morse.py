"""Certify the projective Morse signature at the two-standing radiation threshold."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from pathlib import Path
from runpy import run_path


TWO_SHA = "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"
SINGLE_SHA = "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526"
CRITICAL_SHA = "9b01465e8178c362242cc8c0a07143402d19ffc42fc4709e4d2ff64a0cc7265b"


def check_interval(interval, lower, upper, label):
    assert Q(lower) < interval.lower <= interval.upper < Q(upper)
    print(f"{label} in ({lower}, {upper})")


def polynomial_interval(terms, arguments, interval_point):
    result = interval_point(0)
    for exponents, coefficient in terms:
        value = interval_point(coefficient)
        for argument, exponent in zip(arguments, exponents):
            for _ in range(exponent):
                value = value * argument
        result = result + value
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    adjacent = Path(__file__).resolve().parent.parent
    parser.add_argument("--two", type=Path, default=adjacent/
        "radiation-two-standing-drift/ch39-radiation-two-standing-drift.py")
    parser.add_argument("--single", type=Path, default=adjacent/
        "radiation-single-standing-quartic/ch39-radiation-single-standing-quartic.py")
    parser.add_argument("--critical", type=Path, default=adjacent/
        "radiation-standing-critical/ch39-radiation-standing-critical.py")
    args = parser.parse_args()
    for source, digest in ((args.two, TWO_SHA), (args.single, SINGLE_SHA),
                           (args.critical, CRITICAL_SHA)):
        assert sha256(source.read_bytes()).hexdigest() == digest
    two, single, critical = map(lambda path: run_path(str(path)),
                                (args.two,args.single,args.critical))
    point = critical["Interval"].point
    # The first positive discriminant root is unique in this Sturm isolator.
    with redirect_stdout(StringIO()):
        single["check_sturm"]()
        discriminant = single["discriminant"]()
        quartic = two["tables"]()
    zeta = critical["bisect"](discriminant,critical["BRACKETS"][0],
                              single["evaluate"])
    single_coefficients = [critical["horner"](row,zeta) for row in single["ROWS"]]
    slope, transverse, complement = critical["enclose_double_direction"](single_coefficients)
    assert transverse.lower > 0 and complement.upper < 0
    X = zeta / point(4)

    # The bidegree-(2,2) mixed polynomial gives x^T M(X,r) x, where
    # x=(A_1,W_1), A_2=1 and W_2=r.
    mixed = []
    for i in range(3):
        terms = [((monomial[3], monomial[4]), value)
                 for monomial, value in quartic.items()
                 if monomial[0] + monomial[1] == 2 and monomial[1] == i]
        mixed.append(polynomial_interval(terms, (slope,X),point))
    m11, twice_m12, m22 = mixed
    m12 = twice_m12 / point(2)
    determinant = m11*m22-m12*m12

    second_r = -point(2)*transverse / point(746496)
    # The source single-mode rows are those of -746496 f_Y(1,r).
    dY_terms = [((j,i-1), value*i)
                for j,row in enumerate(single["ROWS"])
                for i,value in enumerate(row) if i]
    first_Y = -polynomial_interval(dY_terms, (slope,zeta),point)/point(746496)
    first_X = point(4)*first_Y

    check_interval(zeta,"0.1098214967304","0.1098214967305","single threshold")
    check_interval(slope,"1.3567394332200","1.3567394332201","critical slope")
    check_interval(m11,"-0.01528","-0.01527","M11")
    check_interval(twice_m12,"0.02876","0.02877","2 M12")
    check_interval(m22,"-0.01994","-0.01993","M22")
    check_interval(determinant,"0.000097","0.000098","det M")
    check_interval(second_r,"-0.0451","-0.0450","projective r Hessian")
    check_interval(first_Y,"0.06724","0.06725","single threshold derivative")
    check_interval(first_X,"0.26896","0.26900","coupled critical value derivative")
    assert m11.upper < 0 and determinant.lower > 0 and second_r.upper < 0
    assert first_X.lower > 0
    print("three negative transverse Hessian directions and positive unfolding certified")


if __name__ == "__main__":
    main()
