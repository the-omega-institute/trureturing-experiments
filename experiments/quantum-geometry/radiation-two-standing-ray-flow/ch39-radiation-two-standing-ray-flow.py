"""Exact pole and logarithmic rotation checks for the coupled radiation rays."""
from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from itertools import product
from pathlib import Path
from runpy import run_path

TWO_SHA = "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"
SINGLE_SHA = "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526"
CRITICAL_SHA = "9b01465e8178c362242cc8c0a07143402d19ffc42fc4709e4d2ff64a0cc7265b"


def check(value, low, high, label):
    assert Q(low) < value.lower <= value.upper < Q(high)
    print(f"{label}: ({low}, {high})")


def power(interval, exponent, point):
    result = point(1)
    for _ in range(exponent):
        result = result*interval
    return result


def certify_global_mixed_disjunction(two, quartic, X):
    """Extend the pinned mixed-block signs to the exact example reading."""
    left, right, mixed = two["scaled_blocks"](quartic)
    determinant = defaultdict(Q)
    two["accumulate_product"](determinant, left, right, 4)
    two["accumulate_product"](determinant, mixed, mixed, -1)
    smax = Q("0.40707566")
    assert smax**4 > X
    intervals = ((Q(-1), Q(1)), (Q(-1), Q(1)), (Q(0), smax))
    mixed_degrees, determinant_degrees = (2, 2, 12), (4, 4, 24)
    expected = ((1,0,0), (63,53,14), (6,7,7), (257,170,17))
    for index, (left_axis, right_axis) in enumerate(product((0,1), (2,3))):
        mixed_chart = two["product_chart"](mixed, left_axis, right_axis)
        det_chart = two["product_chart"](determinant, left_axis, right_axis)
        mixed_coefficients = two["bernstein_box"](mixed_chart, intervals, mixed_degrees)
        det_coefficients = two["bernstein_box"](det_chart, intervals, determinant_degrees)
        result = two["certify_disjunction"](
            mixed_coefficients, det_coefficients, mixed_degrees, determinant_degrees)
        assert result == expected[index]
        print("Global mixed chart", left_axis, right_axis,
              "M<=0 leaves, D>0 leaves, max depth", result)


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument("--two", type=Path, default=sibling/
        "radiation-two-standing-drift/ch39-radiation-two-standing-drift.py")
    parser.add_argument("--single", type=Path, default=sibling/
        "radiation-single-standing-quartic/ch39-radiation-single-standing-quartic.py")
    parser.add_argument("--critical", type=Path, default=sibling/
        "radiation-standing-critical/ch39-radiation-standing-critical.py")
    args = parser.parse_args()
    for source,digest in ((args.two,TWO_SHA),(args.single,SINGLE_SHA),
                          (args.critical,CRITICAL_SHA)):
        assert sha256(source.read_bytes()).hexdigest()==digest
    two,single,critical = (run_path(str(p)) for p in (args.two,args.single,args.critical))
    point = critical["Interval"].point
    X=Q("0.02746")
    Y=4*X
    with redirect_stdout(StringIO()):
        quartic=two["tables"]()
        single["check_sturm"]()
    certify_global_mixed_disjunction(two, quartic, X)
    p=single["quartic_at"](Y)
    dp=single["derivative"](p)
    chain=single["sturm"](p)
    root_count=(single["variations_at_infinity"](chain,plus=False)
                -single["variations_at_infinity"](chain,plus=True))
    assert root_count==2
    assert p[-1]>0 and len(chain[-1])==1
    first = single["quartic_at"](X)
    first_chain = single["sturm"](first)
    assert first[-1]>0 and first[0]>0
    assert single["variations_at_infinity"](first_chain,plus=False)==single["variations_at_infinity"](first_chain,plus=True)
    print("exact real pure characteristic root count",root_count)

    def mixed_matrix(r):
        entries=[]
        for i in range(3):
            val=point(0)
            for monomial,coefficient in quartic.items():
                if monomial[0]+monomial[1]==2 and monomial[1]==i:
                    val=val+point(coefficient*X**monomial[4])*power(r,monomial[3],point)
            entries.append(val)
        a,b,c=entries
        determinant=a*c-(b/point(2))*(b/point(2))
        assert a.upper<0 and determinant.lower>0
        return a,b,c,determinant

    for name,bracket,slope_range,flux_range,det_range,rotation_range in (
        ("outgoing",("1.349","1.350"),("1.3494123683","1.3494123684"),
         ("0.00033305","0.00033306"),("0.00009734","0.00009735"),("3510","3511")),
        ("incoming",("1.364","1.365"),("1.3642723996","1.3642723997"),
         ("-0.00033694","-0.00033693"),("0.00009766","0.00009767"),("3441","3442"))
    ):
        root=critical["bisect"](p,bracket,single["evaluate"])
        g=-critical["horner"](dp,root)/point(746496)
        determinant=mixed_matrix(root)[-1]
        check(root,*slope_range,name+" slope")
        check(g,*flux_range,name+" radial derivative")
        check(determinant,*det_range,name+" mixed determinant")
        check(point(4)*determinant/g/g,*rotation_range,name+" log frequency squared")

    # Certify the mixed matrix on the whole interval joining the two roots.
    enclosure=critical["Interval"](Q("1.349"),Q("1.365"))
    a,b,c,det=mixed_matrix(enclosure)
    check(a,"-0.01538","-0.01517","whole slope interval M11")
    check(det,"0.000088","0.000108","whole slope interval determinant")
    print("frozen two-mode radial signs and transverse rotations certified")


if __name__=="__main__":
    main()
