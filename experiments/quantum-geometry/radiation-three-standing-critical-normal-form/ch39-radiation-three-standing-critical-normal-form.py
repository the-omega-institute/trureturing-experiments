"""Verify the two transverse quadratic frequencies at the mixed critical ray."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

CRITICAL_SHA = "b8fa32882b910738b162d6117015fb958e1ce12abdfbe4317d33d554ef00e2a0"
SEED_SHA = "a68c4068ffc0e110de7aef518abfc1128fec58d4ae439abddaebdcc46ef26826"


def quadratic_blocks(critical, root, quartic):
    interval = critical["Interval"]
    differentiate = critical["polynomial_derivative"]
    evaluate = critical["polynomial_value"]
    polynomial = critical["scaled_polynomial"](quartic)
    s, w1, a3, w3 = root
    ray = [interval(1), w1, interval(0), interval(0), a3, w3]
    # In (a_1,w_1,...), all canonical pairs have the same positive
    # Poisson factor. Complete the critical position direction by e_w1.
    # The transverse lift of u has correction omega(u,ray)e_w1.
    directions = [[interval(int(a == b)) for a in range(6)] for b in (4, 5, 2, 3)]
    directions[0][1] = ray[5]
    directions[1][1] = -ray[4]
    # Common omitted scaling constants cancel in the frequency ratio.
    hessian = [[evaluate(differentiate(differentiate(polynomial, i+1), j+1),
                          [s,*ray])/2 for j in range(6)] for i in range(6)]
    blocks = []
    for start in (0, 2):
        matrix = [[sum(directions[i][k]*hessian[k][l]*directions[j][l]
                           for k,l in product(range(6), repeat=2))
                   for j in (start, start+1)] for i in (start,start+1)]
        determinant = matrix[0][0]*matrix[1][1]-matrix[0][1]*matrix[1][0]
        assert matrix[0][0].low > 0 and determinant.low > 0
        blocks.append(determinant)
    return blocks


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    for key,name in (("two","radiation-two-standing-drift"),
                     ("three","radiation-three-standing-threshold-obstruction"),
                     ("critical","radiation-three-standing-critical-geometry")):
        parser.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    parser.add_argument("--critical-seeds",type=Path,
                        default=sibling/"radiation-three-standing-critical-geometry/critical-seeds.json")
    args = parser.parse_args()
    assert sha256(args.critical.read_bytes()).hexdigest()==CRITICAL_SHA
    assert sha256(args.critical_seeds.read_bytes()).hexdigest()==SEED_SHA
    critical = run_path(str(args.critical))
    for key in ("two","three"):
        assert sha256(getattr(args,key).read_bytes()).hexdigest()==critical[key.upper()+"_SHA"]
    two,three = (run_path(str(getattr(args,key))) for key in ("two","three"))
    _,quartic = three["tables"](two["FourierPolynomial"],two["interpolate"])
    source = json.loads(args.critical_seeds.read_text())
    root = critical["root_enclosure"](critical["scaled_polynomial"](quartic),source)
    odd,even = quadratic_blocks(critical,root,quartic)
    quotient = odd/even
    if quotient.high < 1:
        quotient = even/odd
        label = "even/odd"
    else:
        label = "odd/even"
    assert quotient.low > Q(8,5)**2 and quotient.high < Q(5,3)**2
    # All |m_1|+|m_2|<=5 resonances are excluded by this open interval.
    candidates = {Q(a,b) for a in range(1,6) for b in range(1,6) if a+b<=5}
    assert all(x<=Q(8,5) or x>=Q(5,3) for x in candidates)
    print("squared transverse frequency ratio",label,float(quotient.low),float(quotient.high))
    print("certified interval (8/5,5/3) for the larger/smaller frequency ratio")
    print("all nonzero integer combinations through weight five are nonresonant")


if __name__ == "__main__":
    main()
