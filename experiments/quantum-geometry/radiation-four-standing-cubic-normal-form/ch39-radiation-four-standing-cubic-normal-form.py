"""Enclose the transverse frequencies of the exact four-standing critical ray."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

THRESHOLD_SHA = "4304504eaa910c854f00a43270a05dcdf1affd38f259d38a707739eddb479925"
ROOT_SHA = "0939f08b81c173e1b941a05aefcac226ae9e781f43a30937889d4ea3de96645a"


def multiply(left, right):
    return [[sum(x*y for x,y in zip(row,column,strict=True)) for column in zip(*right)]
            for row in left]


def frequency_polynomial(iv, threshold, critical, root, quartic):
    """Return coefficients of the characteristic cubic in squared frequencies."""
    derivative=critical["polynomial_derivative"]
    evaluate=critical["polynomial_value"]
    polynomial=threshold["scaled_polynomial"](quartic)
    s,*tail=root
    ray=[iv(1),*tail]
    # e_W1 pairs to one with the ray. Lift the remaining six coordinate
    # vectors to its joint symplectic complement without disturbing their pairings.
    basis=[[iv(int(i==j)) for i in range(8)] for j in range(2,8)]
    for j,vector in enumerate(basis,2):
        vector[1] = ray[j+1] if j%2==0 else -ray[j-1]
    hessian=[[evaluate(derivative(derivative(polynomial,i+1),j+1),[s,*ray])/2
              for j in range(8)] for i in range(8)]
    block=multiply(multiply(basis,hessian),list(zip(*basis)))
    assert critical["interval_ldl"](block)>0
    hamiltonian=[[(1 if i%2==0 else -1)*value for value in block[i^1]]
                 for i in range(6)]
    squared=[[-v for v in row] for row in multiply(hamiltonian,hamiltonian)]
    fourth=multiply(squared,squared)
    sixth=multiply(fourth,squared)
    traces=[sum(matrix[i][i] for i in range(6))/2 for matrix in (squared,fourth,sixth)]
    first,second,third=traces
    return [-(first**3-3*first*second+2*third)/6,(first**2-second)/2,-first,iv(1)]


def check_frequencies(iv, coefficients):
    intervals = (
        (Q("0.1006565543824076887"), Q("0.1006565543824076888")),
        (Q("0.2256256295050611598"), Q("0.2256256295050611600")),
        (Q("0.3200623918590992441"), Q("0.3200623918590992443")),
    )

    def evaluate(argument):
        acc = iv(0)
        for coefficient in reversed(coefficients):
            acc = acc * argument + coefficient
        return acc

    for index, (low, high) in enumerate(intervals):
        left, right = evaluate(low**2), evaluate(high**2)
        sign = (-1)**(index+1)
        assert (sign*left).low > 0 and (-sign*right).low > 0

    gaps = []
    for combination in product(range(-8, 9), repeat=3):
        if not 0 < sum(abs(step) for step in combination) <= 8:
            continue
        result = sum(step*iv(*bounds) for step,bounds in zip(combination,intervals,strict=True))
        lower = max(result.low, -result.high)
        assert lower > Q(1, 1000)
        gaps.append(lower)
    print("frequency enclosures", [[float(v) for v in pair] for pair in intervals])
    print(len(gaps), "signed integer gaps through order 8, minimum lower bound", float(min(gaps)))


def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    schemas={
        "threshold":"radiation-four-standing-threshold",
        "two":"radiation-two-standing-drift",
        "critical":"radiation-three-standing-critical-geometry",
    }
    for key,name in schemas.items():
        parser.add_argument("--"+key,type=Path,default=sibling/name/f"ch39-{name}.py")
    parser.add_argument("--root-seed",type=Path,default=sibling/schemas["threshold"]/"root-seed.json")
    args=parser.parse_args()
    assert sha256(args.threshold.read_bytes()).hexdigest()==THRESHOLD_SHA
    threshold=run_path(str(args.threshold))
    for key in ("two","critical"):
        assert sha256(getattr(args,key).read_bytes()).hexdigest()==threshold["PINS"][key][1]
    assert sha256(args.root_seed.read_bytes()).hexdigest()==ROOT_SHA
    two,critical=(run_path(str(getattr(args,key))) for key in ("two","critical"))
    _,quartic=threshold["tables"](two["FourierPolynomial"],two["interpolate"])
    root=threshold["root_enclosure"](threshold["scaled_polynomial"](quartic),
                                    loads(args.root_seed.read_bytes()),critical)
    iv=critical["Interval"]
    coefficients=frequency_polynomial(iv,threshold,critical,root,quartic)
    check_frequencies(iv,coefficients)


if __name__=="__main__":
    main()
