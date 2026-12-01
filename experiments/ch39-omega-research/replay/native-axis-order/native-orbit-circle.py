"""Certify the two orbit identifications and the large-sample variation distance."""

from pathlib import Path
from runpy import run_path
import sys


def verify(replay):
    from flint import acb, arb, arb_series, ctx

    gate = run_path(str(Path(__file__).with_name("native-axis-frame.py")))["gate"]
    center, cosine = (0, 1, 1, 0), (0, -1, 1, 0)
    forward, reverse = (1, 0, 0, 1), (1, 0, 0, -1)
    basis = (center, cosine, forward)
    assert tuple(gate(55, gate(1, p)) for p in basis) == (
        center, tuple(-x for x in cosine), forward)
    assert tuple(gate(5, p) for p in basis) == (center, reverse, cosine)
    terms = 24
    ctx.prec, ctx.cap = 850, 2*terms+3
    z = arb_series([0, 1], prec=ctx.cap)
    xi = run_path(str(replay / "ch39-six-of-seven-arrival-times.py"))["xi"]
    coefficients = xi(z+arb(1)/2).log()
    rate = 1/coefficients[2].sqrt()
    first = acb.zeta_zeros(1, 1)[0].imag
    largest_argument = arb.pi()*rate/(4*first)
    assert 0 < largest_argument < 1
    reading = (1-2/(z.exp()+(-z).exp()))/2
    partial = arb(0)
    for j in range(1, terms+1):
        power_sum = (-1)**j*(j+1)*coefficients[2*j+2]
        partial += reading[2*j] * (arb.pi()/4)**(2*j) * rate**(2*j+2) * power_sum
    error = largest_argument**(2*terms+2)/(2*arb(1).cos()*(1-largest_argument**2))
    distance = partial + arb(0, error)
    assert arb("0.0102968735575984499630") < distance < arb("0.0102968735575984499635")
    print("native chronological normalizations (1,55) and (5)")
    print("complete-spectrum orbit variation", distance.str(32), "tail bound", error.str(5))


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
