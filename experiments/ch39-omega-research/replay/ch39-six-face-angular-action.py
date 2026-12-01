"""Certify restrictions on angular Boltzmann actions in the calibrated six-face model."""

from pathlib import Path
from runpy import run_path

from flint import arb, arb_series, ctx

reference = run_path(str(Path(__file__).with_name("ch39-six-face-flavor-degree.py")))
ctx.prec, ctx.cap = 160, 3
up_error = arb(reference["u_err"])
charm_error = arb(reference["b_err"])
up_ceiling = arb(".003733")**2
cp_floor = arb(".00003079")


def probability(row, angle):
    """Evaluate a degree-three cosine series stored as four Toeplitz diagonals."""
    a, b, c, d = (arb(value) for value in row[:4])
    x = angle.cos()
    return ((8*d*x + 4*c)*x + 2*b - 6*d)*x + a - 2*c


def up(angle):
    return probability(reference["U"], angle)


def charm(angle):
    return probability(reference["B"], angle)


def cp(angle):
    return reference["cp"](reference["C"]*angle.cos())


def dual(angle, multiplier):
    return cp(angle) - multiplier*(up(angle) - up_error - up_ceiling)


def certify_prefix(f, length, count):
    """Prove that every nonempty initial subinterval has negative integral."""
    step = length/count
    radius = step/2
    upper = arb(0)
    for i in range(count):
        midpoint = (2*i + 1)*radius
        interval = arb_series([midpoint + arb(0, radius), 1], prec=3)
        whole = f(interval)
        value = f(midpoint)
        point_upper = value + radius*whole[1].abs_upper()
        if not point_upper < 0:
            assert upper + step*point_upper < 0
        # The midpoint rule cancels the first derivative. whole[2] bounds f''/2.
        upper += step*(value + radius**2*whole[2].abs_upper()/3)
        assert upper < 0


def certify_pointwise(f, length, count):
    radius = length/(2*count)
    for i in range(count):
        midpoint = (2*i + 1)*radius
        variable = arb_series([midpoint + arb(0, radius), 1], prec=2)
        assert f(midpoint) + radius*f(variable)[1].abs_upper() < 0


def arc_mean(f, centre, half_width, count):
    radius = half_width/count
    total = arb(0)
    for i in range(count):
        midpoint = centre - half_width + (2*i + 1)*radius
        variable = arb_series([midpoint + arb(0, radius), 1], prec=3)
        radius_bound = radius**2*f(variable)[2].abs_upper()/3
        total += f(midpoint) + arb(0, radius_bound)
    return total/count


def check_centred_mixtures():
    multiplier = arb(67)/50
    arc_bound = arb(".0000285170")
    point_bound = arb(".0000311860")
    certify_prefix(lambda t: dual(t, multiplier) - arc_bound, arb.pi(), 8192)
    certify_pointwise(lambda t: dual(t, multiplier) - point_bound, arb.pi(), 8192)
    required = (cp_floor - arc_bound)/(point_bound - arc_bound)
    assert required > arb(".85162")
    print("lower bound on weight outside the centred component", required.str(13))


def check_displacements():
    limit = arb(".14526")
    multiplier = arb(".73018")

    def surplus(t):
        return dual(t, multiplier) - cp_floor

    certify_pointwise(surplus, limit, 1024)
    certify_prefix(surplus, arb.pi() + limit, 32768)
    certify_prefix(lambda t: (surplus(limit + t) + surplus(limit - t))/2, limit, 4096)
    weight = arb(".96247")
    for name, f, error, low, high in (
        ("up probability", up, up_error, arb(".003731")**2, up_ceiling),
        ("charm probability", charm, charm_error, arb(".04182")**2, arb(".04184")**2),
        ("signed CP", cp, arb(0), cp_floor, arb(".00003081")),
    ):
        centred = arc_mean(f, arb(0), arb(".4110052"), 1024)
        displaced = arc_mean(f, arb(".14527"), arb(".00001"), 4)
        value = weight*displaced + (1 - weight)*centred + arb(0, error)
        assert low < value < high
        print("two-arc mixture", name, value.str(14))


def check_shifted_cosine():
    concentration = arb(1556)
    offset = arb(59)/400
    samples = 4096
    width = arb(1)/100
    alias = 2*(concentration*(width.cosh() - 1)).exp()/((samples*width).exp() - 1)
    for row in (reference["U"], reference["B"]):
        strip_bound = arb(row[0]) + 2*sum(arb(abs(row[k]))*(k*width).cosh() for k in (1, 2, 3))
        assert strip_bound < 1
    normalization = arb(0)
    totals = [arb(0) for _ in range(3)]
    for i in range(samples):
        phase = 2*i*arb.pi()/samples
        weight = (concentration*((phase - offset).cos() - 1)).exp()
        normalization += weight
        for k, f in enumerate((up, charm, cp)):
            totals[k] += weight*f(phase)
    normalization = normalization/samples + arb(0, alias)
    assert normalization > 0
    for k, (name, bound, error, low, high) in enumerate((
        ("up probability", 1, up_error, arb(".003731")**2, up_ceiling),
        ("charm probability", 1, charm_error, arb(".04182")**2, arb(".04184")**2),
        ("signed CP", arb(".00029"), arb(0), cp_floor, arb(".00003081")),
    )):
        value = (totals[k]/samples + arb(0, alias*bound))/normalization + arb(0, error)
        assert low < value < high
        print("shifted cosine", name, value.str(14))


if __name__ == "__main__":
    check_centred_mixtures()
    check_displacements()
    check_shifted_cosine()
