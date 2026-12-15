"""Exact certificates for the least fixed-length physical budget."""

from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha1, sha256
from math import ceil, floor
import json
from pathlib import Path
import re

INPUTS = Path(__file__).resolve().parent / "inputs"
ETA = Q(1, 2**30)
N = 6_940_592_359
M = 2_107_599_938
K = 617_792_545
SCALE = 2**300
IDENTITY = tuple(int(i % 5 == 0) for i in range(16))
CHART = (1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, -1, -1, 0, 1, 0)


def load(name):
    return json.loads((INPUTS / name).read_bytes())


def table(source, start, end):
    section = source.split(start, 1)[1].split(end, 1)[0]
    return [tuple(Q(x.strip()) for x in re.split(r"[,;]", matrix))
            for matrix in re.findall(r"!!\[([^\]]+)\]", section)]


def transpose(matrix):
    return tuple(matrix[4*column+row] for row in range(4) for column in range(4))


def multiply(left, right):
    return tuple(sum(left[row+i]*right[4*i+column] for i in range(4))
                 for row in (0, 4, 8, 12) for column in range(4))


def native_data(band, jets):
    blob = (INPUTS / "pinned-model.lean").read_bytes()
    assert sha1(f"blob {len(blob)}\0".encode() + blob).hexdigest() == (
        "1036b38aa9d0e29b89bdd8809f5344f7e53e9617"
    )
    model = blob.decode()
    gates = table(model, "private def gateTable", "private theorem gate_eq_table")
    frames = [IDENTITY, *table(model, "def frame :", "/--")]
    pauli = table(model, "def square :", "/--")
    reader = tuple(a+b+c-d for a, b, c, d in zip(
        pauli[2], pauli[7], pauli[6], pauli[5], strict=True))
    assert len(gates) == 64 and len(frames) == 3
    assert all((2*entry).denominator == 1 for gate in gates for entry in gate)
    assert all(multiply(transpose(gate), gate) == IDENTITY for gate in gates)
    assert all(entry.denominator == 1 for entry in reader)
    assert transpose(reader) == reader
    assert multiply(multiply(reader, reader), reader) == tuple(8*x for x in reader)

    double_gates = [tuple(int(2*x) for x in gate) for gate in gates]
    double_frames = [tuple(int(2*x) for x in frame) for frame in frames]
    identity = tuple(2*x for x in IDENTITY)

    def trace(addresses, state=identity):
        rows = []
        for address in addresses:
            product = multiply(double_gates[address], state)
            assert all(x % 2 == 0 for x in product)
            state = tuple(x//2 for x in product)
            matches = [row for row, frame in enumerate(double_frames)
                       if sorted(map(abs, multiply(state, frame))) == [0]*12+[4]*4]
            assert len(matches) == 1
            rows.extend(matches)
        return state, rows

    assert trace([0, 10]) == (identity, [0, 0])
    assert trace([1, 26]) == (identity, [1, 0])
    cluster, rows = trace([11])
    assert rows == [2] and trace([0, 10], cluster) == (cluster, [2, 2])
    assert trace([16], cluster) == (identity, [0])
    end, rows = trace([0, 0, 0]+[8]*band["attachment_repeat"]+[1, 37])
    assert multiply(multiply(transpose(end), reader), end) == tuple(4*x for x in reader)
    suffix = "".join(map(str, rows))
    assert suffix == band["attachment_rows"] and len(rows) == 39
    assert band["clusters"] == [M-1] and rows.count(2) == 1
    assert N == M+2*(band["A_pairs"]+band["F_pairs"])+len(rows)
    assert K == N-3*M
    for degree, jet in jets.items():
        assert suffix[-(degree-1):] in jet[f"degree{degree}_classes"][0]["endings"]
    return rows, double_gates, trace


@dataclass(frozen=True)
class Box:
    lo: int
    hi: int

    @classmethod
    def bounds(cls, lo, hi):
        return cls(floor(lo*SCALE), ceil(hi*SCALE))

    @classmethod
    def point(cls, value):
        return cls.bounds(value, value)

    def __add__(self, other):
        return Box(self.lo+other.lo, self.hi+other.hi)

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+-other

    def __mul__(self, other):
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Box(min(products)//SCALE, -(-max(products)//SCALE))

    def scale(self, factor):
        first, second = sorted((self.lo*factor, self.hi*factor))
        return Box(floor(first), ceil(second))

    def positive_power(self, exponent):
        assert self.lo > 0 and exponent >= 0
        result, power = Box.point(1), self
        while exponent:
            if exponent % 2:
                result = result*power
            exponent //= 2
            if exponent:
                power = power*power
        return result

    def limits(self):
        return Q(self.lo, SCALE), Q(self.hi, SCALE)


def log(value):
    """Log enclosure by the signed atanh series, with a geometric tail."""
    def endpoint(x):
        z = (x-1)/(x+1)
        assert abs(z) <= Q(1, 2)
        total = 2*sum(z**j/j for j in range(1, 128, 2))
        error = 2*abs(z)**129/(129*(1-z*z))
        return total-error, total+error

    lo, hi = value.limits()
    return Box.bounds(endpoint(lo)[0], endpoint(hi)[1])


def interval_units(box, unit):
    lo, hi = box.limits()
    return [floor(lo/unit), ceil(hi/unit)]


def check_remainder_constants():
    """Scalar bounds used in the phase estimate, valid for eta <= 1/100."""
    a = Q(1, 100)
    assert (1-a)*(1-2*a*a) > 0 and 1+4*a < Q(3, 2)
    assert (1-a)*(1-2*a*a) >= 1-Q(3, 2)*a
    assert ((3+5*a)/2+Q(3, 4))/(1-3*a) < 3
    a_max = Q(52, 100)
    b_max = Q(53, 100)
    kappa_max = 1/(2-a)
    assert Q(1, 2)+2*a <= a_max
    assert (kappa_max+a)/(1-kappa_max*a**3) < b_max
    assert Q(13, 4)+2+4*a+a_max**3/(1-a_max*a) < 8
    kappa_tail = 1/(4*(2-a))
    assert 3+kappa_tail+b_max*kappa_max*a < 4
    assert 8*b_max+4*(Q(1, 2)+a/2)+Q(1, 4) < 8
    assert 1+Q(17, 2)*a < 2
    log_error = kappa_max**2*a/(2*(1-kappa_max*a**3))
    assert 8*kappa_max+Q(1, 8)+kappa_tail*(Q(1, 4)+a/2)+log_error+Q(2, 32) < 5
    assert N*(ETA**3/8+Q(8, 5)*ETA**4) < ETA**2
    assert log(Box.point((1-ETA/2)/(1-ETA))).limits()[1] < ETA


def check_native_phase(gates, trace):
    """Check the quartic correction against direct integer gate evolution."""
    seed = (2, 1, 1, -2)
    initial = tuple(a*b for a in seed for b in seed)
    side_factor = (1-ETA/2)/(1-ETA)
    ell = log(Box.point(side_factor))
    checked = 0
    for addresses in ([0, 10]*3, [1, 26]*3, [0, 10]*2+[1, 26]*3):
        state = initial
        prior = log(Box.point(Q(3, 4)))
        _, rows = trace(addresses)
        for index, (address, row) in enumerate(zip(addresses, rows, strict=True)):
            gate = gates[address]
            moved = multiply(multiply(gate, state), transpose(gate))
            pinched = tuple((2**30-1+int(i % 5 == 0))*x for i, x in enumerate(moved))
            state = multiply(pinched, pinched)
            endpoint, _ = trace(addresses[:index+1])
            chart = multiply(endpoint, CHART)
            pulled = multiply(multiply(transpose(chart), state), chart)
            current = log(Box.point(Q(pulled[0]-pulled[5], 2*pulled[1])))
            if index >= 2 and row == rows[index-2]:
                sigma = 1 if row == rows[index-1] else -1
                r_squared = (Q(3, 4)*side_factor**index)**2
                potential = r_squared/(1+r_squared)
                quartic = Q(7*sigma+2, 32)+sigma*potential/32
                correction = sigma*ETA**3/8+quartic*ETA**4
                errors = (current-prior-ell-Box.point(correction)).limits()
                assert max(map(abs, errors)) < 5*ETA**5
                checked += 1
            prior = current
    return checked


def phase_engine(attachment, total_pairs):
    center_factor = Q(1)-ETA
    side_factor = (1-ETA/2)/center_factor
    initial_side_ratio = Box.point(Q(3, 4))*Box.point(center_factor).positive_power(M-1)
    end_side_ratio = initial_side_ratio*Box.point(side_factor).positive_power(2*total_pairs)
    ell = log(Box.point(side_factor))
    h = log(Box.point(Q(4, 3)))
    delta = log(Box.point((1-ETA/2)**2/center_factor))
    baseline = -h+ell.scale(K)+delta.scale(M)
    signs = (1, -1, 0)
    attachment_lag = sum(signs[left]*signs[right]
                         for left, right in zip([0]+attachment, attachment))
    attachment_sides = sum(row != 2 for row in attachment)
    # Five boundary sides are the post-cluster side and two sides from each bulk run.
    boundary_error = (Q(8, 5)*(5+attachment_sides)+4*Q(5, 16)+Q(2, 32))*ETA**4
    bulk_error = 2*total_pairs*5*ETA**5
    error = boundary_error+bulk_error
    assert error < 120*ETA**4

    def baseline_potential(ratio):
        return log(Box.point(1)+ratio*ratio)

    start = baseline_potential(initial_side_ratio)
    end = baseline_potential(end_side_ratio)
    # Integrals of the baseline pure V^2. The two geometric row sums
    # differ from their respective integrals by at most one each.
    ell_lo, ell_hi = ell.limits()
    inv_two_ell = Box.bounds(1/(2*ell_hi), 1/(2*ell_lo))

    def phase(f_pairs):
        a_pairs = total_pairs-f_pairs
        assert min(a_pairs, f_pairs) >= 2
        split_ratio = initial_side_ratio*Box.point(side_factor).positive_power(2*a_pairs)
        split = baseline_potential(split_ratio)
        integrated_difference = (split.scale(2)-start-end)*inv_two_ell
        lag = 2*(a_pairs-f_pairs)+attachment_lag
        quartic = Box.point(Q(18*a_pairs-10*f_pairs, 32))+integrated_difference.scale(Q(1, 32))
        return (baseline+Box.point(lag*ETA**3/8)+quartic.scale(ETA**4)
                +Box.bounds(-error, error))

    return phase, (h, ell, delta), error


def count_exclusion(logs, center):
    h, ell, delta = [box.limits() for box in logs]
    mu = ETA**3/8+Q(8, 5)*ETA**4
    assert h[0]//ell[1] == h[1]//ell[0] == K
    assert ell[0] > mu and delta[0] > 2*mu and ell[0]+mu > (delta[1]+2*mu)/3
    low_k = -h[0]+(K-1)*(ell[1]+mu)+Q(N-K+1, 3)*(delta[1]+2*mu)
    high_k = -h[1]+(K+1)*(ell[0]-mu)
    low_m = -h[0]+K*(ell[1]+mu)+(M-1)*(delta[1]+2*mu)
    assert low_k < -ETA**2/5 and high_k > ETA**2/5 and low_m < -ETA**2/5
    assert 32*(ETA**4/2048+4096*ETA**7) < ETA**4/49 < Q(1, 2**26)
    assert abs(center)+ETA**2/7 < ETA**2/5
    unit = ETA**2/10**9
    return {"k_below_Q_upper": ceil(low_k/unit), "k_above_Q_lower": floor(high_k/unit),
            "m_below_target_upper": ceil(low_m/unit)}


def physical_bounds(phase, center, increment):
    lo, hi = (phase-Box.point(center)).limits()
    radius = max(map(abs, (lo, hi)))
    distance = min(map(abs, (lo, hi))) if lo*hi > 0 else 0
    r = Q(1, 2**16)
    assert radius+abs(center) < Q(1, 2**12) and abs(center) < Q(1, 2**13)
    curvature_error = 12*128**2*(ETA/r)**2+33792*(radius+abs(center))**2
    assert curvature_error < Q(1, 8)
    error = (768*(ETA/r)**21*radius+9*3**38*ETA**40+6*(ETA/r)**40)
    lower = (Q(1, 4)-curvature_error)*distance**2/2-error
    upper = (Q(1, 4)+curvature_error)*radius**2/2+error
    return {38: (lower+increment, upper+increment), 39: (lower, upper)}


def rational_separation(poly):
    # S=s/T with integer numerator since B and the unnormalized state are integral.
    complement = 1-poly
    assert Q(1, 2) < complement < 1
    denominator = complement.denominator
    assert denominator & (denominator-1) == 0
    exponent = denominator.bit_length()-1
    # The integral numerator recurrence uses another denominator 2^32 before squaring.
    # T_n <= 10^(2^n) (2^64)^(2^n-1) < 2^(68*2^n-64).
    # The nonzero integer 8*a^2*T^2-b^2*s^2 has magnitude at least one.
    # Rationalizing |a/b - s/(sqrt(8)*T)| gives > 1/(16*b^2*T^2).
    return {"complement_denominator_exponent": exponent,
            "universal_strict_lower_bound": f"2^(-({136}*2^{N}+{2*exponent-124}))"}


def main():
    for name, record in load("provenance.json").items():
        assert sha256((INPUTS / name).read_bytes()).hexdigest() == record["sha256"], name
    check_remainder_constants()
    jets = {d: load(f"c{d}-jets.json") for d in (38, 39)}
    coefficients = {d: tuple(map(Q, jets[d][f"P{d}_low_to_high"])) for d in jets}
    assert coefficients[39][:-1] == coefficients[38] and coefficients[39][-1] > 0
    polynomials = {d: sum(c*ETA**j for j, c in enumerate(coefficients[d])) for d in jets}
    increment = polynomials[39]-polynomials[38]
    center_coefficients = tuple(map(Q, jets[39]["phase"]["Y20_low_to_high"]))
    center = sum(c*ETA**j for j, c in enumerate(center_coefficients))
    assert sum(abs(c)*Q(1, 2**16)**j for j, c in enumerate(center_coefficients)) < Q(1, 2**13)
    band = load("r639-result.json")["conclusion"]["dyadic_phase_bands"]["bands"][-1]
    assert [band[k] for k in ("n", "m", "k")] == [N, M, K]
    attachment, gates, trace = native_data(band, jets)
    native_probe_count = check_native_phase(gates, trace)
    suffix = "".join(map(str, attachment[-38:]))
    jet = jets[39]["jets_at_Y20"][suffix]
    assert tuple(map(Q, jet["loss"][:40])) == coefficients[39]
    assert len(jet["slope"]) == 21 and not any(map(Q, jet["slope"]))
    pairs = band["A_pairs"]+band["F_pairs"]
    phase, logs, phase_error = phase_engine(attachment, pairs)
    near_f = band["F_pairs"]
    near, alternate = phase(near_f), phase(near_f+2**28)
    assert all(abs(x) < ETA**2/5 for box in (near, alternate) for x in box.limits())
    center_delta = near-Box.point(center)
    estimate = sum(center_delta.limits())/ETA**3
    chosen_f = near_f+round(estimate)
    candidates = {name: (f, box) for name, f, box in (
        ("near", near_f, near), ("alternate", near_f+2**28, alternate),
        ("retuned", chosen_f, phase(chosen_f)))}
    output = {}
    unit = ETA**4/2**80
    all_bounds = {}
    for name, (f, box) in candidates.items():
        values = physical_bounds(box, center, increment)
        all_bounds[name] = values
        output[name] = {
            "A_pairs": pairs-f,
            "F_pairs": f,
            "phase_over_eta_squared_in_billionths": interval_units(box, ETA**2/10**9),
            "phase_minus_Y20_over_eta_cubed_in_millionths":
                interval_units(box-Box.point(center), ETA**3/10**6),
            "loss_minus_Pd_in_units_eta4_times_2_to_minus_80":
                {d: [floor(lo/unit), ceil(hi/unit)] for d, (lo, hi) in values.items()},
        }
    for d in jets:
        retuned_upper = max(map(abs, all_bounds["retuned"][d]))
        assert retuned_upper < 3443*unit < ETA**4/2**68
        assert all_bounds["near"][d][0] > retuned_upper
        assert all_bounds["near"][d][1] < ETA**4/2**56
        assert all_bounds["alternate"][d][0] > ETA**4/2048+all_bounds["near"][d][1]
    print(json.dumps({
        "eta": str(ETA), "n": N, "m": M, "k": K, "attachment_rows": attachment,
        "center_cluster": M-1, "winning_C39_suffix": suffix,
        "phase_error_in_eta4_ceil": ceil(phase_error/ETA**4),
        "direct_native_quartic_checks": native_probe_count,
        "count_exclusions_phase_billionths": count_exclusion(logs, center),
        "lower_bounds": {d: rational_separation(polynomials[d]) for d in jets},
        "common_strict_upper_bound": "3443 * eta^4 * 2^-80",
        "shorter_words_excluded_through": "eta^4 * 2^-11",
        "witnesses": output,
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
