"""Verify a complex raw upper-bound certificate using exact Bernstein bounds."""
import argparse
from fractions import Fraction as Q
import json
from math import comb
from pathlib import Path


def require(ok, description):
    if not ok:
        raise ValueError(description)


def object_without_duplicates(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "duplicate JSON key")
    return obj


def rational(value):
    require(type(value) is str, "expected rational string")
    number = Q(value)
    require(str(number) == value, "expected canonical rational")
    return number


def product(p, q):
    """Multiply polynomials in Bernstein form on a common interval."""
    m, n = len(p)-1, len(q)-1
    out = [Q(0)]*(m+n+1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b*Q(comb(m, i)*comb(n, j), comb(m+n, i+j))
    return out


def check(cert):
    keys = {"format", "estimate", "cutoff", "threshold", "young_parameter", "rows"}
    require(set(cert) == keys, "certificate keys")
    require(type(cert["format"]) is int and cert["format"] == 1, "certificate format")
    require(cert["estimate"] == "weighted-principal-residual", "unknown estimate")
    require(type(cert["rows"]) is list and cert["rows"], "missing intervals")
    young = rational(cert["young_parameter"])
    require(young > 0, "Young parameter")

    cutoff, s = map(rational, (cert["cutoff"], cert["threshold"]))
    A = 3-cutoff/5
    B, gamma, v = Q(50, 3)*A*A, Q(25, 24), Q(7, 40)
    h = 1-A-s
    start, end = Q(11, 100), Q(9, 20)
    require(A > 0 and 0 < s < Q(1, 2) and 2 < 3-A-A/s and 3+A*(1/s-1) < 4, "rank-three crossing")
    v0 = Q(11, 50)
    require(0 < v0 <= Q(1, 4) and 6*v0*v0 > B, "constant reciprocal")
    preliminary = s*(2+1/(9*(3+2*v0)))
    require(0 < start < preliminary/(2*gamma) < end < 4*A, "window vertex")
    endpoint_margins = [gamma*y*y+preliminary*(h-y)-B for y in (start, end)]
    require(min(endpoint_margins) > 0, "window endpoints")
    require(B == gamma*(4*A)**2 and 0 < v/2 <= v/2+B/(12*v) < Q(1, 4), "variable reciprocal")
    constant, quadratic = 3+v+B/(6*v), gamma/(6*v)

    def denominator(y):
        return constant-quadratic*y*y

    previous = start
    floors, f_absorptions, spread_absorptions, fifth_exclusions, deficit_exclusions = [], [], [], [], []
    budget_only = 0
    for index, row in enumerate(cert["rows"]):
        left, right = map(rational, (row["left"], row["right"]))
        require(previous == left and start <= left < right <= end, f"interval coverage at row {index}")
        previous = right
        D_left, D_right = denominator(left), denominator(right)
        require(3 < D_right <= D_left <= constant, f"reciprocal denominator at row {index}")
        c = s*(2+1/(9*D_left))
        lower = h-right
        upper = (B-gamma*left*left)/c
        y_vertex = max(left, min(right, c/(2*gamma)))
        budget = B-gamma*y_vertex*y_vertex-c*(h-y_vertex)
        if set(row) == {"left", "right"}:
            require(budget < 0, f"budget exclusion at row {index}")
            budget_only += 1
            floors.append((-budget*D_right, index, "budget"))
            continue
        require(set(row) == {"left", "right", "b", "d", "theta", "k"}, f"weight row keys at row {index}")
        b, d, theta, k = (rational(row[key]) for key in ("b", "d", "theta", "k"))
        require(0 < 2*b < lower <= upper and 0 < 2*d < 1-upper, f"sorted comparisons at row {index}")
        fifth = 2*b*(lower-b)-budget
        deficit = 2*d*(1-d-upper)-budget
        require(min(fifth, deficit) > 0, f"spectrum exclusions at row {index}")
        fifth_exclusions.append(fifth)
        deficit_exclusions.append(deficit)
        require(min(s, lower-b) > b and s < 1-d and s+upper+d < 1, f"mode separation at row {index}")
        require(0 < theta < 1 and 0 < k <= min(2*s*(1-d), 2*(lower-b), theta*(s+lower)),
                f"minor weights at row {index}")
        require(min(s*lower, k/2) > s*b, f"positive off-diagonal weight at row {index}")
        z_low, z_high = s + lower - b, s + upper + d
        slope = 2 * d * (1 + 1 / young) - (1 + young)
        residual = (2 * (1 + young) + max(slope * z_low, slope * z_high)) / 4
        rho = Q(5, 9)/D_right
        f_margin = 2*(lower-b)-rho*(s+k/4+theta/4+theta*residual/(1-theta))
        spread_margin = Q(5, 6)-rho*k/(10*left)
        require(min(f_margin, spread_margin) > 0, f"absorption at row {index}")
        f_absorptions.append(f_margin)
        spread_absorptions.append(spread_margin)

        switch = h-k/(2*s)
        for a, z, branch in ((left, min(right, switch), "constant"),
                             (max(left, switch), right, "descending")):
            if a >= z:
                continue
            # Express each quadratic in Bernstein degree two before multiplying.
            D = (denominator(a), constant-quadratic*a*z, denominator(z))
            base = (gamma*a*a+2*s*(h-a)-B,
                    gamma*a*z+2*s*(h-(a+z)/2)-B,
                    gamma*z*z+2*s*(h-z)-B)
            quartic = product(D, base)
            linear = []
            for y in (a, z):
                lat = k/2 if branch == "constant" else s*(h-y)
                require(lat == min(k/2, s*(h-y)), f"branch selection at row {index}")
                linear.append((s*(h-y)+5*(k*(1-A-y)/4+lat))/9)
            floor = min(value + ((4-j)*linear[0]+j*linear[1])/4 for j, value in enumerate(quartic))
            floors.append((floor, index, branch))

    require(previous == end, "incomplete interval coverage")
    floor, worst_index, worst_branch = min(floors)
    require(floor > 0, "nonpositive scaled floor")
    result = {
        "cutoff": cutoff,
        "threshold": s,
        "tiles": len(cert["rows"]),
        "budget_only_tiles": budget_only,
        "pieces": len(floors),
        "min_scaled_floor": floor,
        "min_uniform_unscaled_floor": floor / constant,
        "worst_interval": [cert["rows"][worst_index][key] for key in ("left", "right")],
        "worst_branch": worst_branch,
        "min_window_endpoint_margin": min(endpoint_margins),
        "min_fifth_exclusion": min(fifth_exclusions),
        "min_deficit_exclusion": min(deficit_exclusions),
        "min_fifth_absorption": min(f_absorptions),
        "min_spread_absorption": min(spread_absorptions),
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    args = parser.parse_args()
    cert = json.loads(args.certificate.read_bytes(), object_pairs_hook=object_without_duplicates)
    print(json.dumps(check(cert), default=str, indent=2))


if __name__ == "__main__":
    main()
