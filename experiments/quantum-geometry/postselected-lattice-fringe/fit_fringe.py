"""Fit the released mean asymmetries at their measured hold times."""

import ast
import csv
import hashlib
import math
import re
from pathlib import Path

DATA = Path(__file__).with_name("Fig2 - new.csv")
DIGEST = "f06f54948731eacb340a340454461b31abb011c96c297aa80b5da1192f952a07"
OMEGA = 38.7  # radians per millisecond


def inverse(matrix):
    n = len(matrix)
    rows = [list(row) + [float(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for j in range(n):
        k = max(range(j, n), key=lambda i: abs(rows[i][j]))
        rows[k], rows[j] = rows[j], rows[k]
        pivot = rows[j][j]
        assert abs(pivot) > 1e-12
        rows[j] = [v/pivot for v in rows[j]]
        for i in range(n):
            if i != j:
                multiple = rows[i][j]
                rows[i] = [a-multiple*b for a, b in zip(rows[i], rows[j])]
    return [r[n:] for r in rows]


def fit(points, weighted, drift):
    t0 = sum(t for t, _, _ in points)/len(points)
    design, response, weights = [], [], []
    for t, y, error in points:
        dt = 1000*(t-t0)
        columns = [math.cos(OMEGA*dt), math.sin(OMEGA*dt), 1]
        design.append(columns + ([dt] if drift else []))
        response.append(y)
        weights.append(1/error**2 if weighted else 1)
    columns = list(zip(*design))
    def product(a, b):
        return sum(w*x*y for w, x, y in zip(weights, a, b))
    gram = [[product(a, b) for b in columns] for a in columns]
    inv = inverse(gram)
    rhs = [product(a, response) for a in columns]
    coeffs = [sum(x*y for x, y in zip(row, rhs)) for row in inv]
    residual = [y-sum(a*b for a, b in zip(row, coeffs)) for row, y in zip(design, response)]
    df = len(points)-len(coeffs)
    variance = product(residual, residual)/df
    cov = [[variance*inv[i][j] for j in range(2)] for i in range(2)]
    response_map = [
        [w*sum(a*b for a, b in zip(row, v)) for row, w in zip(design, weights)]
        for v in inv[:2]
    ]
    return coeffs[:2], cov, df, response_map


def bounded_offset_gain(response_map):
    """Maximum quadrature shift from a unit absolute asymmetry bias per bin."""
    vectors = list(zip(*response_map))
    # Signs of a maximizing projection change only at perpendicular directions.
    breaks = sorted({(math.atan2(y, x)+math.pi/2) % math.pi
                     for x, y in vectors if x or y})
    maximum = 0
    for lo, hi in zip(breaks, breaks[1:] + [breaks[0]+math.pi]):
        u, v = math.cos((lo+hi)/2), math.sin((lo+hi)/2)
        signs = [1 if u*x+v*y > 0 else -1 for x, y in vectors]
        shift = [sum(a*b for a, b in zip(row, signs)) for row in response_map]
        maximum = max(maximum, math.hypot(*shift))
    return maximum


def amplitude_lower(center, covariance, df, alpha):
    # Radius of the projected joint regression confidence ellipse.
    h = df*math.expm1(-2*math.log(alpha)/df)  # 2 F(2,df;1-alpha)
    a, b = covariance[0]
    d = covariance[1][1]
    angle = math.atan2(2*b, a-d)/2
    c, s = math.cos(angle), math.sin(angle)
    projections = [c*center[0]+s*center[1], -s*center[0]+c*center[1]]
    eigenvalues = [(a+d+math.hypot(a-d, 2*b))/2, (a+d-math.hypot(a-d, 2*b))/2]
    assert eigenvalues[1] > 0
    if sum(z*z/v for z, v in zip(projections, eigenvalues)) <= h:
        return 0.0
    # At the nearest point x_i=lambda*z_i/(v_i+lambda) in principal axes.
    def distance_squared(lam):
        return sum(v*(z/(v+lam))**2 for z, v in zip(projections, eigenvalues))
    lo, hi = 0.0, max(eigenvalues)
    while distance_squared(hi) > h:
        hi *= 2
    for _ in range(60):
        mid = (lo+hi)/2
        if distance_squared(mid) > h:
            lo = mid
        else:
            hi = mid
    return math.hypot(*(hi*z/(v+hi) for z, v in zip(projections, eigenvalues)))


def main():
    assert hashlib.sha256(DATA.read_bytes()).hexdigest() == DIGEST
    with DATA.open(newline="") as stream:
        reader = csv.reader(stream)
        next(reader)
        for coordinates, plotted in reader:
            points = ast.literal_eval(coordinates.replace("{", "[").replace("}", "]"))
            hold = round(points[0][0])
            if hold < 30:
                continue
            match = re.search(r'([0-9.]+)\*Sin\[', plotted)
            assert match and "38.7*t" in plotted and len(points) == 20
            print(f"{hold} s, figure curve {float(match.group(1)):.9f}; "
                  f"{len(points)} means, span {1000*(max(p[0] for p in points)-min(p[0] for p in points)):.3f} ms")
            for weighted in (False, True):
                for drift in (False, True):
                    center, cov, df, response_map = fit(points, weighted, drift)
                    amplitude = math.hypot(*center)
                    lower = amplitude_lower(center, cov, df, 0.05)
                    family = amplitude_lower(center, cov, df, 0.05/3)
                    gain = bounded_offset_gain(response_map)
                    print(f"  weighted={int(weighted)} drift={int(drift)} "
                          f"C={amplitude:.9f} lower95={lower:.9f} "
                          f"family95={family:.9f} s8(lower95)={lower/(4-3*lower):.9f} "
                          f"bias_gain={gain:.6f} bias_for_zero={lower/gain:.9f}")


if __name__ == "__main__":
    main()
