"""Independent exact controls for signed cubic Euclidean descent.

The Bernoulli/Gauss suppliers are written analytic premises. Polynomial
controls verify their algebraic transport; they do not verify those
suppliers or identify two roots of the original fixed graph.
"""

import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import sympy as s

assert sys.version_info >= (3, 12)
COUNTS = {}


def check(label, value):
    assert value, label
    COUNTS[label] = COUNTS.get(label, 0) + 1


def matrix(digits):
    a, b, c, d = 1, 0, 0, 1
    for digit in digits:
        a, b, c, d = b, a + b * digit, d, c + d * digit
    return a, b, c, d


def transport_checks():
    x, z = s.symbols("x z", positive=True)
    for digits in ([1], [2], [1, 2], [2, 3], [1, 2, 3], [3, 1, 4, 1]):
        pp, p, r, q = matrix(digits)
        ep = (-1) ** len(digits)
        Q = q + r * z
        h = (p + pp * z) / Q
        check("determinant", q * pp - p * r == ep)
        check("mobius_derivative", s.simplify(s.diff(h, z) - ep / Q**2) == 0)
        for power in (2, 3, 4):
            phi = (x + 2) ** power
            g = x * x - x + 1
            B = 2 / (x + 2)
            E = g - phi
            A = s.diff(g, x) - B * E
            uk = -s.diff(phi, x).subs(x, h) + ep * s.diff(phi, x).subs(x, z) / Q
            psi = phi.subs(x, h) - phi.subs(x, z) / Q**3
            G = Q**3 * (g.subs(x, h) - psi)
            Et = Q**3 * E.subs(x, h)
            At = ep * Q * (A.subs(x, h) + uk)
            Bt = ep * B.subs(x, h) / Q**2 + 3 * r / Q
            M = 1 / (h + 2) ** 2 / Q**3
            identities = {
                "cubic_source_derivative": s.diff(psi, z) + ep * uk / Q**2 - 3 * r * phi.subs(x, z) / Q**4,
                "transformed_graph_ode": s.diff(G, z) - At - Bt * Et,
                "integrating_factor": s.diff(M, z) + Bt * M,
                "force_transport": M * At - ep * (A.subs(x, h) + uk) / (h + 2) ** 2 / Q**2,
                "source_flux_transport": M * s.diff(phi.subs(x, z), z) - ep * (s.diff(phi, x).subs(x, h) + uk) / (h + 2) ** 2 / Q**2,
            }
            for name, expression in identities.items():
                check(name, s.factor(expression) == 0)
        for j in range(1, 17):
            z0, z1 = F(j, 40), F(j, 40) + F(1, 100)

            def hv(t):
                return (F(p) + pp * t) / (q + r * t)

            def ev(t):
                return t * t - t + 1 - (t + 2) ** 3

            x0, x1 = hv(z0), hv(z1)
            Q0, Q1 = q + r * z0, q + r * z1
            check("oriented_gap", x1 - x0 == ep * (z1 - z0) / (Q0 * Q1))
            m1 = ((x0 + 2) / (x1 + 2)) ** 2
            Mt1 = m1 * (Q0 / Q1) ** 3
            D = m1 * ev(x1) - ev(x0)
            Dt = Mt1 * Q1**3 * ev(x1) - Q0**3 * ev(x0)
            check("weighted_defect", Dt == Q0**3 * D)
            c = (x0 + x1) / 2
            mc = ((x0 + 2) / (c + 2)) ** 2
            check("defect_split", D == mc * ev(c) - ev(x0) + mc * ((m1 / mc) * ev(x1) - ev(c)))


def global_root_flux_checks():
    # Global m=(x+2)^-2, B=2/(x+2), phi=(x+2)^3 give B*m*phi=2.
    # Hence S_m(a,b)=3(b-a). I_A has primitive m*g+2*x.
    for j in range(1, 65):
        a, b = F(j, 100), F(j, 100) + F(1, j + 2)
        pa, pb = (a + 2) ** 3, (b + 2) ** 3
        slope = (pb - pa) / (b - a)

        def g(t):
            return pa + slope * (t - a)

        def m(t):
            return 1 / (t + 2) ** 2

        def phi(t):
            return (t + 2) ** 3

        def source(l, r):
            return m(r) * phi(r) - m(l) * phi(l) + 2 * (r - l)

        def force(l, r):
            return m(r) * g(r) - m(l) * g(l) + 2 * (r - l)

        check("root_endpoint_left", g(a) == phi(a))
        check("root_endpoint_right", g(b) == phi(b))
        for numerator in (1, 2, 3):
            c = a + F(numerator, 4) * (b - a)
            Ec = g(c) - phi(c)
            check("global_flux_explicit", source(a, b) == 3 * (b - a))
            check("global_flux_additive", source(a, b) == source(a, c) + source(c, b))
            check("root_left_flux_boundary", source(a, c) == force(a, c) - m(c) * Ec)
            check("root_right_flux_boundary", source(c, b) == force(c, b) + m(c) * Ec)
            check("boundary_nonzero_control", Ec != 0)


def harmonic_controls():
    Hs = [F(0)]
    for n in range(1, 129):
        Hs.append(Hs[-1] + F(1, n))
    for m in range(2, 65):
        for k in (m, 2 * m):
            first_block = sum((F(n % k, k) * (1 - F(n % k, k)) / n**2 for n in range(1, k + 1)), F(0))
            check("literal_first_source_block", first_block == (Hs[k] - 1) / k)
        check("harmonic_increment", Hs[2 * m] - Hs[m] < 1)
        check("secant_lower_bound", 2 * Hs[m] - Hs[2 * m] - F(5, 4) > Hs[m] - F(9, 4))


def force_loss_controls():
    # log(2)>2/3 follows from the positive atanh series. Use b=2^k;
    # no exponential digit involving actual enormous Amax is constructed.
    for digits in ([1], [2], [1, 2, 1], [3, 1, 4]):
        pp, p, r, q = matrix(digits)
        check("odd_prefix", q * pp - p * r == -1)
        C = sum(digits) + 3 * len(digits)
        for Amax in (F(1), F(7, 3), F(9)):
            threshold = F(3, 2) * (3 + (q + r) * (Amax + C))
            k = threshold.numerator // threshold.denominator + 2
            b = 1 << k
            Dlower = F(2 * k, 3) - 3
            check("force_threshold", Dlower > (q + r) * (Amax + C))
            P2, P, R, Qconst = matrix([*digits, b])
            check("even_appended_prefix", Qconst * P2 - P * R == 1)
            for j in range(1, 17):
                z = F(j, 20)
                t = 1 / (b + z)
                Qj = q + r * t
                Qt = Qconst + R * z
                x = (p + pp * t) / Qj
                check("composed_denominator", Qt == (b + z) * Qj)
                check("composed_coordinate", x == (P + P2 * z) / Qt)
                check("old_denominator_upper", Qj <= q + r)
                upper = C - Dlower / Qj
                check("signed_prefix_upper", upper <= C - Dlower / (q + r))
                check("negative_even_force_upper", Qt * (Amax + upper) < 0)
                tail = t
                alphas = []
                for digit in reversed(digits):
                    tail = 1 / (digit + tail)
                    alphas.append((digit, tail))
                beta = F(1)
                for digit, alpha in reversed(alphas):
                    check("finite_prefix_positive_alpha", 0 < alpha <= 1)
                    check("finite_prefix_log_argument", 1 / alpha <= digit + 1)
                    check("finite_prefix_beta_bound", 0 < beta <= 1)
                    beta *= alpha


def corridor_geometry():
    path = Path(__file__).resolve().parents[2] / "r514" / "transport_cell.json"
    raw = path.read_bytes()
    data = json.loads(raw)
    lo, hi = (F(*map(int, p)) for p in data["certificates"][-1]["corridor"])
    c = F(*map(int, data["mediant"]))
    check("mediant_inside_original_corridor", lo < c < hi)
    a, b = c.numerator, c.denominator
    digits = []
    while a:
        digit, remainder = divmod(b, a)
        digits.append(digit)
        b, a = a, remainder
    if len(digits) % 2 == 0:
        check("terminal_split_allowed", digits[-1] >= 2)
        digits[-1:] = [digits[-1] - 1, 1]
    pp, p, r, q = matrix(digits)
    check("mediant_odd_expansion", len(digits) % 2 == 1 and q * pp - p * r == -1)
    check("mediant_reconstruction", F(p, q) == c)
    threshold = (1 / (q * (c - lo)) - r) / q
    bgeom = max(2, threshold.numerator // threshold.denominator + 1)

    def h(t):
        return (p + pp * t) / (q + r * t)

    left, right = h(F(1, bgeom)), h(F(1, bgeom + 1))
    check("geometry_threshold", q * (q * bgeom + r) * (c - lo) > 1)
    check("even_child_inside_corridor", lo < left < right < c < hi)
    check("rational_endpoint_distance", c - left == F(1, q * (q * bgeom + r)))
    check("geometry_minimality", bgeom == 2 or h(F(1, bgeom - 1)) <= lo)
    return {
        "input_sha256": hashlib.sha256(raw).hexdigest(),
        "odd_prefix_length": len(digits),
        "odd_prefix_digits": digits,
        "q": str(q),
        "r": str(r),
        "finite_prefix_uniform_abs_bound": sum(digits) + 3 * len(digits),
        "minimum_geometric_appended_digit": str(bgeom),
        "even_child_inside_original_corridor": True,
        "force_reversal_digit": "symbolic threshold only; no enormous digit instantiated",
    }


def main():
    transport_checks()
    global_root_flux_checks()
    harmonic_controls()
    force_loss_controls()
    geometry = corridor_geometry()
    result = {
        "scope": "independent symbolic/exact supporting checks; no Lean/kernel acceptance",
        "analytic_suppliers_verified": False,
        "source": "literal complete Bernoulli source in analytic statements; polynomial controls for transport algebra",
        "root_pair_identity": "signed descent transports the same weighted defect and root equality",
        "global_root_split": "S(u,c)=I(u,c)-m(c)E(c); S(c,v)=I(c,v)+m(c)E(c)",
        "force_loss": "an odd rational prefix followed by a large digit yields an even cylinder with negative transformed force",
        "generic_two_root_control": "affine graph through literal source values, not the original fixed graph",
        "uniqueness_claimed": False,
        "actual_root_pair_produced": False,
        "lean_milestone_delta": 0,
        "assertions_by_kind": COUNTS,
        "total_assertions": sum(COUNTS.values()),
        "geometry": geometry,
    }
    out = Path(__file__).with_suffix(".json")
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"output": str(out), "assertions": result["total_assertions"]}))


if __name__ == "__main__":
    main()
