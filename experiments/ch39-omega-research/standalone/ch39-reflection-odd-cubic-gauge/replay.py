"""Directed enclosures for the odd cubic on the full omega character."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import prod
from pathlib import Path
from subprocess import check_output

from flint import acb, acb_mat, arb, ctx
from sympy import fraction


ROOT = "experiments/ch39-omega-research"
ORIENTED = "7badc8183762647835a77b384e02cd71df8c2822"
MAGNETIC = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
SPLIT = "147d16cf5cd8504b153b691644b08d0f0e5a0ef7"
RESPONSE = "595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed"
SHELL_PATH = "replay/ch39-shell-clock-holonomy.py"
SHELL_HASH = "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"
REFERENCE = 2852211511
HOLDOUT = 766838725799
CHARGES = {"X": -4, "C": 1, "E": 6}
PROJECTION = (115, -333, 218)


def blob(repo, commit, path, digest):
    name = f"{commit}:{ROOT}/{path}"
    data = check_output(["git", "-C", str(repo), "show", name])
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Pinned input changed: {name}")
    return data


def module(data, filename):
    scope = {}
    exec(compile(data, filename, "exec"), scope)
    return scope


def ball(value):
    rational = Fraction(value)
    return arb(rational.numerator) / rational.denominator


def integer(value):
    result = value.unique_fmpz()
    assert result is not None
    return int(result)


def interval(value, digits):
    scale = 10**digits
    lo = integer((scale * value).lower().floor())
    hi = integer((scale * value).upper().ceil())

    def decimal(ticks):
        whole, remainder = divmod(abs(ticks), scale)
        return f"{'-' if ticks < 0 else ''}{whole}.{remainder:0{digits}d}"

    return [decimal(lo), decimal(hi)]


def sign(value):
    assert value > 0 or value < 0, value
    return 1 if value > 0 else -1


def brackets(repo):
    path = "standalone/ch39-four-sector-alias-holdout/chirality/phase-certificate.json"
    digest = "089eddbe6def0daa8a64f9fea4322596ae84b6303ae188c166237908273e3c8e"
    witnesses = json.loads(blob(repo, SPLIT, path, digest))["rows"]
    data = {row["ordinal"]: row["dyadic_height"] for row in witnesses}
    assert set(data) == {REFERENCE, HOLDOUT}
    first = acb.zeta_zero(1)
    assert first.real == arb(1) / 2
    numerator = integer((first.imag * (1 << 120)).floor())
    return {1: [numerator, numerator + 1, -120], **data}


def zero_witness(ordinal, witness):
    a, b, exponent = witness
    assert b == a + 1
    lo, hi = [arb(ticks) / (1 << -exponent) for ticks in (a, b)]
    assert lo.is_exact() and hi.is_exact()
    counts = [integer(t.zeta_nzeros()) for t in (lo, hi)]
    assert counts == [ordinal - 1, ordinal]
    signs = []
    for t in (lo, hi):
        theta = acb(arb(1) / 4, t / 2).lgamma().imag - t * arb.pi().log() / 2
        signs.append(sign((acb(0, theta).exp() * acb(arb(1) / 2, t).zeta()).real))
    assert signs[0] == -signs[1]
    return lo.union(hi), {"ordinal": ordinal, "dyadic_height": witness,
                         "full_strip_endpoint_counts": counts, "hardy_Z_signs": signs}


def adjoint(matrix):
    return matrix.conjugate().transpose()


class Shell:
    def __init__(self, sites, edges, pole):
        self.sites = sites
        self.edges = edges
        self.size = n = len(sites)
        assert n == 19 and len(edges) == 270
        rotation = [sites.index((y, z, x)) for x, y, z in sites]
        self.reflection = reflection = [sites.index((y, x, z)) for x, y, z in sites]
        self.diagonal = Counter(i for i, _ in edges)
        assert self.diagonal[sites.index(pole)] == 18
        assert all(rotation[rotation[rotation[i]]] == reflection[reflection[i]] == i
                   and reflection[rotation[reflection[i]]] == rotation[rotation[i]]
                   for i in range(n))
        for (i, j), (a, b, (u, v)) in edges.items():
            assert edges[rotation[i], rotation[j]] == (a, b, (u, v))
            assert edges[reflection[i], reflection[j]] == (a, b, (u, -v))
            assert edges[j, i] == (-a, -b, (u, -v))

        orbit_seeds = [i for i in range(n) if i < min(rotation[i], rotation[rotation[i]])]
        assert len(orbit_seeds) == 6
        self.frame = frame = acb_mat(n, len(orbit_seeds))
        self.omega = acb(-1, arb(3).sqrt()) / 2
        for column, site in enumerate(orbit_seeds):
            for j in range(3):
                frame[site, column] = self.omega**(-j) / arb(3).sqrt()
                site = rotation[site]
        self.compress = adjoint(frame)
        identity = acb_mat([[int(i == j) for j in range(6)] for i in range(6)])
        assert (self.compress * frame - identity).contains(acb_mat(6, 6))
        self.angles = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]

    def hopping(self, height, charge):
        anchor, theta_a, theta_b = self.angles
        phase_a, phase_b = [acb(0, height * (theta - anchor)).exp()
                            for theta in (theta_a, theta_b)]
        hopping = acb_mat(self.size, self.size)
        for i in range(self.size):
            hopping[i, i] = self.diagonal[i]
        for (i, j), (a, b, (u, v)) in self.edges.items():
            if i < j:
                berry = acb(u, arb(3).sqrt() * v) / arb(u*u + 3*v*v).sqrt()
                value = -(berry * phase_a**a * phase_b**b)**charge
                hopping[j, i] = value
                hopping[i, j] = value.conjugate()
        return hopping

    def reflect(self, matrix):
        return acb_mat([[matrix[i, j].conjugate() for j in self.reflection]
                        for i in self.reflection])

    def cubic(self, height, charge):
        hopping = self.hopping(height, charge)
        reflected = self.reflect(hopping)
        opposite = self.hopping(-height, charge)
        assert (reflected - opposite).contains(acb_mat(self.size, self.size))
        full_cube = hopping**3
        odd = self.compress * (full_cube - self.reflect(full_cube)) * self.frame
        # Independently cube each invariant six-dimensional hopping block.
        check = (self.compress * hopping * self.frame)**3 - (self.compress * opposite * self.frame)**3
        assert (odd - check).contains(acb_mat(6, 6))
        return odd


def spectrum(odd):
    eigenvalues = odd.eig(algorithm="rump")
    assert all(value.imag.contains(0) for value in eigenvalues)
    eigenvalues = sorted((value.real for value in eigenvalues), key=float)
    assert all(left < right for left, right in zip(eigenvalues, eigenvalues[1:]))
    negative, positive = eigenvalues[:3], eigenvalues[3:]
    assert negative[-1] < 0 < positive[0]
    assert all((-a).overlaps(b) for a, b in zip(reversed(negative), positive))
    determinant = odd.det()
    assert determinant.imag.contains(0) and determinant.real < 0
    mass_product = (-determinant.real).sqrt()
    assert mass_product.overlaps(prod(positive))
    return {
        "positive_eigenvalues": [interval(value, 12) for value in positive],
        "positive_product": interval(mass_product, 12),
        "determinant": interval(determinant.real, 16),
        "geometric_mean_in_common_mass_unit": interval(mass_product.root(3), 12),
    }, (-determinant.real).root(6)


def threshold_inputs(repo):
    path = "standalone/ch39-prime19-annealed-gauge/certificate.json"
    digest = "41185eca1d66c95fb548b11297af44943c744bb97253826257e1f013e895b93f"
    source = json.loads(blob(repo, SPLIT, path, digest))["bounds"]
    # Each block is respectively a color antitriplet, a color/weak doublet,
    # or a singlet. The charge in CHARGES is six times SM hypercharge.
    representations = [(3, 1), (3, 2), (1, 1)]
    indices = []
    for (colors, weak), charge in zip(representations, CHARGES.values()):
        hypercharge = Fraction(charge, 6)
        indices.append((Fraction(3, 5)*colors*weak*hypercharge**2,
                        Fraction(colors, 2) if weak == 2 else 0,
                        Fraction(weak, 2) if colors == 3 else 0))
    assert indices == [tuple(map(Fraction, row)) for row in source["dynkin_indices"]]
    projected = [sum(a*b for a, b in zip(PROJECTION, row)) for row in indices]
    assert projected == [201, -270, 69] and sum(projected) == 0
    beta = (Fraction("41/10"), Fraction("-19/6"), -7)
    assert sum(PROJECTION) == sum(a*b for a, b in zip(PROJECTION, beta)) == 0
    lo, hi = ball("0.66057874"), ball("0.66064915")
    assert lo < ball(Fraction(source["light_displacement_at_matching_endpoints"][0][0], 10**13))
    assert hi > ball(Fraction(source["light_displacement_at_matching_endpoints"][1][1], 10**13))

    path = "replay/ch39-weighted-arc-zero-phase.py"
    digest = "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b"
    cubic = module(blob(repo, RESPONSE, path, digest), path)
    return lo.union(hi), source["matching_window_GeV"], cubic


def target(cubic, height):
    numerator, denominator = fraction(cubic["response"](3))
    u = 1 - 1/(2 * (height**2 + arb(1)/4))
    value = cubic["evaluated"](denominator, u) / cubic["evaluated"](numerator, u)
    assert ball("21698.4758") < value < ball("21698.4838")
    return value


def main(repo):
    assert ctx.threads == 1
    shell_code = blob(repo, ORIENTED, SHELL_PATH, SHELL_HASH)
    assert shell_code == blob(repo, MAGNETIC, SHELL_PATH, SHELL_HASH)
    source = module(shell_code, SHELL_PATH)
    sites, edges, _ = source["build"]()
    shell = Shell(sites, edges, source["POLE"])
    light, scale, cubic = threshold_inputs(repo)
    rows = []
    for ordinal, witness in sorted(brackets(repo).items()):
        height, row = zero_witness(ordinal, witness)
        row["height"] = interval(height, 16)
        row["blocks"] = {}
        masses = {}
        for block, charge in CHARGES.items():
            details, masses[block] = spectrum(shell.cubic(height, charge))
            row["blocks"][block] = {"q": charge, **details}
        log_ratio = masses["X"].log() + (23*masses["E"].log() - 90*masses["C"].log())/67
        required = target(cubic, height)
        gap = 2*(required.log() - log_ratio)/arb.pi()
        assert gap - light > ball("3.3056")
        row.update({
            "effective_ratio": interval(log_ratio.exp(), 9),
            "sqrt_eigenvalue_comparator_ratio": interval((log_ratio/2).exp(), 9),
            "original_cubic_target": interval(required, 9),
            "one_loop_projected_residual": interval(gap, 9),
            "coupled_light_projected_residual": interval(gap - light, 9),
        })
        rows.append(row)
    first_det = rows[0]["blocks"]["C"]["determinant"]
    assert ball("-1.094594612e-6") < ball(first_det[0]) < ball(first_det[1]) < ball("-1.094594610e-6")
    return {
        "pins": {"oriented_shell_and_higgs": ORIENTED, "magnetic_shell": MAGNETIC,
                 "split_projection_and_zero_witnesses": SPLIT, "cubic_ratio": RESPONSE},
        "matching_window_GeV": scale,
        "light_displacement_bounds": ["0.66057874", "0.66064915"],
        "rows": rows,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path("."))
    parser.add_argument("--precision", type=int, default=256)
    args = parser.parse_args()
    ctx.prec, ctx.threads = args.precision, 1
    print(json.dumps(main(args.repo), indent=2))
