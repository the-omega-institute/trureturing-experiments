"""Certify the full omega-block cubic determinant at the first zeta zero."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx


GRAPH_SHA256 = "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"
LO = "-0.000001094595"
HI = "-0.000001094594"


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def load_graph(path):
    source = path.read_bytes()
    require(sha256(source).hexdigest() == GRAPH_SHA256, "source graph SHA-256")
    namespace = {"__name__": "_pinned_shell_graph"}
    exec(compile(source, str(path), "exec"), namespace)
    sites, edges, _ = namespace["build"]()
    require((len(sites), len(edges)) == (19, 270), "19 sites and 135 undirected edges")
    return sites, edges


def omega_basis(rotation):
    size = len(rotation)
    orbit_columns = []
    seen = set()
    for i in range(size):
        if i in seen:
            continue
        j, k = rotation[i], rotation[rotation[i]]
        seen.update((i, j, k))
        if i != j:
            require(len({i, j, k}) == 3 and rotation[k] == i, "rotation orbit")
            orbit_columns.append((i, j, k))
    require(len(orbit_columns) == 6, "full six-dimensional character")
    omega = acb(-1, arb(3).sqrt()) / 2
    basis = acb_mat(size, len(orbit_columns))
    for column, (i, j, k) in enumerate(orbit_columns):
        basis[i, column] = 1
        basis[j, column] = omega.conjugate()
        basis[k, column] = omega
    return basis / arb(3).sqrt()


def certificate(graph):
    ctx.prec = 256
    sites, edges = load_graph(graph)
    size = len(sites)
    addresses = {site: i for i, site in enumerate(sites)}
    rotation = [addresses[y, z, x] for x, y, z in sites]
    reflection = [addresses[y, x, z] for x, y, z in sites]
    for (i, j), (a, b, (u, v)) in edges.items():
        require(edges[rotation[i], rotation[j]] == (a, b, (u, v)), "rotation covariance")
        require(edges[reflection[i], reflection[j]] == (a, b, (u, -v)), "reflection covariance")

    zero = acb.zeta_zero(1)
    gamma = zero.imag
    lower_count = arb("14.13").zeta_nzeros()
    upper_count = arb("14.14").zeta_nzeros()
    require(
        zero.real == arb(1) / 2
        and arb("14.13") < gamma < arb("14.14")
        and lower_count == 0
        and upper_count == 1,
        "first positive ordinate, with endpoint counts 0 and 1",
    )

    theta = {d: (1 - arb(d) / 1734).acos() for d in (244, 724, 804)}
    clocks = {
        (1, 0): acb(0, gamma * (theta[724] - theta[244])).exp(),
        (0, 1): acb(0, gamma * (theta[804] - theta[244])).exp(),
    }
    phases = {
        **clocks,
        **{(-a, -b): z.conjugate() for (a, b), z in clocks.items()},
        (0, 0): acb(1),
    }
    H = acb_mat(size, size)
    sqrt3 = arb(3).sqrt()
    for (i, j), (a, b, (u, v)) in edges.items():
        berry = acb(u, v * sqrt3) / arb(u * u + 3 * v * v).sqrt()
        H[j, i] = -berry * phases[a, b]
        H[i, i] += 1

    cube = H * H * H
    mirror_cube = acb_mat([
        [cube[reflection[i], reflection[j]].conjugate() for j in range(size)]
        for i in range(size)
    ])
    basis = omega_basis(rotation)
    block = basis.conjugate().transpose() * (cube - mirror_cube) * basis
    determinant = block.det()
    require(determinant.imag.contains(0), "determinant is real by Hermiticity")
    require(arb(LO) < determinant.real < arb(HI), "strict first-zero determinant bounds")
    return {
        "precision_bits": ctx.prec,
        "sites": size,
        "undirected_edges": len(edges) // 2,
        "omega_dimension": block.nrows(),
        "charge": 1,
        "zero_index": 1,
        "endpoint_zero_counts": {
            "14.13": int(lower_count.unique_fmpz()),
            "14.14": int(upper_count.unique_fmpz()),
        },
        "ordinate_ball": str(gamma),
        "determinant_real_ball": str(determinant.real),
        "determinant_imag_ball": str(determinant.imag),
        "determinant_open_interval": [LO, HI],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "graph",
        type=Path,
        nargs="?",
        default=Path(__file__).with_name("ch39-shell-clock-holonomy.py"),
    )
    print(json.dumps(certificate(parser.parse_args().graph), indent=2))
