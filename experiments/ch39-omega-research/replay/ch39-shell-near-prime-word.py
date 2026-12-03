"""Certify the minimum closed-walk length for one radian of prime-19 phase drift."""
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
SOURCE = "ch39-shell-clock-holonomy.py"
MODEL_INPUTS = {SOURCE: "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"}


def enclose(value, scale):
    scaled = value * scale
    a, b = int(scaled.lower().floor().fmpz()), int(scaled.upper().ceil().fmpz())
    assert b == a + 1 and arb(a) < scaled < arb(b)
    return [a, b]


def check_band(transport, edges, sites, height, inner_moves, tagged_returns, ordinates):
    max_edges = 2 * inner_moves
    theta = {d: (1 - arb(d) / 1734).acos() for d in (244, 724, 804)}
    u, v = theta[724] - theta[244], theta[804] - theta[244]
    log19 = arb(19).log()
    tol = arb(1) / height
    survivors = []
    for k in range(-inner_moves, inner_moves + 1):
        center = (log19 - k * u) / v
        # Any l within tolerance is the unique nearest integer to center.
        assert 2 * tol < v
        nearest = (center + arb(1)/2).floor().unique_fmpz()
        assert nearest is not None
        l = int(nearest)
        if abs(l) > inner_moves:
            continue
        separation = abs(k * u + l * v - log19)
        if separation <= tol:
            survivors.append([k, l])
        else:
            assert separation > tol
    assert survivors == [[inner_moves, -tagged_returns]]

    # Every positive departure in the tagged direction enters the inner set.
    # The dual inequality telescopes on a closed walk, including reversed walks.
    inner = {6, 7, 8}
    for (i, j), (a, b, _) in edges.items():
        for charge in (a, b):
            assert 2 * charge <= 1 + int(j in inner) - int(i in inner)

    # Follow an inner three-cycle. Either kind of return is available on every move.
    core = (6, 7, 8)
    path = [core[0]]
    assert inner_moves % len(core) == 0
    for step in range(inner_moves):
        i, j = path[-1], core[(step + 1) % len(core)]
        back = (0, -1) if step < tagged_returns else (0, 0)
        choices = [o for o in range(len(sites)) if (i, o) in edges and (o, j) in edges
                   and edges[i, o][:2] == back and edges[o, j][:2] == (1, 0)]
        assert choices
        path.extend((min(choices), j))
    assert len(path) == max_edges + 1 and path[0] == path[-1]
    charge, berry = transport(path, edges)
    assert charge == (inner_moves, -tagged_returns)
    phase_difference = charge[0] * u + charge[1] * v - log19
    drift = height * abs(phase_difference)
    assert drift < 1
    # Correct for the fixed geometric phase by dividing by the value at height zero.
    displacement = 2 * (drift / 2).sin()
    end_error = 2 * (ordinates[-1].imag * abs(phase_difference) / 2).sin()
    rms = (sum((2 * (z.imag * phase_difference / 2).sin())**2 for z in ordinates)
           / len(ordinates)).sqrt()
    return {"height": height, "positive_zeros": len(ordinates),
            "minimum_edges_for_one_radian": max_edges, "clock_address": list(charge),
            "berry_imaginary_part_is_nonzero": berry[1] != 0,
            "path_sha256": sha256(bytes(path)).hexdigest(),
            "signed_frequency_error_times_1e12": enclose(phase_difference, 10**12),
            "maximum_continuous_phase_drift_times_1e6": enclose(drift, 10**6),
            "maximum_continuous_complex_error_times_1e6": enclose(displacement, 10**6),
            "maximum_actual_zero_complex_error_times_1e6": enclose(end_error, 10**6),
            "root_mean_square_actual_zero_complex_error_times_1e6": enclose(rms, 10**6)}


def main():
    source = Path(__file__).with_name(SOURCE)
    if sha256(source.read_bytes()).hexdigest() != MODEL_INPUTS[SOURCE]:
        raise ValueError("shell input changed")
    shell = run_path(str(source))
    sites, edges, _ = shell["build"]()
    ctx.prec, ctx.threads = 192, 1
    zeros = acb.zeta_zeros(1, 3574)
    assert all(z.real == arb(1)/2 for z in zeros)
    assert 0 < zeros[0].imag and all(a.imag < b.imag for a, b in zip(zeros, zeros[1:]))
    records = []
    for h, n, k, m in [(2048, 1561, 300, 258), (4096, 3573, 342, 295)]:
        assert arb(h).zeta_nzeros() == n and zeros[n - 1].imag < h < zeros[n].imag
        records.append(check_band(shell["transport"], edges, sites, h, k, m, zeros[:n]))
    return {"source": MODEL_PIN, "frequency": "log(19)", "max_allowed_phase_drift_radians": 1,
            "geometric_phase": "normalized by the same word at height zero", "windows": records}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions must be enabled")
    print(json.dumps(main(), indent=2))
