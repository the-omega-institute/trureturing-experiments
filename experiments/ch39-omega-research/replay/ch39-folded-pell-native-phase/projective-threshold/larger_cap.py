"""Check one witness for every surviving polynomial in the doubled-cap shell."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


DIRECTORY = Path(__file__).resolve().parent
PRIME_POWERS = {9: (3, 2), 25: (5, 2), 361: (19, 2)}


def fingerprint(rows):
    encoded = json.dumps(rows, separators=(",", ":")).encode("ascii")
    return sha256(encoded).hexdigest()


def read_checked(record):
    raw = (DIRECTORY / record["file"]).read_bytes()
    assert sha256(raw).hexdigest() == record["sha256"]
    return json.loads(raw)


def check_larger_cap(model, shell, inputs, capped, context):
    products, reader, seed_vector, seed, edges, columns, endpoint_edges, matches = context
    band = inputs["retention_closed"]
    assert fingerprint(shell) == inputs["shell_polynomials_sha256"]
    assert capped["nonmatching_endpoint_obstruction"](products, reader, seed_vector, shell) == (
        [1, 3, 7, 11, 13, 21, 23]
    )
    certificate = read_checked(inputs["certificate"])
    expected_proofs = read_checked(inputs["residual_checks"])
    witnesses = certificate["witnesses_in_shell_order"]
    assert len(witnesses) == len(shell) == 417
    eval_poly = capped["eval_poly"]
    methods, used_graphs, orbits, residuals = Counter(), {}, {}, {}
    for index, (poly, witness) in enumerate(zip(shell, witnesses)):
        method, *parameters = witness
        methods[method] += 1
        if method == "residual":
            (name,) = parameters
            assert name not in residuals
            residuals[name] = poly
            continue

        modulus, residue = parameters
        assert modulus >= 3 and modulus % 2 and eval_poly(poly, residue) % modulus == 0
        if method == "minus_one_orbit":
            assert residue == -1
            orbits[str(index)] = modulus
        else:
            assert method in ("prime_graphs", "prime_power_graphs")
            assert 0 <= residue < modulus
            key = (modulus, residue)
            assert key not in used_graphs or used_graphs[key] == method
            used_graphs[key] = method
    assert methods == {"prime_graphs": 310, "minus_one_orbit": 97, "prime_power_graphs": 7,
                       "residual": 3}

    arithmetic = certificate["arithmetic"]
    assert set(arithmetic["results"]) == set(map(str, orbits.values()))
    frames = tuple(map(capped["flat"], model["frames_twice"]))
    capped["negative_one_identities"](frames, reader, seed)
    assert capped["check_arithmetic"]({**arithmetic, "excluded": orbits}) == 337

    graph_counts = {(m, h): states for m, h, states in certificate["graphs"]}
    assert len(graph_counts) == len(certificate["graphs"])
    assert graph_counts.keys() == used_graphs.keys()
    graph_metrics, state_metrics = Counter(), Counter()
    for (m, h), expected in graph_counts.items():
        method = used_graphs[m, h]
        prime_power = PRIME_POWERS[m] if method == "prime_power_graphs" else None
        states = capped["closed_graph"](
            m, h, seed, edges, columns, endpoint_edges, matches, prime_power=prime_power
        )
        assert states == expected
        graph_metrics[method] += 1
        state_metrics[method] += states
    assert graph_metrics == {"prime_graphs": 95, "prime_power_graphs": 4}
    assert state_metrics == {"prime_graphs": 338913, "prime_power_graphs": 7656}

    assert residuals.keys() == expected_proofs.keys() == {"rational", "quadratic_one", "quadratic_two"}
    for name, poly in residuals.items():
        verify = run_path(str(DIRECTORY / "larger-cap-proofs" / (name + ".py")))["verify"]
        result = verify(model, poly, band) if name == "quadratic_one" else verify(model, poly)
        assert json.loads(json.dumps(result)) == expected_proofs[name]

    print("Doubled-cap enumeration matched 378 rational and 1,342 quadratic rows "
          "(119 and 364 arithmetic survivors).")
    print("Larger-cap replay excluded all 417 shell survivors using 310 prime-graph witnesses, "
          "97 minus-one orbits, 7 prime-power graph witnesses and 3 residual proofs.")
