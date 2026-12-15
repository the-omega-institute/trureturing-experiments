"""Exact arithmetic audit of the retained native phase claims."""
from datetime import datetime
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs"
R638 = INPUTS / "r638"
SHORTEST = R638 / "pell-native-shortest"
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"


def read(path):
    return json.loads(path.read_bytes())


def retained():
    for name, origin in read(INPUTS / "origins.json").items():
        assert sha256((INPUTS / name).read_bytes()).hexdigest() == origin["sha256"], name
    for name, origin in read(SHORTEST / "inputs/origins.json").items():
        assert sha256((SHORTEST / "inputs" / name).read_bytes()).hexdigest() == origin["sha256"], name
    report = read(R638 / "batch-report.json")
    assert report["all_workers_waited"] and not report["interrupted"]
    assert (R638 / "batch.exit").read_text().strip() == "0"
    resolved = {entry["flight_id"]: entry for entry in report["resolved_manifest"]["workers"]}
    assert len(report["workers"]) == len(resolved) == 10
    measured = datetime.fromisoformat((R638 / "parallel-measured.utc").read_text().strip())
    for name in ("native-active-pids.txt", "native-codex-pids.txt"):
        lines = (R638 / name).read_text().splitlines()
        assert len({line.split()[0] for line in lines}) == len(lines) == 10
    starts, finishes = [], []
    for worker in report["workers"]:
        flight = worker["flight_id"]
        path = R638 / "receipts" / flight
        receipt = read(path / "status.json")
        assert worker["runner_exit_code"] == receipt["carrier_exit"] == 0
        assert (path / "carrier.exit").read_text().strip() == "0"
        assert receipt["flight_id"] == flight and receipt["status"] == "COMPLETE"
        assert receipt["reason_code"] == "COMPLETE" and receipt["execution_failure"] is None
        assert receipt["work_target"] == resolved[flight]["work_target"]
        start, finish = map(datetime.fromisoformat, (receipt["started_at"], receipt["finished_at"]))
        assert start <= measured <= finish
        assert (finish - start).total_seconds() == receipt["duration_seconds"]
        starts.append(start)
        finishes.append(finish)
        if Path(receipt["work_target"]).name == "pell-native-shortest":
            pell = receipt
            envelope = read(path / "result.json")
            assert set(envelope) == {"conclusion", "log_ref"}
            assert isinstance(envelope["conclusion"], dict)
            assert envelope["log_ref"] == receipt["log_refs"]["stdout"]
            assert (path / "result.json").read_bytes() == (SHORTEST / "result.prepared.json").read_bytes()
            assert (path / "completion.sentinel").read_text().strip() == "complete"
            for replay in ("replay", "replay-verified"):
                assert (SHORTEST / replay / "exit").read_text().strip() == "0"
                assert not (SHORTEST / replay / "stderr").read_bytes()
    return {
        "workers": len(starts), "measured_at": measured.isoformat(),
        "latest_start": max(starts).isoformat(),
        "first_finish": min(finishes).isoformat(),
        "last_finish": max(finishes).isoformat(),
        "pell_started": pell["started_at"], "pell_finished": pell["finished_at"],
        "pell_diagnostic_sizes": read(R638 / "diagnostic-sizes.json"),
    }


def log_interval(x):
    """Positive atanh expansion with a rational geometric tail."""
    h = (x - 1) / (x + 1)
    assert 0 <= h < 1
    value = sum(2 * h ** (2*j+1) / (2*j+1) for j in range(24))
    return value, value + 2 * h**49 / (49 * (1-h*h))


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def scale(interval, x):
    return tuple(sorted(x*a for a in interval))


def ratio(interval, denominators):
    assert denominators[0] > 0
    values = [a/b for a, b in product(interval, denominators)]
    return min(values), max(values)


def format_interval(interval, unit=10**9):
    return [floor(interval[0] * unit), ceil(interval[1] * unit)]


def signed_constants():
    a = F(1, 100)
    p = 1 - a/2 - 2*a*a
    h = 1 / (2-a)
    d = 1 - h*a**3
    q_eta = F(1, 2) + 2*a
    assert q_eta / p < F(53, 100)
    assert (a+h) / d < F(52, 100)
    assert (2+q_eta/2) / p < 3
    assert (1+h/2+h*a*a/2) / d < 2
    assert F(53, 100) * 2 + F(3, 2) < 3
    assert 2 / (1-2*a*a) < 3 and 3*a*a < 1
    assert 3*h + h/8 + h*h*a*a/(2*d) < F(8, 5)
    assert a/4 + F(16, 5)*a*a < F(1, 4)
    assert 8 * F(8, 5) + F(1, 4) < 20


def build_chart():
    native = run_path(str(SHORTEST / "inputs/r623_audit.py"))
    source = (INPUTS / "pinned-model.lean").read_text()
    graph = native["Native"](source)
    a, f = (0, 10), (1, 26)
    identity = native["I2"]
    assert graph.trace(a) == (identity, "00") and graph.trace(f) == (identity, "10")
    center, rows = graph.trace((11,))
    assert rows == "2" and graph.trace(a, center) == (center, "22")
    assert graph.trace((16,), center) == (identity, "0")
    w_by_parity = {}
    for repeat in (34, 35):
        w = (0,)*3 + (8,)*repeat + (1, 37)
        terminal, rows = graph.trace(w)
        assert terminal in graph.positive and rows.count("2") == 1
        for degree in (38, 39):
            wins = read(SHORTEST / f"inputs/C{degree}-jets/stdout")[f"degree{degree}_classes"][0]["endings"]
            assert rows[-(degree-1):] in wins
        w_by_parity[len(w) % 2] = w, rows
    return native, graph, w_by_parity


def exact_matrix_paths(native, graph):
    """Compare physical gate then common pinch then square to the row chart."""
    source = (INPUTS / "pinned-model.lean").read_text()
    gates = [
        tuple(F(x, 2) for x in gate)
        for gate in native["matrices"](source, "private def gateTable", "private theorem gate_eq_table", 2)
    ]
    mm, tr, cong = (native[name] for name in ("mul", "transpose", "congruence"))
    h = (1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, -1, -1, 0, 1, 0)
    seed = (2, 1, 1, -2)
    seed_density = tuple(F(x*y, 10) for x in seed for y in seed)
    path_rows, reverse_rows = [], []
    for word in ((0, 10), (1, 26), (11, 0, 10, 16), (11, 16, 1, 26, 8), (8, 0, 1, 58)):
        for eta in (F(1, 100), F(1, 2**30)):
            density, g = seed_density, native["I"]
            p, q, u, v, t = F(1), F(0), F(4, 5), F(3, 5), F(0)
            rows = graph.trace(word)[1]
            previous_sign = 0
            for addr, row in zip(word, rows, strict=True):
                gate = gates[addr]
                g = mm(gate, g)
                assert graph.labels[tuple(2*x for x in g)] == row
                pinched = tuple(x if i % 5 == 0 else (1-eta)*x
                                for i, x in enumerate(cong(tr(gate), density)))
                squared = mm(pinched, pinched)
                density = tuple(x/sum(squared[::5]) for x in squared)
                old_ratio, old_t = v/u, t/v
                sign = {"0": 1, "1": -1, "2": 0}[row]
                if row == "2":
                    v, t = (1-eta)*v, (1-eta)*t
                    ratio_factor = 1-eta
                    expected_t = q/p*old_t
                else:
                    q, p = eta/2+(1-eta)*q, eta/2+(1-eta)*p
                    u, v, t = (1-eta)*u, (1-eta/2)*v+sign*eta*t/2, (1-eta/2)*t+sign*eta*v/2
                    kappa = eta/(2-eta)
                    ratio_factor = (1-eta/2)/(1-eta)*(1+sign*kappa*old_t)
                    expected_t = q/p*(old_t+sign*kappa)/(1+sign*kappa*old_t)
                norm = p*p+q*q+u*u+v*v+t*t
                p, q, u, v, t = ((p*p+u*u+v*v)/norm, (q*q+t*t)/norm,
                                  2*p*u/norm, 2*p*v/norm, 2*q*t/norm)
                assert cong(h, cong(g, density)) == native["chart"](p, q, u, v, t)
                assert (v/u)/old_ratio == ratio_factor and t/v == expected_t
                assert abs(t/v) <= eta**2 and q <= 2*eta**2
                if row != "2":
                    correction = log_interval(1+abs(sign*kappa*old_t))
                    if sign*kappa*old_t < 0:
                        correction = scale(log_interval(1/(1+sign*kappa*old_t)), -1)
                    residual = add(correction, (-sign*previous_sign*eta**3/8,)*2)
                    assert -F(8, 5)*eta**4 <= residual[0] <= residual[1] <= F(8, 5)*eta**4
                previous_sign = sign
            if graph.trace(word)[0] in graph.positive:
                assert sum(mm(graph.reader, density)[::5]) == 2*(u+v) > 0
        path_rows.append(rows)
        reverse_rows.append(graph.trace(word[::-1])[1])
    assert path_rows != reverse_rows
    return {"chronological": path_rows, "reversed": reverse_rows, "probes": len(path_rows)*2}


def candidate_counts(cap, eta, phase_center, tolerance, h, ell, delta):
    """Outward integer relaxation of the all-word lower-bound lemma."""
    mu = eta**3/8 + F(8, 5)*eta**4
    target = add(h, (phase_center, phase_center))
    k_low = ceil(ratio(add(target, (-tolerance-cap*(delta[1]+mu),)*2), ell)[0])
    k_high = floor(ratio(add(target, (tolerance+cap*mu,)*2), ell)[1])
    candidates = {}
    for k in range(max(k_low, -2*cap), min(k_high, cap)+1):
        low_num = add(add(target, (-tolerance-k*mu,)*2), scale(ell, -k))
        high_num = add(add(target, (tolerance+k*mu,)*2), scale(ell, -k))
        m_low = max(0, ceil(F(-k, 2)), ceil(ratio(low_num, add(delta, (2*mu,)*2))[0]))
        m_high = min((cap-k)//3, floor(ratio(high_num, add(delta, (-2*mu,)*2))[1]))
        if m_low <= m_high:
            candidates[k] = (m_low, m_high)
    return candidates


def finite(w_by_parity):
    eta = F(1, 2**30)
    h = log_interval(F(4, 3))
    ell = log_interval((1-eta/2)/(1-eta))
    delta = log_interval(1+eta**2/(4*(1-eta)))
    q = floor(h[0]/ell[1])
    assert q == floor(h[1]/ell[0]) == 617792545
    m_first = 2107599934
    bands = ((9623527, 10000000), (7123527, 9623526),
             (4623527, 7123526), (2123527, 4623526), (None, 2123526))
    results = []
    for offset, (low_band, high_band) in enumerate(bands):
        m = m_first + offset
        n, s = q+3*m, q+2*m
        upper = F(high_band, 10**7)*eta**2
        lower = F(low_band, 10**7)*eta**2 if low_band is not None else 8*eta**3
        assert not candidate_counts(n-1, eta, 0, upper, h, ell, delta)
        assert candidate_counts(n, eta, 0, upper, h, ell, delta) == {q: (m, m)}
        addresses, rows = w_by_parity[n % 2]
        previous, lag = "0", 0
        sign = {"0": 1, "1": -1, "2": 0}
        for row in rows:
            lag += sign[previous]*sign[row]
            previous = row
        clusters = [m-1] if m % 2 == 0 else [1, m-2]
        assert sum(clusters) == m-1 and all(b > 0 and b % 2 == 1 for b in clusters)
        free_sides = s - len(clusters) - (len(rows)-1)
        assert free_sides > 0 and free_sides % 2 == 0
        nominal = add(add(scale(h, -1), scale(ell, q)), scale(delta, m))
        leading_max = add(nominal, ((free_sides+lag)*eta**3/8,)*2)
        error = F(8, 5)*s*eta**4
        if offset < 4:
            switches = 0
        else:
            step = eta**3/2
            assert leading_max[0] > 0 and leading_max[1] < free_sides//2 * step
            switches = floor(sum(leading_max)/(2*step)+F(1, 2))
        phase = add(leading_max, (-switches*eta**3/2-error, -switches*eta**3/2+error))
        assert -lower < phase[0] <= phase[1] < lower
        results.append({
            "n": n, "m": m, "k": q, "lower_tau": str(lower), "upper_tau": str(upper),
            "lower_tau_over_eta_squared": str(lower/eta**2),
            "upper_tau_over_eta_squared": str(upper/eta**2),
            "phase_over_eta_squared_in_billionths": format_interval(scale(phase, eta**-2)),
            "clusters": clusters, "A_pairs": free_sides//2-switches, "F_pairs": switches,
            "attachment_repeat": len(addresses)-5, "attachment_rows": rows,
        })
    assert results[0]["n"] == 6940592347 and results[-1]["n"] == 6940592359
    return results


if __name__ == "__main__":
    receipt = retained()
    signed_constants()
    native, graph, attachments = build_chart()
    paths = exact_matrix_paths(native, graph)
    print(json.dumps({"model_commit": PIN, "receipts": receipt,
                      "matrix_checks": paths, "dyadic_minima": finite(attachments)},
                     indent=2, allow_nan=False))
