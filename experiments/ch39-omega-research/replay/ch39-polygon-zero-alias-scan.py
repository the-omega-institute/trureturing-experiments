"""Count five-site actual-zero aliases using the certified rational outer polygon."""
from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

from flint import acb, acb_mat, arb, ctx

HERE = Path(__file__).resolve().parent
STEM = Path(__file__).stem
SCHEMA = "ch39-polygon-zero-alias-scan/v1"
REFERENCE = 2_852_211_511
REFERENCE_WINDOW = (1_001_884_150, 1_001_884_151)
START, STOP, WIDTH = 1_100_000_000, 300_000_000_000, 250_000_000
PARTS = (STOP - START + WIDTH - 1) // WIDTH
P, Q = -13_177_425, 97_536_874
GRID = 2**52
EPS = Fraction(1, 50_000)
SITES = (0, 6, 9, 11, 14)
INPUTS = {
    "ch39-outer-actual-zero-exact-gauge.json":
        "d50f9b739ce9639d077b33c7df8a29b3417e14b66af232e894e89e9dbe940616",
    "ch39-raw-return-alias-density.json":
        "39b6f3b3c72c0bce060ea388c54a60019b0a7fec10b3a30e89430c14c7759895",
    "ch39-raw-moment-zero-id.json":
        "eccc659b233277047e0b0f2dc09338b0de87f0160615094dc6a7149ed3ed6254",
}


def load_input(name):
    data = (HERE / name).read_bytes()
    if sha256(data).hexdigest() != INPUTS[name]:
        raise ValueError(f"{name} differs from the published input")
    return json.loads(data)


def integer(ball):
    value = ball.unique_fmpz()
    if value is None:
        raise ArithmeticError(f"failed to certify an integer in {ball}")
    return int(value)


def circular(turns):
    return turns - integer((turns + arb(1)/2).floor())


def norm(values):
    result = arb(0)
    for value in values:
        result = result.max(abs(value))
    return result


class Model:
    def __init__(self):
        ctx.prec, ctx.threads = 192, 1
        density = run_path(str(HERE / "ch39-raw-return-alias-density.py"))
        bounds = load_input("ch39-raw-return-alias-density.json")
        prior = load_input("ch39-raw-moment-zero-id.json")
        reference = load_input("ch39-outer-actual-zero-exact-gauge.json")
        record = reference["actual_zeros"][str(REFERENCE)]["arithmetic"]
        assert bounds["ordinal"] == prior["ordinal"] == REFERENCE
        assert tuple(bounds["sites"]) == tuple(prior["native_five_sites"]) == SITES
        assert prior["torus_cover_leaves"] == 2399 and EPS <= Fraction(prior["raw_search_radius"])
        assert record["strip_counts"] == [REFERENCE - 1, REFERENCE]
        lo, hi = (arb(int(m)) * arb(2)**e for m, e in record["height_dyadics"])
        self.href = acb.zeta_zero(REFERENCE).imag
        assert lo < self.href < hi

        self.tau = 2*arb.pi()

        def theta(chord):
            return (1 - arb(chord)/1734).acos()

        self.a = (theta(724) - theta(244))/self.tau
        self.b = (theta(724) - theta(804))/self.tau
        assert self.a > 0 > self.b
        self.r = self.b/self.a
        self.u = circular(self.a*self.href)
        self.d = circular(self.b*self.href)
        U, D = (self.phase(x) for x in (self.u, self.d))
        coefficients = density["native"]["coefficients"](arb(0), arb(0))
        self.rows = [(A*U, B*U*D.conjugate(), C*D) for A, B, C in coefficients.values()]
        assert tuple(coefficients) == SITES

        jacobian = [tuple(map(Fraction, row)) for row in bounds["rounded_jacobian"]]
        entry_error = Fraction(bounds["jacobian_entry_error"])
        curvature = Fraction(bounds["absolute_remainder_quadratic_coefficient"])
        ball = density["ball"]
        for (A, B, C), (ap, aq) in zip(self.rows, jacobian, strict=True):
            assert abs(-2*self.tau*(A+B).imag - ball(ap)) < ball(entry_error)
            assert abs(-2*self.tau*(C-B).imag - ball(aq)) < ball(entry_error)
            assert self.tau**2*(abs(A)+4*abs(B)+abs(C)) < ball(curvature)

        # Replay the published three exact rational contractions from the torus cover.
        radius = Fraction(prior["retained_phase_radius"])
        for _ in range(3):
            error = curvature*radius**2 + 2*radius*entry_error
            outer = density["polygon"](jacobian, EPS+error, radius)
            largest = max(abs(x) for vertex in outer for x in vertex)
            radius = Fraction((largest*10**13).__ceil__(), 10**13)
        assert radius == Fraction(bounds["statistics"][str(EPS)]["local_box_halfwidth_turns"])
        error = curvature*radius**2 + 2*radius*entry_error
        outer = density["polygon"](jacobian, EPS+error, radius)
        self.p_min = min(ball(p).lower() for p, _ in outer)
        self.p_max = max(ball(p).upper() for p, _ in outer)
        projection = [ball(q) - self.r*ball(p) for p, q in outer]
        self.s_min = min(s.lower() for s in projection)
        self.s_max = max(s.upper() for s in projection)
        inequalities = [(ap, aq, EPS+error) for ap, aq in jacobian]
        inequalities += [(-ap, -aq, c) for ap, aq, c in inequalities]
        inequalities += [(0, 1, radius), (0, -1, radius)]
        # The p projection is already inside the two vertical box sides.
        self.line_rows = [(ball(ap) + ball(aq)*self.r, ball(aq), ball(c))
                          for ap, aq, c in inequalities]
        self.geometry = {
            "vertices": [[str(x) for x in vertex] for vertex in outer],
            "box_radius": str(radius),
            "linear_error_bound": str(error),
            "tolerance": str(EPS),
        }
        self.polygon_sha256 = sha256(json.dumps(
            self.geometry, sort_keys=True, separators=(",", ":")
        ).encode()).hexdigest()

    def phase(self, turns):
        return acb(0, self.tau*turns).exp()

    def differences(self, height):
        p = circular(self.a*height - self.u)
        q = circular(self.b*height - self.d)
        X, Y, Z = (self.phase(x)-1 for x in (p, p-q, q))
        return [2*(A*X + B*Y + C*Z).real for A, B, C in self.rows]


def clip_line(p_min, p_max, rows, s):
    """Enclose feasible p for q=r*p+s, using closed inequalities."""
    for slope, aq, limit in rows:
        rhs = limit - aq*s
        if slope > 0:
            p_max = min(p_max, (rhs/slope).upper())
        elif slope < 0:
            p_min = max(p_min, (rhs/slope).lower())
        elif slope*p_min.union(p_max) > rhs:
            return None
        if p_max < p_min:
            return None
    return p_min, p_max


def window_ticks(model, left, right):
    a, r, u, d = model.a, model.r, model.u, model.d
    first = integer((a*left - u - model.p_max).lower().ceil())
    last = integer((a*right - u - model.p_min).upper().floor())
    assert last-first < Q
    if last < first:
        return []
    slope = P-Q*r
    center = Q*(d-r*u) + slope*arb(first).union(arb(last))
    low = integer((center + Q*model.s_min).lower().ceil())
    high = integer((center + Q*model.s_max).upper().floor())
    inverse = pow(P, -1, Q)
    windows = []
    for label in range(low, high+1):
        k = first + (label*inverse-first) % Q
        if k > last:
            continue
        j = (P*k-label)//Q
        assert P*k-Q*j == label
        # The k,j form keeps the lift tied to the original two phases.
        s = r*(k+u)-(j+d)
        clipped = clip_line(model.p_min, model.p_max, model.line_rows, s)
        if clipped is None:
            continue
        p_min, p_max = clipped
        lower = max(((k+u+p_min)/a).lower(), arb(left))
        upper = min(((k+u+p_max)/a).upper(), arb(right))
        if upper < lower:
            continue
        x = integer((lower*GRID).floor())-1
        y = integer((upper*GRID).ceil())+1
        windows.append((x, y))
    windows.sort()
    assert all(a[1] < b[0] for a, b in zip(windows, windows[1:]))
    return windows


@cache
def matrix_shell():
    return run_path(str(HERE / "ch39-arc-relative-determinant.py"))


def matrix_readings(height):
    shell = matrix_shell()
    factors = shell["phases"](height)
    hop = acb_mat(19, 19)
    for i, j, chord, berry in shell["edges"]:
        hop[i, j] = berry*factors.get(chord, 1)
        hop[j, i] = hop[i, j].conjugate()
    cube = hop*hop*hop
    assert all(cube[i, i].imag.contains(0) for i in SITES)
    return [cube[i, i].real for i in SITES]


def direct_replay(model, ordinal, gamma, differences, target):
    ref = matrix_readings(model.href)
    values = matrix_readings(gamma)
    changes = [v-u for u, v in zip(ref, values, strict=True)]
    distance = norm(changes)
    assert all(value.overlaps(check) for value, check in zip(changes, differences, strict=True))
    assert distance < target, f"matrix reconstruction did not certify zero {ordinal}"
    return {
        "reference_readings": [value.str(20) for value in ref],
        "readings": [value.str(20) for value in values],
        "signed_differences": [value.str(20) for value in changes],
        "sup_distance": distance.str(20),
    }


def scan_range(model, left, right, part=None):
    if not 0 < left < right:
        raise ValueError("scan requires positive, increasing integer heights")
    ctx.prec, ctx.threads = 192, 1
    target = arb(EPS.numerator)/EPS.denominator
    windows = window_ticks(model, left, right)
    evidence = sha256(f"{SCHEMA}\n{model.polygon_sha256}\n{left} {right}\n".encode())
    hits = []
    isolation_calls = 0
    considered_zeros = 0

    def count(tick):
        return integer((arb(tick)/GRID).zeta_nzeros())

    for x, y in windows:
        n1, n2 = count(x), count(y)
        assert n1 <= n2
        evidence.update(f"{x} {y} {n1} {n2}\n".encode())
        considered_zeros += n2 - n1
        for n in range(n1+1, n2+1):
            lo, hi, nlo, nhi = x, y, n1, n2
            while hi-lo > 1:
                mid = (lo+hi)//2
                nmid = count(mid)
                isolation_calls += 1
                assert nlo <= nmid <= nhi
                if nmid < n:
                    lo, nlo = mid, nmid
                else:
                    hi, nhi = mid, nmid
            gamma = (arb(lo)/GRID).union(arb(hi)/GRID)
            if gamma < left or gamma > right:
                continue
            assert left < gamma < right, f"unresolved strip boundary at zero {n}"
            changes = model.differences(gamma)
            distance = norm(changes)
            if distance > target:
                continue
            assert distance < target, f"unresolved distance threshold at zero {n}"
            shell = matrix_shell()
            gauge = circular(model.b*gamma)*10**9
            alt_gauge = circular((shell["a"]-shell["b"])*gamma/model.tau)*10**9
            assert gauge.overlaps(alt_gauge)
            hits.append({
                "ordinal": n,
                "dyadic_height": [lo, hi, -52],
                "height_endpoint_counts": [nlo, nhi],
                "raw_distance": distance.str(20),
                "difference_nanoturns": gauge.str(20),
                "prime_two_turns": circular(arb(2).log()*gamma/model.tau).str(20),
                "direct_19x19": direct_replay(model, n, gamma, changes, target),
            })
    assert all(a["ordinal"] < b["ordinal"] for a, b in zip(hits, hits[1:]))
    return {
        "schema": SCHEMA,
        "part": part,
        "height": [left, right],
        "polygon_sha256": model.polygon_sha256,
        "counted_height_windows": len(windows),
        "endpoint_count_calls": 2*len(windows),
        "isolation_count_calls": isolation_calls,
        "candidate_zero_ordinals": considered_zeros,
        "polygon_count_trace_sha256": evidence.hexdigest(),
        "hits": hits,
    }


def scan_part(model, part):
    if not 0 <= part < PARTS:
        raise ValueError(f"part must be in [0, {PARTS-1}]")
    left = START + part*WIDTH
    return scan_range(model, left, min(left+WIDTH, STOP), part)


def check_against_box(result, old):
    assert result["height"] == old["height"]
    assert len(result["hits"]) == len(old["hits"])
    for hit, original in zip(result["hits"], old["hits"], strict=True):
        for field in ("ordinal", "dyadic_height"):
            assert hit[field] == original[field], field
        for field in ("raw_distance", "difference_nanoturns", "prime_two_turns"):
            assert arb(hit[field]).overlaps(arb(original[field])), field


def box_result(part):
    old = run_path(str(HERE / "ch39-shell-zero-alias-census.py"))
    source = HERE / "ch39-outer-actual-zero-exact-gauge.json"
    if part is None:
        return old["scan_range"](0, source, *REFERENCE_WINDOW)
    return old["scan"](part, source)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--part", type=int, help=f"full strip numbered 0 to {PARTS-1}")
    parser.add_argument("--compare", action="store_true", help="also rerun the old box scan")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run without Python -O so the mathematical checks stay enabled")
    if args.part is not None and not 0 <= args.part < PARTS:
        parser.error(f"--part must be in [0, {PARTS-1}]")
    manifest_path = HERE / f"{STEM}.json"
    evidence = None
    if args.part is None or manifest_path.is_file():
        manifest = json.loads(manifest_path.read_bytes())
        evidence = next((row for row in manifest["comparisons"]
                         if row["polygon"]["part"] == args.part), None)
    if args.part is None:
        assert evidence is not None, "missing reference certificate"
    model = Model()
    if args.part is None:
        result = scan_range(model, *REFERENCE_WINDOW)
    else:
        result = scan_part(model, args.part)
    if args.compare or args.part is None:
        old = box_result(args.part)
        ctx.prec = 192
        check_against_box(result, old)
    if evidence is not None:
        assert result == evidence["polygon"], "polygon certificate did not replay"
        if args.compare or args.part is None:
            assert old == evidence["box"], "box certificate did not replay"
    print(json.dumps({"polygon": result, "box": old} if args.compare else result, indent=2))


if __name__ == "__main__":
    main()
