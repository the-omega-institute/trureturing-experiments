"""Arb replay of shared-reference cancellation in the native one-loop model."""

from fractions import Fraction
from itertools import combinations, permutations, product
import json

from flint import acb, acb_mat, arb, ctx


SOURCE = "05efcc1ac314b775c3d8934820d139cfbca8266a"
TARGETS = (99596, 4194321)
REFERENCE = 35
CUTS = {
    35: (24, (1876945321, 1876945322), (-1, 1)),
    99596: (24, (1252427438599, 1252427438600), (1, -1)),
    4194321: (41, (4918464076523573853, 4918464076523573855), (-1, 1)),
}
CHARGES = (1, -4, 6, 2, -3)
MIRRORS = {724: (30, 1), 804: (69, 2)}
SM_BETA = ("41/10", "-19/6", "-7")
REPRESENTATIONS = ((3, 2, "1/6"), (3, 1, "-2/3"), (1, 1, "1"),
                   (3, 1, "1/3"), (1, 2, "-1/2"))
PROJECTION = ((115, -333, 218), (0, -1, 1))
W_FACES = (Fraction(-9, 20), Fraction(-2, 5))
WITNESS_FACES = (Fraction(-56, 100), Fraction(-52, 100))
GUARD = 20000
LIGHT = 9
COPIES = 12
COUNT = LIGHT * (COPIES + 1)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def ball(rational):
    return arb(rational.numerator)/rational.denominator


def ticks(value, scale=10**12):
    value *= scale
    return [int(value.lower().floor().unique_fmpz()),
            int(value.upper().ceil().unique_fmpz())]


def strict_ticks(value):
    lo, hi = ticks(value)
    assert arb(lo)/10**12 < value < arb(hi)/10**12
    return [lo, hi]


def inertia(matrix):
    """Hermitian LDL* with a symmetric permutation and interval sign checks."""
    entries = matrix.tolist()
    active = list(range(len(entries)))
    negative = 0
    while active:
        index = max(active, key=lambda i: abs(entries[i][i].real).lower())
        active.remove(index)
        pivot = entries[index][index].real
        assert pivot < 0 or pivot > 0, "unresolved inertia pivot"
        negative += int(pivot < 0)
        for position, i in enumerate(active):
            factor = entries[i][index]/pivot
            for j in active[:position+1]:
                updated = entries[i][j]-factor*entries[j][index].conjugate()
                entries[i][j] = updated
                entries[j][i] = updated.conjugate()
    return negative


class NativeArcs:
    def __init__(self):
        radius_squared = 867
        outer = sorted(set(permutations((1, 5, 29))))
        inner = sorted(set(permutations((13, 13, 23))))
        shell = {z for z in product(range(30), repeat=3) if dot(z, z) == radius_squared}
        sites = outer+inner+sorted(shell.difference(outer, inner))
        assert len(sites) == 19
        self.potential = []
        for point in sites:
            total = sum(point)
            self.potential.append(20000*(total-35)*(total-49)**2-6-arb(2)*(total-35)/7)
        self.edges = []
        pole = (17, 17, 17)
        for i, j in combinations(range(19), 2):
            x, y = sites[i], sites[j]
            chord = 2*(radius_squared-dot(x, y))
            if chord > 804:
                continue
            cross = [x[(k+1)%3]*y[(k+2)%3]-x[(k+2)%3]*y[(k+1)%3] for k in range(3)]
            real = radius_squared*(radius_squared+dot(pole, x)+dot(x, y)+dot(y, pole))
            geometric = acb(real, -arb(radius_squared).sqrt()*dot(pole, cross))
            sign = -1 if chord == 200 else 1
            self.edges.append((i, j, chord, sign*geometric/abs(geometric)))
        assert len(self.edges) == 135
        theta = {d: (1-arb(d)/(2*radius_squared)).acos()
                 for d in {244, *(d for _, _, d, _ in self.edges)}}
        rho = 104*arb.pi()**2/(100*460**2*theta[804])
        self.weights = {d: rho*angle for d, angle in theta.items()}
        self.slopes = {d: theta[d]-theta[244] for d in MIRRORS}
        self.mirrors = {d: acb(a, arb(3).sqrt()*b)/arb(a*a+3*b*b).sqrt()
                        for d, (a, b) in MIRRORS.items()}

    def coefficients(self, energy):
        result = {}
        for chord, weight in self.weights.items():
            if energy == 0:
                result[chord] = (arb(1), arb(1))
            else:
                t = (energy*weight).sqrt()
                assert 0 < t < arb.pi()
                coupling = t/t.sin()
                result[chord] = (coupling*t.cos(), coupling)
        return result

    def check_all_phases(self):
        assert sum(i < LIGHT <= j for i, j, _, _ in self.edges) == 66
        assert min(self.potential[LIGHT:]) > 959990
        assert arb(66)/(959990-16) < arb("0.00007")
        largest_weight = max(self.weights.values())
        assert 18*largest_weight < arb(".001") and 16*largest_weight < 1
        assert GUARD*largest_weight < arb.pi()**2
        coefficients = self.coefficients(arb(GUARD))
        shape = (1,)*6+(2,)*3
        margins = []
        upper_log_product = arb(0)
        for vertex in range(19):
            outgoing = [(j if i == vertex else i, d) for i, j, d, _ in self.edges
                        if vertex in (i, j)]
            assert len(outgoing) <= 18
            if vertex < LIGHT:
                neighbors = [j for j, _ in outgoing if j < LIGHT]
                assert self.potential[vertex]+len(outgoing) == len(neighbors)
                assert len(neighbors)*shape[vertex]+sum(shape[j] for j in neighbors) <= 13*shape[vertex]
                upper_log_product += arb(len(neighbors)).log()
            center = self.potential[vertex]-GUARD+sum(coefficients[d][0] for _, d in outgoing)
            radius = sum(coefficients[d][1] for _, d in outgoing)
            margin = (-center if vertex < LIGHT else center)-radius
            assert margin > 0
            margins.append(margin)

        # Recheck the public fixed-edge Schur floor with one common rational probe.
        floor = arb(".000639")
        lower_log_products = []
        for charge in CHARGES:
            assert all(0 < (unit**charge).real < 1 for unit in self.mirrors.values())
            fixed = acb_mat(LIGHT, LIGHT)
            for i in range(LIGHT):
                fixed[i, i] = -arb(".00007")
            for i, j, chord, geometric in self.edges:
                if j < LIGHT and chord not in MIRRORS:
                    fixed[i, i] += 1
                    fixed[j, j] += 1
                    fixed[i, j] = -geometric**charge
                    fixed[j, i] = fixed[i, j].conjugate()
            floor_trial = acb_mat(fixed)
            for i in range(LIGHT):
                floor_trial[i, i] -= arb("1.001")*floor
            assert inertia(floor_trial) == 0
            determinant = fixed.det()
            assert determinant.imag.contains(0) and determinant.real > 0
            lower_log_products.append(determinant.real.log()-LIGHT*arb("1.001").log())
        return lower_log_products, upper_log_product, {
            "light_energy_strict_lower_e12": 639000000,
            "light_energy_strict_upper": 13,
            "light_rank_per_species_per_tower": LIGHT,
            "heavy_energy_strict_lower": GUARD,
            "guard_disk_margin_lower_e12": min(ticks(margin)[0] for margin in margins),
            "first_dirichlet_pole_e12": ticks(arb.pi()**2/largest_weight),
        }

    def light_levels(self, height, charge):
        phase = {d: acb(0, 2*height*slope).exp() for d, slope in self.slopes.items()}
        links = []
        for _, _, d, geometric in self.edges:
            link = (geometric*phase.get(d, 1))**charge
            if d in MIRRORS:
                link *= (self.mirrors[d]**charge).real
            links.append(link)

        def count(energy):
            coefficients = self.coefficients(energy)
            pencil = acb_mat(19, 19)
            for j, potential in enumerate(self.potential):
                pencil[j, j] = potential-energy
            for (i, j, d, _), link in zip(self.edges, links, strict=True):
                diagonal, coupling = coefficients[d]
                pencil[i, i] += diagonal
                pencil[j, j] += diagonal
                pencil[i, j] = -coupling*link
                pencil[j, i] = pencil[i, j].conjugate()
            return inertia(pencil)

        assert count(arb(0)) == 0 and count(arb(13)) == count(arb(GUARD)) == LIGHT
        levels = []
        for rank in range(LIGHT):
            lo, hi = arb(0), arb(13)
            for _ in range(62):
                mid = (lo+hi)/2
                if count(mid) <= rank:
                    lo = mid
                else:
                    hi = mid
            assert (count(lo), count(hi)) == (rank, rank+1)
            level = lo.union(hi)
            assert 0 < level < 13 and (not levels or levels[-1] < level)
            levels.append(level)
        return levels


def certify_height(number):
    bits, cut, signs = CUTS[number]
    with ctx.workprec(192):
        endpoints = [arb(k)/2**bits for k in cut]
        counts = [int(t.zeta_nzeros().unique_fmpz()) for t in endpoints]
        assert counts == [number-1, number]
        for t, sign in zip(endpoints, signs, strict=True):
            phase = acb(arb(1)/4, t/2).lgamma().imag-t*arb.pi().log()/2
            hardy = acb(arb(1)/2, t).zeta()*acb(0, phase).exp()
            assert hardy.imag.contains(0) and sign*hardy.real > 0
        zero = acb.zeta_zero(number)
        assert zero.real == arb(1)/2 and endpoints[0] < zero.imag < endpoints[1]
        return zero.imag, {"denominator_bits": bits, "numerators": cut,
                           "strip_counts": counts, "hardy_Z_signs": signs}


def shift(w, derivative=0):
    up, electron, down, numerator = 1+5*w, 1-5*w, 1+4*w, 1-w
    if derivative == 0:
        assert up < 0 and electron > 0 and down < 0 and numerator > 0
        return (arb(0), (-up).log(), electron.log(), (numerator/(-down)).log(), arb(0))
    if derivative == 1:
        return (0, 5/up, -5/electron, -1/numerator-4/down, 0)
    if derivative == 2:
        return (0, -25/up**2, -25/electron**2, -1/numerator**2+16/down**2, 0)
    assert derivative == 3
    return (0, 250/up**3, -250/electron**3, -2/numerator**3-128/down**3, 0)


class OneLoop:
    def __init__(self):
        self.w_faces = tuple(map(ball, W_FACES))
        self.L_faces = tuple(k*arb(10).log() for k in (12, 13))
        self.source = [4*arb.pi()/arb(g)**2 for g in (".467453", ".63811", "1.0583")]
        self.b0 = [ball(Fraction(x))/(2*arb.pi()) for x in SM_BETA]
        self.beta = []
        for color, weak, hypercharge in REPRESENTATIONS:
            casimir = (Fraction(3, 5)*Fraction(hypercharge)**2,
                       Fraction(3, 4) if weak == 2 else Fraction(0),
                       Fraction(4, 3) if color == 3 else Fraction(0))
            self.beta.append(tuple(color*weak*c/(3*d) for c, d in zip(casimir, (1, 3, 8), strict=True)))
        assert all(sum(col) == Fraction(2, 3) for col in zip(*self.beta, strict=True))
        self.b = [tuple(ball(x)/(2*arb.pi()) for x in row) for row in self.beta]
        self.projected_b = tuple(zip(*(self.project(row) for row in self.b), strict=True))
        assert dot(PROJECTION[0], tuple(map(Fraction, SM_BETA))) == 0
        self.d = 23/(12*arb.pi())
        assert (self.project(self.b0)[1]+self.d).contains(0)

    @staticmethod
    def project(vec):
        return (dot(PROJECTION[0], vec)/128, dot(PROJECTION[1], vec))

    def H(self, w, derivative=0):
        return tuple(COUNT*dot(row, shift(w, derivative)) for row in self.projected_b)

    def check_thresholds(self):
        # Each nonconstant shift is monotone on the window, as checked below.
        shifts = [lo.union(hi) for lo, hi in zip(*(shift(w) for w in self.w_faces), strict=True)]
        light_floor = arb(".000639").log()/2-arb(32).log()
        light_ceiling = arb(13).log()/2-arb(32).log()
        heavy_floor = arb(GUARD).log()/2-arb(32).log()
        first = min((light_floor+s).lower() for s in shifts)
        last = max((light_ceiling+s).upper() for s in shifts)
        heavy = min((heavy_floor+s).lower() for s in shifts)
        assert self.L_faces[0]+first > 0 and -8 < first and last < 0 < heavy
        return {"open_per_species": [COUNT]*len(CHARGES),
                "light_offsets_e12": [ticks(first)[0], ticks(last)[1]],
                "heavy_offset_lower_e12": ticks(heavy)[0]}

    def derivative_bounds(self):
        for i in range(128):
            w0, w1 = W_FACES
            lo, hi = (ball(w0+(w1-w0)*Fraction(k, 128)) for k in (i, i+1))
            w = lo.union(hi)
            slope = shift(w, 1)
            assert slope[1] < 0 and slope[2] < 0 < slope[3]
            h1, h2 = self.H(w, 1)
            h11, h22 = self.H(w, 2)
            assert h1 < 0 < h2 and h22 > 0
            assert self.H(w, 3)[0] > 0
            assert -h22*h1+h2*h11 > 0  # Numerator of (H2'/(-H1'))'.
        lo, hi = self.w_faces
        peak = bracket(lambda w: self.H(w, 2)[0], lo, hi)
        m = self.m
        return peak, m(lo).min(m(hi)).union(m(peak)), self.H(lo, 1)[1].union(self.H(hi, 1)[1])

    def m(self, w):
        return -self.H(w, 1)[0]

    def ratio(self, w):
        h1, h2 = self.H(w, 1)
        return h2/(-h1)

    def term_from_logs(self, logs):
        return tuple(dot(row, logs) for row in zip(*self.b, strict=True))

    def exclude_original_window(self, log_sums, lower_products, upper_product):
        row = self.projected_b[0]
        terms = []
        for coefficient, lower_product in zip(row, lower_products, strict=True):
            assert coefficient < 0 or coefficient > 0
            log_product = lower_product if coefficient < 0 else upper_product
            terms.append(coefficient*log_product/2)
        reference_upper = sum(terms)  # P annihilates the common -9 log(32) term.
        window_upper = self.project(self.source)[0]+self.H(self.w_faces[0])[0]
        residuals = {}
        for target in TARGETS:
            target_term = COPIES*self.project(self.term_from_logs(log_sums[target]))[0]
            everywhere = window_upper+target_term+reference_upper
            ref35 = self.project(self.term_from_logs(log_sums[REFERENCE]))[0]
            assert everywhere < 0 and window_upper+target_term+ref35 < 0
            residuals[target] = {"all_reference_P1A_upper_e12": ticks(everywhere)[1],
                                 "reference_35_P1A_upper_e12": ticks(window_upper+target_term+ref35)[1]}
        return {"arbitrary_reference_P1_term_upper_e12": ticks(reference_upper)[1],
                "target_residuals": residuals}

    def witness(self, target, reference):
        logs = [COPIES*x+y for x, y in zip(target, reference, strict=True)]
        spectrum = self.term_from_logs(logs)
        base = tuple(x+y for x, y in zip(self.source, spectrum, strict=True))
        offset1, offset2 = self.project(base)
        faces = tuple(map(ball, WITNESS_FACES))
        assert faces[1] < self.w_faces[0]
        assert self.H(faces[0].union(faces[1]), 1)[0] < 0
        w = bracket(lambda p: -offset1-self.H(p)[0], *faces)
        length = -(offset2+self.H(w)[1])/self.d
        assert faces[0] < w < faces[1]
        assert self.L_faces[0] < length < self.L_faces[1]
        shifts = shift(w)
        lower = arb(".000639").log()/2-arb(32).log()
        upper = arb(13).log()/2-arb(32).log()
        heavy = arb(GUARD).log()/2-arb(32).log()
        assert all(-length < lower+s and upper+s < 0 < heavy+s for s in shifts)
        shifted = self.term_from_logs([COUNT*s for s in shifts])
        endpoint = [a-b*length+c for a, b, c in zip(base, self.b0, shifted, strict=True)]
        assert all(a > 0 for a in self.source+endpoint) and all(v.contains(0) for v in self.project(endpoint))
        return w, length, {"w_e12": ticks(w), "L_e12": ticks(length),
                           "Q_GeV": ticks(1000*length.exp(), 1),
                           "inverse_alpha_2_e12": ticks(endpoint[1])}


def bracket(increasing, lo, hi):
    """Strict endpoint signs certify containment for every admissible input."""
    assert increasing(lo) < 0 < increasing(hi)
    for _ in range(50):
        mid = ((lo+hi)/2).mid()
        value = increasing(mid)
        if value < 0:
            lo = mid
        elif value > 0:
            hi = mid
        else:
            break
    assert hi-lo < arb("2e-10"), "unresolved root bracket"
    return lo.union(hi)


def separation(model, k, peak):
    k1, k2 = k
    assert k1 < 0 and k2 < 0
    lo, hi = model.w_faces
    h = model.H

    def right_of(a):
        return bracket(lambda b: h(a)[0]-h(b)[0]+k1, lo, hi)

    def left_of(b):
        return bracket(lambda a: h(b)[0]-h(a)[0]-k1, lo, hi)

    def length_gap(a, b):
        return (-k2+h(b)[1]-h(a)[1])/model.d

    left_b, right_a = right_of(lo), left_of(hi)
    left_w, right_w = lo-left_b, right_a-hi
    left_L, right_L = length_gap(lo, left_b), length_gap(right_a, hi)
    assert right_w < left_w < 0 and 0 < left_L < right_L

    # The unique stationary width has m(a)=m(b) across the single maximum.
    critical_a = bracket(lambda a: model.m(a)-model.m(right_of(a)),
                         arb("-.44"), arb("-.425"))
    critical_b = right_of(critical_a.lower()).union(right_of(critical_a.upper()))
    assert critical_a < peak < critical_b
    critical_w = critical_a-critical_b
    assert left_w < critical_w < 0
    w_range = right_w.union(critical_w)
    L_range = left_L.union(right_L)

    ratio_low, ratio_high = model.ratio(lo), model.ratio(hi)
    assert 0 < ratio_low < ratio_high and -k2 < -k1
    equal_budget = (-k2-ratio_low*k1)/(1+ratio_low)
    budget = arb(".0165")
    assert budget < equal_budget and budget < -k1
    min_delta_L = (-k2-ratio_low*k1-(1+ratio_low)*budget)/model.d
    assert min_delta_L > 0
    return w_range, L_range, {
        "K_e12": [ticks(x) for x in k],
        "secant_ratio_range_e12": ticks(ratio_low.union(ratio_high)),
        "minus_P2_b0_e12": ticks(model.d),
        "left_window_endpoint": {"w_a_minus_w_b_e12": ticks(left_w), "L_a_minus_L_b_e12": ticks(left_L)},
        "right_window_endpoint": {"w_a_minus_w_b_e12": ticks(right_w), "L_a_minus_L_b_e12": ticks(right_L)},
        "stationary_width": {"w_a_e12": ticks(critical_a), "w_b_e12": ticks(critical_b),
                             "w_a_minus_w_b_e12": ticks(critical_w)},
        "strict_w_a_minus_w_b_e12": strict_ticks(w_range),
        "strict_L_a_minus_L_b_e12": strict_ticks(L_range),
        "strict_Q_a_over_Q_b_e12": strict_ticks(L_range.exp()),
        "equal_projected_error_budget_e12": ticks(equal_budget),
        "conservative_projected_error_box_e12": 16500000000,
        "L_gap_lower_with_conservative_error_box_e12": ticks(min_delta_L)[0],
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    ctx.prec, ctx.threads = 160, 1
    arcs = NativeArcs()
    lower_products, upper_product, guard = arcs.check_all_phases()
    model = OneLoop()
    peak, m, h2 = model.derivative_bounds()
    thresholds = model.check_thresholds()
    records, log_sums = {}, {}
    for number in (REFERENCE, *TARGETS):
        height, cut = certify_height(number)
        levels = [arcs.light_levels(height, q) for q in CHARGES]
        records[number] = {"height": cut, "light_energies_e12": [[ticks(x) for x in row] for row in levels]}
        log_sums[number] = [sum(x.log()/2-arb(32).log() for x in row) for row in levels]

    a, b = TARGETS
    log_gaps = [COPIES*(x-y) for x, y in zip(log_sums[a], log_sums[b], strict=True)]
    k = model.project(model.term_from_logs(log_gaps))
    _, _, comparison = separation(model, k, peak)
    exclusion = model.exclude_original_window(log_sums, lower_products, upper_product)
    wa, La, root_a = model.witness(log_sums[a], log_sums[REFERENCE])
    wb, Lb, root_b = model.witness(log_sums[b], log_sums[REFERENCE])
    assert wa < wb and La > Lb

    print(json.dumps({"source_commit": SOURCE, "charge_order": CHARGES,
                      "target_order": TARGETS, "reference_witness": REFERENCE,
                      "native_threshold_guard": guard, "thresholds": thresholds,
                      "H1_prime_e12": ticks(-m), "H2_prime_e12": ticks(h2),
                      "H1_prime_minimizer_e12": ticks(peak), "comparison": comparison,
                      "certified_native_spectra": records,
                      "original_window_exclusion": exclusion,
                      "outside_w_window_one_loop_roots": {a: root_a, b: root_b}},
                     sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
