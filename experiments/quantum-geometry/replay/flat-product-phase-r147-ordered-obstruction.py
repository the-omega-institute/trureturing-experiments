"""Replay the R147 reachable shot-25/26 ordered-state obstruction."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

BORN_SOURCE = 'flat-product-phase-product-converse.py'
BORN_SHA256 = 'e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397'
IDLE = (0, 0)
SINGLETON = (3, 4)
MATCH = (IDLE,) * 2 + (SINGLETON,) * 24
WITNESS = (1, 1, 1, 1)

A, B, N = F(14, 125), F(6, 125), F(21, 25)
s, r = F(52363, 10**9), F(13, 250000)
a, b, h, l = A - r, B + r, A - s, B + s
delta = s - r
phi = delta / (a - b)
alpha, beta = a * phi, b * phi
c = alpha + beta
kappa = delta + 2*c
SYMBOLS = ('l', 'h', 'N', 'star')
P = (l, h, N, F(0))
Q = (l - c, h - delta, N - c, kappa)
U = (l - alpha, h - beta, N, c)
LAWS = {'P_anchor': P, 'Q_target': Q}


def controller(reports):
    """Return the next setting or the terminal decision on a stopped history."""
    paid = len(reports)
    if reports != MATCH[:paid]:
        return -1
    if paid == len(MATCH):
        return 1
    return MATCH[paid]


def born_audit(source_dir):
    path = source_dir / BORN_SOURCE
    source = path.read_bytes()
    if sha256(source).hexdigest() != BORN_SHA256:
        raise SystemExit(f'Born source hash mismatch: {path}')
    model = {'__name__': 'pinned_phase_born_model'}
    exec(compile(source, str(path), 'exec'), model)
    basis, density, born = (model[key] for key in ('basis', 'density', 'born'))
    assert IDLE not in model['EDGE_SETTINGS'].values()
    edge = model['REGISTRY'][-1]
    assert model['EDGE_SETTINGS'][edge] == SINGLETON
    assert len(model['FIXTURES']) == 16 and WITNESS in model['FIXTURES']
    ports = tuple(product(range(5), repeat=2))
    groups = {}
    for fixture in model['FIXTURES']:
        matrix = density(fixture)
        for setting in (IDLE, SINGLETON):
            probabilities = {}
            for report in ports:
                left, right = (basis(mid)[j] for mid, j in zip(setting, report))
                probabilities[report] = born(matrix, left[0], right[0])
            assert sum(probabilities.values()) == 1
            if setting == IDLE:
                assert set(probabilities.values()) == {F(1, 25)}
                continue
            by_group = {group: tuple(p for p in ports if probabilities[p] == prob)
                        for group, prob in (('+', A/2), ('-', B/2), ('N', N/21))}
            assert tuple(map(len, by_group.values())) == (2, 2, 21)
            sign = fixture[-1]
            assert SINGLETON in by_group['+' if sign == 1 else '-']
            if sign in groups:
                assert groups[sign] == by_group
            groups[sign] = by_group
    for n in range(len(MATCH)):
        assert controller(MATCH[:n]) == (IDLE if n < 2 else SINGLETON)
        for port in ports:
            if port != MATCH[n]:
                assert controller(MATCH[:n] + (port,)) == -1
    assert controller(MATCH) == 1
    return groups


def decoder(score):
    """Return grouped (successor, retained, shown) cells and one kernel on l,h,N,star."""
    if abs(score) < 22:
        cells = ((score+1, '+', '+'), (score-1, '-', '-'), (score, 'N', 'N'),
                 (score-1, '-', '+'), (score+1, '+', '-'))
        kernels = ({1: 1}, {0: 1}, {2: 1},
                   {0: (U[1]-Q[1])/kappa, 1: (U[0]-Q[0])/kappa,
                    2: c/kappa, 3: alpha/kappa, 4: beta/kappa})
    elif score == 22:
        cells = ((23, '+', '+'), (22, '+', '+'), (21, '-', '-'),
                 (22, 'N', '-'), (22, 'N', 'N'), (21, '-', 'N'), (22, 'N', '+'))
        kernels = ({2: 1}, {0: (h-l)/h, 1: l/h}, {4: 1},
                   {0: delta*(h-l)/(h*kappa), 1: delta*l/(h*kappa),
                    3: (c-delta)/kappa, 5: c/kappa, 6: delta/kappa})
    elif score == -22:
        split = (c-delta)/(c/l-delta/h)
        assert 0 < split < l < h
        cells = ((-22, '-', '-'), (-21, '+', '+'), (-22, '-', '+'),
                 (-22, 'N', 'N'), (-21, '+', 'N'), (-22, 'N', '+'))
        kernels = ({0: 1-split/l, 1: split/l}, {0: split/h, 1: 1-split/h}, {3: 1},
                   {2: delta/kappa, 4: c/kappa, 5: c/kappa})
    else:
        assert score == 23
        # The disclosed score is absorbing. The anchor retains its group.
        # At the target the generic singleton transport takes delta from - to +.
        cells = ((23, '+', '+'), (23, '-', '-'), (23, 'N', 'N'), (23, '-', '+'))
        kernels = ({1: 1}, {0: 1}, {2: 1},
                   {0: delta/kappa, 1: (c-delta)/kappa, 2: c/kappa, 3: delta/kappa})
    for kernel in kernels:
        assert min(kernel.values()) >= 0 and sum(kernel.values()) == 1
        assert set(kernel) <= set(range(len(cells)))
    return cells, kernels


def grouped_row(score, law):
    cells, kernels = decoder(score)
    return {cell: sum(mass * kernel.get(i, 0) for mass, kernel in zip(law, kernels))
            for i, cell in enumerate(cells)}


def fine_row(grouped, groups):
    return {(dest, kept, label): mass / len(groups[shown])
            for (dest, kept, shown), mass in grouped.items() for label in groups[shown]}


def project(row, key):
    out = defaultdict(F)
    for cell, mass in row.items():
        if mass:
            out[key(cell)] += mass
    return dict(out)


def call(anchor, target, cutoff):
    return sum(max(F(0), target.get(cell, 0) - cutoff*anchor.get(cell, 0))
               for cell in anchor.keys() | target.keys())


def compare_rows(rows, fine):
    cap, interior = (rows[z] for z in (22, 20))
    cap_fine, interior_fine = (fine[z] for z in (22, 20))
    # Every finite likelihood ratio is a knot. Above the largest knot
    # the call is constant and equals the mass on the target-only cells.
    knots = sorted({F(0), F(1)} | {q[cell]/p[cell] for p, q in (cap, interior)
                                    for cell in p if p[cell]})
    samples = []
    for cutoff in knots:
        cap_call, interior_call = call(*cap, cutoff), call(*interior, cutoff)
        assert cap_call == call(*cap_fine, cutoff)
        assert interior_call == call(*interior_fine, cutoff)
        assert cap_call >= interior_call
        samples.append(dict(u=str(cutoff), cap=str(cap_call), interior=str(interior_call)))
    assert call(*cap_fine, F(1)) == 2*c == F(363, 199675000)
    assert call(*interior_fine, F(1)) == c == F(363, 399350000)
    p, q = cap
    assert {cell: mass for cell, mass in q.items() if mass and not p.get(cell)} == {
        (22, 'N', '-'): c-delta, (21, '-', 'N'): c, (22, 'N', '+'): delta}
    return dict(knots=samples, at_one=dict(interior=str(c), agreeing_cap=str(2*c)))


def path_probability(law, groups, block, after_shot25=None):
    # Fix h at every shot except the designated interior star defect, if any.
    # The two idle fine draws are independent and leave the score at zero.
    mass = (law[1]/25)**2
    score, mask, defects, retained = 0, [], 0, []
    word = list(block) + (['h'] if after_shot25 is not None else [])
    for i, symbol in enumerate(word):
        cells, kernels = decoder(score)
        kernel = kernels[SYMBOLS.index(symbol)]
        dest = (score+1 if symbol == 'h' else score-1) if i < 22 else after_shot25
        kept = '+' if symbol == 'h' else '-'
        cell = cells.index((dest, kept, '+'))
        assert MATCH[i+2] in groups['+']
        assert controller(MATCH[:i+2]) == SINGLETON
        mass *= law[SYMBOLS.index(symbol)] * kernel[cell] / len(groups['+'])
        if symbol == 'star':
            mask.append(i+3)
            defects += int(dest == score-1)
        score = dest
        retained.append(kept)
    return mass, score, tuple(mask), defects, tuple(retained)


def stopped_law(groups, fine_rows):
    result = {}
    for index, (name, law) in enumerate(LAWS.items()):
        success, scores_after = {}, {}
        for z in (1, -1):
            shown_group = '+' if z == 1 else '-'
            marginal = (h if z == 1 else l) if law == P else (a if z == 1 else b)
            label_prob = marginal / len(groups[z][shown_group])
            incoming = {0: F(1, 625)}
            for shot in range(3, 27):
                assert controller(MATCH[:shot-1]) == SINGLETON
                next_scores = defaultdict(F)
                for score, mass in incoming.items():
                    for (dest, _, label), weight in fine_rows[z][score][index].items():
                        if label == MATCH[shot-1] and weight:
                            next_scores[dest] += mass*weight
                assert sum(next_scores.values()) == F(1, 625)*label_prob**(shot-2)
                incoming = next_scores
                if z == 1 and shot in (24, 25):
                    scores_after[shot] = dict(incoming)
            success[z] = sum(incoming.values())
        risk = sum(success[z] if x*y*mark*z == -1 else 1-success[z]
                   for x, y, mark, z in product((-1, 1), repeat=4))/16
        assert risk == F(1, 2)
        result[name] = (str(risk), scores_after)
    return result


def successor_events(fine):
    label = SINGLETON
    output = {}
    for z in (23, 22):
        tests = {}
        for name, row in zip(LAWS, fine[z]):
            to_cap = row.get((22, '+', label), F(0))
            to_disclosed = row.get((23, '+', label), F(0))
            displayed = sum(mass for (_, _, shown), mass in row.items() if shown == label)
            assert to_cap == (F(48052363, 2*10**9) if z == 22 else 0)
            assert to_disclosed == ((h-l)/2 if z == 22 else h/2)
            assert displayed == (h/2 if name == 'P_anchor' else a/2)
            tests[name] = dict(successor_22_kept_plus=str(to_cap),
                               successor_23_kept_plus=str(to_disclosed),
                               new_disclosure_kept_plus=str(to_disclosed if z == 22 else F(0)),
                               displayed_only=str(displayed))
        output[z] = tests
    return output


def row_certificate(rows, groups):
    def entries(z):
        p, q = rows[z]
        return [dict(successor=dest, retained=kept, displayed_group=shown,
                     P_group=str(p.get((dest, kept, shown), F(0))),
                     Q_group=str(q.get((dest, kept, shown), F(0))),
                     P_each_fine=str(p.get((dest, kept, shown), F(0))/len(groups[shown])),
                     Q_each_fine=str(q.get((dest, kept, shown), F(0))/len(groups[shown])))
                for dest, kept, shown in sorted(p.keys() | q.keys())
                if p.get((dest, kept, shown)) or q.get((dest, kept, shown))]
    return {z: entries(z) for z in (20, 22, 23)}


def main():
    if not __debug__:
        raise SystemExit('Run with Python assertions enabled.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir', type=Path, default=Path(__file__).resolve().parent,
                        help=f'directory containing the pinned {BORN_SOURCE}')
    args = parser.parse_args()
    groups = born_audit(args.source_dir)
    for law in (P, Q, U):
        assert min(law) >= 0 and sum(law) == 1
    assert alpha-beta == delta and r*10**6 == 52
    rows = {z: tuple(grouped_row(z, law) for law in LAWS.values()) for z in range(-22, 24)}
    nominal = {'+': A, '-': B, 'N': N}
    p_marginal = {'+': h, '-': l, 'N': N}
    q_marginal = {'+': a, '-': b, 'N': N}
    fine = {sign: {z: tuple(fine_row(row, by_group) for row in pair)
                   for z, pair in rows.items()} for sign, by_group in groups.items()}
    for z, (p, q) in rows.items():
        assert project(p, lambda cell: cell[:2]) == project(q, lambda cell: cell[:2])
        for sign, by_group in groups.items():
            for row, marginal, radius in zip(fine[sign][z], (p_marginal, q_marginal), (s, r)):
                assert sum(row.values()) == 1 and min(row.values()) >= 0
                shown = project(row, lambda cell: cell[2])
                assert shown == {port: marginal[group]/len(ports)
                                 for group, ports in by_group.items() for port in ports}
                assert sum(abs(shown[port] - nominal[group]/len(ports))
                           for group, ports in by_group.items() for port in ports)/2 == radius

    call_result = compare_rows(rows, fine[1])
    theta = (P[0]/Q[0])**21 * (P[1]/Q[1])**19 * (P[2]/Q[2])**239
    assert theta*(Q[1]/h)**25 > 1
    block = ('h',)*22
    defect = path_probability(Q, groups[1], ('h',)*21+('star',))
    assert defect[0] > 0 and defect[1:] == (20, (24,), 1, ('+',)*21+('-',))
    prefix = {name: path_probability(law, groups[1], block) for name, law in LAWS.items()}
    assert all(data[0] > 0 and data[1:] == (22, (), 0, ('+',)*22) for data in prefix.values())

    masses = {}
    for name, law in LAWS.items():
        masses[name] = {}
        for dest in (23, 22):
            prob, score, mask, defects, kept = path_probability(law, groups[1], block, dest)
            coefficient = h-l if dest == 23 else l
            assert prob == prefix[name][0]*law[1]*coefficient/(2*h) > 0
            assert (score, mask, defects, kept) == (dest, (), 0, ('+',)*23)
            masses[name][dest] = prob
    assert all(masses['Q_target'][dest] > masses['P_anchor'][dest]/theta for dest in (23, 22))
    assert controller(MATCH[:25]) == SINGLETON

    interior_cells, interior_kernels = decoder(20)
    good = Q[1] * interior_kernels[1][interior_cells.index((21, '+', '+'))]/2
    benign_star = Q[3] * interior_kernels[3][interior_cells.index((21, '+', '+'))]/2
    reversed_star = Q[3] * interior_kernels[3][interior_cells.index((19, '-', '+'))]/2
    assert (good, benign_star, reversed_star) == (Q[1]/2, (U[1]-Q[1])/2, alpha/2)
    assert min(good, benign_star, reversed_star) > 0
    assert good + benign_star + reversed_star == a/2
    risks = stopped_law(groups, fine)
    assert risks['P_anchor'][1][24][22] == (h/2)**22/625
    assert risks['Q_target'][1][24][22] == (good+benign_star)**22/625
    for index, (name, _) in enumerate(LAWS.items()):
        assert risks[name][1][25][23] == risks[name][1][24][22]*rows[22][index][23, '+', '+']/2
    assert rows[22][0][22, 'N', '+'] == 0 and rows[22][1][22, 'N', '+'] == delta
    signed_only = (good+benign_star)**22*delta/(2*625)
    assert 0 < signed_only < F(1, 10**35)
    cylinder_bound = ((a/2)**22+(h/2)**22/theta)/625
    assert cylinder_bound < F(1, 10**29)

    result = dict(
        born_source_sha256=BORN_SHA256, fixture=WITNESS,
        radii=dict(anchor=str(s), target=str(r)), source_order=SYMBOLS,
        source_laws={name: list(map(str, law)) for name, law in LAWS.items()},
        controller=dict(idle_shots=[1, 2], idle_setting=IDLE, idle_report=IDLE,
                        singleton_shots=[3, 26], singleton_setting=SINGLETON,
                        singleton_report=SINGLETON, first_mismatch_decision=-1,
                        all_matched_decision=1),
        fine_groups_for_witness=groups[1],
        matched_interior_categories=dict(G=str(good), H=str(benign_star), J=str(reversed_star)),
        shot25=dict(
            reachable_incoming_scores=[22, 20], interior_witness_mass_Q=str(defect[0]),
            private_joint_call=call_result,
            given_base_h={'disclose_with_exact_label': str((h-l)/(2*h)),
                          'stay_with_exact_label': str(l/(2*h))},
            common_history=dict(base_word='h^25', retained_singletons='+^23',
                                idle_reports=[IDLE]*2, singleton_report=SINGLETON,
                                singleton_count=23, S=[], D=0),
            witness_masses={name: {dest: str(mass) for dest, mass in by_dest.items()}
                            for name, by_dest in masses.items()},
            strictly_positive_under_Q_minus_P_over_theta=True),
        shot26=dict(separating_events_for_report_3_4=successor_events(fine[1])),
        grouped_rows_with_per_fine_masses=row_certificate(rows, groups[1]),
        signed_only_event_bound='0 < (G+H)^22*delta/(2*625) < 10^-35',
        signed_cylinder_bound='((a/2)^22+(h/2)^22/theta)/625 < 10^-29',
        stopped_controller_uniform_fixture_risk={name: risk[0] for name, risk in risks.items()},
        whole_history_279_vs_280_at_52_ppm='open')
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
