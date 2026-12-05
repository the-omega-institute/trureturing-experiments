"""Intersect the three empty 431 fibres with the existing marked-half sieve."""

import json
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
PRIOR = ROOT / 'waist-three-five-mordell-constraints.json'
PRIME = 431
SIGN_CASES = ((-1, 1, 1), (1, 1, 1), (1, 1, -1))


def main():
    model = run_path(str(ROOT / 'waist-three-five-two-prime-mordell.py'))
    seed = Q(874225), Q(98960400)
    marks = 935, 420, 252
    lookup = model['exact_marked_halves'](PRIME, Q(748,1025), Q(3,5), seed, marks)
    assert len(lookup) == 408
    powers = model['multiples'](model['reduce_point'](seed, PRIME), PRIME)
    assert len(powers) == 102
    add_rational = run_path(str(ROOT / 'waist-pinned-genus-one.py'))['add_rational']
    first_torsion = Q(1395025), Q(468728400)
    curve = model['CURVE']
    nonzero = (first_torsion, add_rational(first_torsion, first_torsion, curve),
               (first_torsion[0], -first_torsion[1]))
    shift = Q(0), Q(0)
    torsion = (None, *nonzero, shift, *(add_rational(shift, p, curve) for p in nonzero))
    assert len(set(torsion)) == 8
    local_torsion = [model['reduce_point'](point, PRIME) for point in torsion]
    case_data = json.loads(PRIOR.read_text())
    expected = ((358, 61), (124, 61), (124, 370))

    for signs, label in zip(SIGN_CASES, expected, strict=True):
        result = model['SCREEN']['screen'](model['ORDER'], model['MOUNTING'], 1, PRIME,
                                           target_class=label, target_signs=signs)
        assert result == {label: False}, (signs, result)
        print('Exact empty fibre', signs, label, flush=True)
        half = lookup[label]
        excluded = [(n, t) for t, point in enumerate(local_torsion) for n, power in enumerate(powers)
                    if model['reduced_add'](power, point, curve, PRIME) == half]
        assert len(excluded) == 2
        prior = case_data[str(signs)]
        period = prior['shared_modulus']
        assert period == 142800 and period % len(powers) == 0 and prior['old_modulus'] == 3 * period
        restrictions = [(row['period'], [set(values) for values in row['allowed']])
                        for row in prior['projected_constraints']]
        positive_radius_count = sum(
            all(n % modulus in allowed[t] for modulus, allowed in restrictions)
            for t in range(8) for n in range(int(t >= 4), period, 2)
        )
        survivors = []
        for residue, torsion_label in excluded:
            current = [n for n in range(residue, period, len(powers))
                       if all(n % modulus in allowed[torsion_label] for modulus, allowed in restrictions)]
            survivors.append((residue, torsion_label, len(current), current[:4]))
        total_removed = sum(count for _,_,count,_ in survivors)
        assert total_removed == 1240
        positive_removed = sum(count for residue,t,count,_ in survivors if (residue % 2) == (t >= 4))
        assert positive_removed == (1240 if signs == (1,1,-1) else 0)
        print('sector', signs, 'target', label, 'half', half, 'forbidden classes', survivors,
              'removed projected', total_removed, 'removed original', 3*total_removed, flush=True)
        print('positive-radius projected classes', positive_radius_count, 'removed', positive_removed,
              'remaining', positive_radius_count - positive_removed, flush=True)


if __name__ == '__main__':
    main()
