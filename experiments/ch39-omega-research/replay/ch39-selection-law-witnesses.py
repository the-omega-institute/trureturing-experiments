"""Exact witnesses for trureturing-books #10341 (Chapter 39, Q1 and Q2)."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent


def same_seed():
    walsh_source = (
        HERE.parents[1] / "quantum-geometry" / "world-operator-walsh-copies"
        / "world_operator_walsh_copies.py"
    )
    weights = run_path(str(walsh_source))["weights"]
    # Both the seed density and the fixed +++ projector are J_8 / 8.
    for eta, expected in ((Q(1, 4), Q(25, 32)), (Q(3, 4), Q(11, 32))):
        omega = [[Q(1, 8) if i == j else (1 - eta) / 8 for j in range(8)]
                 for i in range(8)]
        born = sum(sum(row) for row in omega) / 8
        diagonal_readout = omega[0][0]
        principal, other = weights(1 - eta)
        assert born == principal == expected
        assert diagonal_readout == Q(1, 8) == principal / 8 + 7 * other / 8
        assert other > 0 and principal + 7 * other == 1
        print(f"Q1a eta={eta}, Born(+++)={born}, Born(000)={diagonal_readout}")


def manuscript_two_slot_examples():
    for eta, expected in ((Q(1, 3), Q(5, 6)), (Q(2, 3), Q(2, 3))):
        population = Q(1, 2)
        coherence = (1 - eta) * population
        born = population + coherence
        assert born == expected
        print(f"Q1a two-slot eta={eta}, Born(plus)={born}")

    eta = Q(1, 2)
    first, second = Q(4, 5), Q(1, 5)
    coherence = (1 - eta) * Q(2, 5)
    first_squared = first**2 + coherence**2
    purity = first**2 + second**2 + 2 * coherence**2
    next_population = first_squared / purity
    assert next_population == Q(17, 19) > first
    assert purity / 8 == Q(19, 200)
    print(f"Q1b seed (2,1), first slot {first} -> {next_population}; "
          f"purification protocol success={purity / 8}")


def single_copy():
    # rho(t) = diag(t, 1-t, 0, ..., 0). Dephasing fixes these inputs.
    inputs = (Q(1), Q(1, 2), Q(3, 4))
    target = tuple((1 - t)**2 / (t**2 + (1 - t)**2) for t in inputs)
    assert target == (0, Q(1, 2), Q(1, 10))
    # If the first two outputs have positive success traces a and s, linearity
    # gives Phi(E1) = (s-a) E0 + s E1. Since rho(3/4) is the midpoint of
    # rho(1) and rho(1/2), its output E1 probability is s / (2*(a+s)).
    required_a_over_s = target[1] / target[2] - 1
    e0_coefficient_over_s = 1 - required_a_over_s
    cptp_probability = target[1] / 2  # a = s = 1
    assert required_a_over_s == 4 and e0_coefficient_over_s == -3
    assert cptp_probability == Q(1, 4) and cptp_probability - target[2] == Q(3, 20)
    print(f"Q1b t={','.join(map(str, inputs))}, target E1={','.join(map(str, target))}")
    print(f"Q1b CPTP midpoint E1={cptp_probability}, gap={cptp_probability - target[2]}")
    print(f"Q1b postselected a/s={required_a_over_s}, Phi(E1)[0,0]/s={e0_coefficient_over_s}")


def two_cutoffs():
    cutoff_replay = run_path(str(HERE / "ch39-rational-chsh-cutoff.py"))
    for cutoff, expected_triple, expected_count in (
        (13, (3, 4, 5), 2),
        (29, (20, 21, 29), 5),
    ):
        triples = set(cutoff_replay["primitive_triples"](cutoff))
        assert triples == cutoff_replay["brute_primitives"](cutoff)
        scores = {(a, b, c): Q(4 * (a + b)**2, c**2) for a, b, c in triples}
        score = max(scores.values())
        assert {triple for triple in triples if scores[triple] == score} == {expected_triple}
        last_rung = tuple(cutoff_replay["pell_hypotenuses"](cutoff))[-1]
        assert last_rung == expected_triple[2]
        assert len(triples) == expected_count
        assert score == 8 - Q(4, last_rung**2)
        print(f"Q2 C={cutoff}, triples={len(triples)}, maximizer={expected_triple}, "
              f"squared CHSH={score}, deficit={8 - score}")


if __name__ == "__main__":
    same_seed()
    manuscript_two_slot_examples()
    single_copy()
    two_cutoffs()
