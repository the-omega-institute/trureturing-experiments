"""Verify one-oscillator virtual TT exchange on two period-four fixtures."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations_with_replacement, product


@dataclass(frozen=True)
class Surd:
    """The exact number rational + radical * sqrt(3)."""

    rational: Fraction = Fraction(0)
    radical: Fraction = Fraction(0)

    def __add__(self, other):
        return Surd(self.rational + other.rational, self.radical + other.radical)

    def __sub__(self, other):
        return self + other.scale(-1)

    def __mul__(self, other):
        return Surd(
            self.rational * other.rational + 3 * self.radical * other.radical,
            self.rational * other.radical + self.radical * other.rational,
        )

    def scale(self, factor):
        return Surd(factor * self.rational, factor * self.radical)

    def __truediv__(self, other):
        norm = other.rational**2 - 3 * other.radical**2
        return (self * Surd(other.rational, -other.radical)).scale(Fraction(1, norm))


# Spatial angles are in units of pi/2. Phases are in units of pi/6.
PERIOD = 4
P, Q, R, S = (2, 0, 0), (0, 2, 0), (2, 0, 2), (0, 2, 2)
MOMENTA = tuple(mode for mode in product(range(PERIOD), repeat=3) if any(mode))
SIN = {
    2: Surd(radical=Fraction(1, 2)),
    3: Surd(1),
    4: Surd(radical=Fraction(1, 2)),
    5: Surd(Fraction(1, 2)),
}
COS = {
    0: Surd(1),
    1: Surd(radical=Fraction(1, 2)),
    2: Surd(Fraction(1, 2)),
    3: Surd(),
    4: Surd(Fraction(-1, 2)),
    5: Surd(radical=Fraction(-1, 2)),
}


def vector_sum(left, right):
    return tuple(a + b for a, b in zip(left, right))


def vector_difference(left, right):
    return tuple(a - b for a, b in zip(left, right))


def fold(momentum):
    return tuple(component % PERIOD for component in momentum)


def sin_half(angle):
    """Corner momenta only, with unwrapped signs retained."""
    return {0: 0, 2: 1, 4: 0, 6: -1}[angle % 8]


def phase(momentum):
    spatial_symbol_sq = sum(sin_half(angle) ** 2 for angle in momentum)
    cos_phase = Surd(1 - Fraction(spatial_symbol_sq, 2))
    return next(index for index in (2, 3, 4) if COS[index] == cos_phase)


def cubic_monomials(graviton):
    """Scalar annihilations and creations in each allowed cubic monomial."""
    for source in MOMENTA:
        target = fold(vector_difference(source, graviton))
        if target in MOMENTA:
            yield (source,), (target,)
    for first, second in combinations_with_replacement(MOMENTA, 2):
        if fold(vector_sum(first, second)) == fold(graviton):
            yield (first, second), ()
            yield (), (first, second)


def one_graviton_states(external, monomials):
    """Each scalar occupation tuple is accompanied by one graviton."""
    destinations = {}
    for annihilate, create in monomials:
        occupation = list(external)
        weight_squared = 1
        for momentum in annihilate:
            number = occupation.count(momentum)
            if number == 0:
                break
            weight_squared *= number
            occupation.remove(momentum)
        else:
            for momentum in create:
                weight_squared *= occupation.count(momentum) + 1
                occupation.append(momentum)
            state = tuple(sorted(occupation))
            assert state not in destinations
            destinations[state] = (annihilate, create, weight_squared)
    return destinations


def tt_vertex(source, target, graviton, polarization):
    """Contract the kernel with a rational unnormalized TT tensor."""
    transfer = vector_difference(source, target)
    assert fold(transfer) == fold(graviton)
    reciprocal_shift = tuple((t - k) // PERIOD for t, k in zip(transfer, graviton))
    alias_sign = tuple(-1 if shift % 2 else 1 for shift in reciprocal_shift)
    tensor = tuple(
        tuple(alias_sign[i] * alias_sign[j] * polarization[i][j] for j in range(3))
        for i in range(3)
    )
    spatial_symbol = tuple(sin_half(angle) for angle in transfer)
    assert all(sum(a * b for a, b in zip(row, spatial_symbol)) == 0 for row in tensor)
    assert sum(tensor[i][i] for i in range(3)) == 0
    bilocal = tuple(Fraction(sin_half(angle), 2) for angle in vector_sum(source, target))
    contraction = sum(
        bilocal[i] * tensor[i][j] * bilocal[j] for i, j in product(range(3), repeat=2)
    )
    return tensor, contraction


def cot_half(gap):
    return SIN[gap] / (Surd(1) - COS[gap])


def check_exchange(
    graviton, polarization, expected_paths, expected_gaps, contraction,
    norm_squared, expected_wave_symbol, expected_entry,
):
    assert any(graviton)
    assert fold(graviton) == fold(tuple(-angle for angle in graviton))
    assert sum(entry**2 for row in polarization for entry in row) == norm_squared
    assert all(
        polarization[i][j] == 0 or i == j or (graviton[i] + graviton[j]) % 4 == 0
        for i, j in product(range(3), repeat=2)
    )
    graviton_phase = phase(graviton)
    initial_phase = phase(P) + phase(R)
    assert initial_phase == phase(Q) + phase(S) == 5

    monomials = tuple(cubic_monomials(graviton))
    allowed_annihilations = {annihilate for annihilate, create in monomials if not create}
    allowed_creations = {create for annihilate, create in monomials if not annihilate}
    assert tuple(sorted((P, R))) not in allowed_annihilations
    assert tuple(sorted((Q, S))) not in allowed_creations
    from_initial = one_graviton_states((P, R), monomials)
    from_final = one_graviton_states((Q, S), monomials)
    shared = from_initial.keys() & from_final.keys()
    assert shared == {tuple(sorted(state)) for state in expected_paths}

    # The four external amplitudes multiply to |A_p|² |A_r|².
    scalar_amplitude_product = Surd(1) / (SIN[phase(P)] * SIN[phase(R)]).scale(4)
    graviton_amplitude_squared = Surd(1) / SIN[graviton_phase].scale(2)
    gaps = []
    entry = Surd()
    for state in sorted(shared):
        (first_source,), (first_target,), left_weight = from_initial[state]
        (second_target,), (second_source,), right_weight = from_final[state]
        assert left_weight == right_weight == 1
        tensor1, vertex1 = tt_vertex(first_source, first_target, graviton, polarization)
        tensor2, vertex2 = tt_vertex(second_source, second_target, graviton, polarization)
        assert vertex1 == vertex2 == contraction
        if graviton_phase == 4:
            assert tensor1[0][2] == -tensor2[0][2] != 0
            assert tensor1[1][2] == -tensor2[1][2] != 0

        gap = sum(phase(momentum) for momentum in state) + graviton_phase - initial_phase
        gaps.append(gap)
        vertex_product = scalar_amplitude_product.scale(vertex1 * vertex2 / norm_squared)
        entry = entry - (graviton_amplitude_squared * cot_half(gap) * vertex_product).scale(
            Fraction(1, 2)
        )
    assert sorted(gaps) == expected_gaps
    assert entry == expected_entry

    transfer_phase = abs(gaps[0] - graviton_phase)
    wave_symbol = (COS[transfer_phase] - COS[graviton_phase]).scale(2)
    assert wave_symbol == expected_wave_symbol
    denominator = COS[transfer_phase] - COS[graviton_phase]
    cotangent_sum = sum((cot_half(gap) for gap in gaps), Surd())
    assert cotangent_sum == SIN[graviton_phase].scale(2) / denominator
    normalized_product = Fraction(contraction**2, norm_squared)
    inverse_entry = scalar_amplitude_product.scale(-normalized_product) / wave_symbol
    assert entry == inverse_entry


def main():
    assert sum(Fraction(1, 2) ** 2 for _ in range(3)) == Fraction(3, 4)
    static = ((1, 1, 0), (1, 1, 0), (0, 0, -2))
    check_exchange(
        (2, -2, 0), static, ((Q, R), (P, S)), [3, 3], Fraction(1), 8,
        Surd(2), Surd(radical=Fraction(-1, 96)),
    )
    print("Static TT entry -1/(32 sqrt(3)) from two Fock paths")

    a, b = (1, 1, 0), (1, -1, 2)
    nonstatic = tuple(
        tuple(Fraction(a[i] * a[j], 2) - Fraction(b[i] * b[j], 6) for j in range(3))
        for i in range(3)
    )
    check_exchange(
        (2, -2, -2), nonstatic, ((R, S), (P, Q)), [3, 5], Fraction(1, 3), 2,
        Surd(1, 1), Surd(Fraction(-1, 72), Fraction(1, 216)),
    )
    print("Nonstatic TT entry -1/(36 sqrt(3) (1 + sqrt(3))) from two Fock paths")
    print("Both entries equal the polarized TT inverse coefficient")


if __name__ == "__main__":
    main()
