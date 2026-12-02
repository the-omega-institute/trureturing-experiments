"""Replay the fixed Gaussian witness and the independent scalar QQQL exchange."""
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
from runpy import run_path


SOURCES = {
    "ch39-periodic-scalars-zero-wilson-crossing.py":
        "45f6316dcf0f9ca6681b7eea1012730a478495dc89db2c80c31925d3ffb3ae0f",
    "ch39-baryon-triality-operator-floor.py":
        "070b8d7cd1c860c493f2b1b507602a06fe31f8863645d1c340e6107dee3610e4",
}
MASS = 10**9


def require(condition, description):
    if not condition:
        raise RuntimeError(description)


def qqql_polynomial(sign):
    terms = {}
    for colors in permutations(range(3)):
        a, b, c = colors
        for i, k, alpha, gamma in product(range(2), repeat=4):
            word = [(a, i, alpha), (b, 1-i, 1-alpha), (c, k, gamma)]
            ordered = tuple(sorted(word)) + ((k ^ 1, gamma ^ 1),)
            reorder = sign([word.index(slot) for slot in ordered[:3]])
            coefficient = sign(colors) * reorder * (-1)**(i+k+alpha+gamma)
            terms[ordered] = terms.get(ordered, 0) + coefficient
    return {word: coefficient for word, coefficient in terms.items() if coefficient}


def spectral_residues(mass_squares, left, right):
    residues = {}
    for mass_square, u, v in zip(mass_squares, left, right, strict=True):
        # These checks use only small Gaussian integers. Convert their components
        # to integers before forming rational functions.
        weight = u.conjugate() * v
        residue_real, residue_imag = residues.get(mass_square, (0, 0))
        residues[mass_square] = (
            residue_real + int(weight.real),
            residue_imag + int(weight.imag),
        )
    return residues


def exchange(momentum_square, residues):
    return tuple(
        sum(Fraction(residue[component], momentum_square + mass_square)
            for mass_square, residue in residues.items())
        for component in range(2)
    )


def verify_exchange():
    mass_squares = (MASS**2,) * 9
    first = (1,) + (0,) * 8
    for name, left, right, expected in (
        ("one vertex absent", (0,) * 9, first, (0, 0)),
        ("both vertices on one copy", first, first, (1, 0)),
        ("orthogonal copy vectors", (1, 1j) + (0,) * 7, (1, -1j) + (0,) * 7, (0, 0)),
    ):
        residues = spectral_residues(mass_squares, left, right)
        require(residues == {MASS**2: expected}, name)
        require(exchange(0, residues) == (Fraction(expected[0], MASS**2), 0),
                f"{name}: static coefficient")
    print("nine equal masses: C_A(0)=0, C_B(0)=1/10^18 GeV^-2, orthogonal residue=0")

    for sample in (0, 3):
        # Units of M^2. Cancel at x=sample, using two distinct positive masses.
        residues = spectral_residues((1, 4), (1, 1), (sample+1, -(sample+4)))
        require(exchange(sample, residues) == (0, 0), "one sampled zero")
        require(exchange(sample+1, residues)[0] != 0, "second sample distinguishes")
        if sample == 0:
            require(exchange(1, residues) == (Fraction(-3, 10), 0), "two mass counterexample")
    print("two distinct masses: M^2 C(0)=0, M^2 C(M^2)=-3/10")


def verify_characters():
    # Twice the fixed spin holonomy on the five steps, including the closing step.
    spin = (0, 0, 1, 1, 0)
    require(len({spin[k:] + spin[:k] for k in range(5)}) == 5, "spin orbit length")

    allowed = {(q, ell, s) for q, ell, s in product(range(5), repeat=3)
               if (2*q-s) % 5 == 0 and (q+ell+s) % 5 == 0}
    require(allowed == {(q, (-3*q) % 5, (2*q) % 5) for q in range(5)},
            "same-generation hypothetical C5 character")
    require({entry for entry in allowed if entry[2] == 0} == {(0, 0, 0)},
            "periodic scalar zero mode with trivial C5 action")

    # q=6Y, color triality and weak parity. The central generator acts by
    # exp(2 pi i (q+2*triality+3*weak_parity)/6).
    charges = ((1, 1, 1), (-3, 0, 1), (2, -1, 0))  # Q, L, S
    require(all((q+2*t+3*w) % 6 == 0 for q, t, w in charges), "G6 quotient")
    q, ell, s = [value[0] for value in charges]
    require(2*q-s == s+q+ell == 0, "both Yukawa hypercharges")
    for quark, lepton, expected in ((0, -1, 2), (1, 1, 1)):
        require((3*quark+lepton) % 3 == expected, "QQQL discrete charge")
        require(2*quark % 3 != (-quark-lepton) % 3, "incompatible scalar charges")
    print("fixed spin C5 orbit=5; hypothetical trivial scalar weight: q=ell=0")


def main():
    directory = Path(__file__).resolve().parent
    for filename, expected in SOURCES.items():
        require(sha256((directory / filename).read_bytes()).hexdigest() == expected,
                f"source SHA-256 mismatch: {filename}")

    old = run_path(str(directory / "ch39-baryon-triality-operator-floor.py"))
    polynomial = qqql_polynomial(old["sign"])
    target = ((0, 0, 0), (1, 1, 1), (2, 0, 0), (1, 1))
    require(len(polynomial) == 36 and polynomial[target] == old["qqql"]() == 4,
            "one-generation Grassmann coefficient")
    print("QQQL: 36 nonzero monomials, coefficient of the displayed uud e term=4")
    verify_exchange()
    verify_characters()

    crossing = run_path(str(directory / "ch39-periodic-scalars-zero-wilson-crossing.py"))
    crossing["main"]()


if __name__ == "__main__":
    main()
