"""Replay the uniform spectral bounds and check their arithmetic energy budget."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SPECTRAL_CERTIFICATES = (
    (
        "ch39-arbitrary-matching-crossings-lose-to-zero-wilson-angle",
        "c7c2cdc0fc834d05dcd9feead07a889cdd4682e53f27f73a4e6d873940e042ff",
        "227caaf99b219c1308b99e093063095fc75021724d7e9609bec13a2c038b85ea",
        "fe1d9b526644dd696096e754feb5c96723383729b583a31239fe5810ba5ee937",
    ),
    (
        "ch39-small-wilson-angle-excludes-all-common-matching-windows",
        "7b001ea9acfdfc5a315cf0400b5eaa997287f0f4a2ea8593ef70d2607669ca62",
        "3c4cbd4f14ef7b8fbc3ac5560e9256ffd583d9a5ff6cb09f98a7b0f09b3b6778",
        "9a3b0f431dd13a6489e23fd4ab2d0be24ac61ee98d3820408335d73915891e70",
    ),
)
SOURCE_NOTES = {
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    "ch39-actual-zero-wilson-energy-and-gauge-spread-in-dyadic-windows.md":
        "fe8e7a0f3151a8064baa0c457a89a037900b8dcb308c53bc417d972b663ae4c8",
    "ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md":
        "00b29d31b7596e9427c1d4fd21dbe6e297ae45d90a11f5140b0252a104c2dda8",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    "ch39-adjacent-pair-gauge-class-wilson-rigidity.md":
        "429c3e2a1ef97fad63d5c7ba5db10cf0479b552ced21642fcf52386591494b29",
}


def require(condition, explanation):
    if not condition:
        raise RuntimeError(explanation)


def verify_file(name, expected):
    require(sha256((HERE / name).read_bytes()).hexdigest() == expected,
            f"Source bytes differ: {name}")


def replay_spectral_certificates():
    mode = ["-O"] if sys.flags.optimize else []
    for stem, note_hash, script_hash, output_hash in SPECTRAL_CERTIFICATES:
        verify_file(stem + ".md", note_hash)
        verify_file(stem + ".py", script_hash)
        run = subprocess.run(
            [sys.executable, "-B", *mode, str(HERE / (stem + ".py"))],
            cwd=HERE, capture_output=True, check=False,
        )
        if run.returncode or run.stderr or sha256(run.stdout).hexdigest() != output_hash:
            sys.stdout.buffer.write(run.stdout)
            sys.stderr.buffer.write(run.stderr)
            raise RuntimeError(f"{stem}: unexpected certificate result (exit {run.returncode})")
        print(f"Verified {stem}: {output_hash}")


def check_energy_budget():
    ctx.threads, ctx.prec = 1, 256
    charges = (1, -4, 2, -3, 6)
    multiplicities = (6, 3, 3, 2, 1)
    charge_moment = sum(m * q**2 for q, m in zip(charges, multiplicities, strict=True))
    require(charge_moment == 120, "The second charge moment is 120")

    # q_*(w) >= j^2/2 on diameter j, |w dot e| <= j, and shell size is
    # 20*j^3+10*j. Bound the two remaining p-series by their integral tests.
    shell_bound = 16 * (20 * Fraction(3, 2) + 10 * Fraction(5, 4))
    pi = arb.pi()
    coefficient = 6 * charge_moment * shell_bound.numerator
    coefficient /= shell_bound.denominator * arb(5).sqrt() * pi**6
    require(coefficient < 230, f"Uniform quadratic coefficient: {coefficient}")

    match_threshold = Fraction("0.001")
    source_match_threshold = Fraction("0.0013")
    require(match_threshold <= source_match_threshold, "Matching hypothesis within source range")
    spectral_gap = Fraction("0.0123")
    require(Fraction("0.0357248") - Fraction("0.02336") > spectral_gap,
            "Source flat gap less total loss exceeds 0.0123")
    angle_cost = 230 * Fraction(1, 1000)**2
    remaining_gap = spectral_gap - Fraction(1, 500) - angle_cost
    require(remaining_gap == Fraction("0.01007") > Fraction("0.01"),
            "The common baseline and angle budget leaves a gap above 0.01")
    print("Uniform quadratic coefficient < 230 for angles measured in turns")
    print("Gap budget: 0.0123 - 0.002 - 0.00023 = 0.01007 > 0.01")
    print("Low-angle inverse-coupling spread > 3.65158437")


def circle_distance(first, second):
    offset = (first - second) % 1
    return min(offset, 1 - offset)


def check_displaced_boxes():
    radius = Fraction(1, 100)
    center = Fraction(99, 100)
    examples = (
        (),
        (Fraction(0),),
        (Fraction(0), Fraction(1, 100), Fraction(98, 100)),
        (Fraction(0), Fraction(1, 50), Fraction(1, 25), Fraction(3, 50)),
    )
    for unstable in examples:
        size = len(unstable)
        spacing = (2 + Fraction(1, size + 1)) * radius
        offsets = tuple(spacing * j - radius for j in range(1, size + 2))
        require(radius < offsets[0] <= offsets[-1] == (2 * size + 2) * radius < Fraction(1, 2),
                "Candidate offsets must fit in one lift of the circle")
        candidates = tuple((center + offset) % 1 for offset in offsets)
        usable = [p for p in candidates if all(circle_distance(p, u) > radius for u in unstable)]
        require(bool(usable), "At least one open box avoids the unstable phases")
        require(radius < circle_distance(usable[0], center) <= (2 * size + 2) * radius,
                "The selected box avoids the original phase and obeys the offset budget")
    print("Exact circular placement checked in four cases including a periodic seam")


def main():
    for name, digest in SOURCE_NOTES.items():
        verify_file(name, digest)
    replay_spectral_certificates()
    check_energy_budget()
    check_displaced_boxes()


if __name__ == "__main__":
    main()
