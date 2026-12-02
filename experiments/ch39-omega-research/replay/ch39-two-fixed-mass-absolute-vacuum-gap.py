#!/usr/bin/env python3
"""Combine the pinned all-scale and angle-energy certificates exactly."""

from fractions import Fraction


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def main():
    # c8376465 excludes the entire closed interval [0, excluded_radius].
    excluded_radius = Fraction("1.874e-9")
    curvature_radius = Fraction("93.49e-9")
    require(0 < excluded_radius < curvature_radius < Fraction(1, 2), "angle cover")
    require(Fraction(".001") < Fraction(".00118"), "matching tolerance")

    # 8c908aef bounds the curvature on the whole inner arc.
    curvature_floor = Fraction("4.25661")
    require(0 < curvature_floor < Fraction("4.2566196"), "rounded curvature floor")
    require(Fraction("33.888472") / 2 < 17, "uniform near-zero quadratic upper bound")

    # 655776a7 gives the global floor using |b|^2 = 2 d^2.
    circle_floor = 2 * Fraction(".0040929")
    require(circle_floor == Fraction(".0081858"), "global short-line floor")

    kk_fourth = (2 * 10**16)**4
    near = kk_fourth * curvature_floor * excluded_radius**2 / 2
    far = kk_fourth * circle_floor * curvature_radius**2
    require(near == Fraction("1.1958949200288e48"), "near energy threshold")
    require(far == Fraction("1.14475205476128e49"), "far energy threshold")
    require(Fraction("1.19e48") < near < far, "uniform strict energy gap")
    require(near / 2 == Fraction("5.979474600144e47"), "half-oscillation threshold")

    print("Near strict lower bound: 1.1958949200288e48 GeV^4")
    print("Far strict lower bound:  1.14475205476128e49 GeV^4")
    print("Uniform upper bound near zero: F_A(d) <= 17 d^2")
    print("Perturbation plus minimization-error budget: 1.1958949200288e48 GeV^4")
    print("Sup-norm budget at zero minimization error: 5.979474600144e47 GeV^4")


if __name__ == "__main__":
    main()
