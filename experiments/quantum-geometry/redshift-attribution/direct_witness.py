"""Born-rule replay of the three-setting, all-attempt shell–clock witness."""
from cmath import exp as phase
from math import ceil, exp, isclose, log, pi, sqrt

from replay import round_trip


DIM = 8
WEIGHTS = [9/16] + [1/16] * 7
MATCHING = [(0, 1), (2, 3), (4, 5), (6, 7)]


def filtered_clock(visibility):
    """Apply the physical filter in energy, then change to the Fourier shift basis."""
    filt = [sqrt(min(WEIGHTS) / w) for w in WEIGHTS]
    energy = [[filt[n] * filt[m] *
               (visibility * sqrt(WEIGHTS[n] * WEIGHTS[m]) +
                ((1 - visibility) * WEIGHTS[n] if n == m else 0))
               for m in range(DIM)] for n in range(DIM)]
    fourier = [[phase(2j*pi*h*n/DIM) / sqrt(DIM) for n in range(DIM)]
               for h in range(DIM)]
    return [[sum(fourier[h][n] * energy[n][m] * fourier[k][m].conjugate()
                 for n in range(DIM) for m in range(DIM))
             for k in range(DIM)] for h in range(DIM)]


def outcomes(setting):
    """Local basis kets with a resolved pair label and sign (or computational endpoint)."""
    for edge, (i, j) in enumerate(MATCHING):
        for sign in (1, -1):
            if setting == "Z":
                yield edge, sign, {i if sign == 1 else j: 1}
            else:
                z = 1 if setting == "X" else 1j
                yield edge, sign, {i: 1/sqrt(2), j: sign*z/sqrt(2)}


def readout(setting, clock, coherence):
    def born(left, right):
        total = 0j
        for i, x in left.items():
            for j, y in left.items():
                for b, v in right.items():
                    for c, w in right.items():
                        total += (x*v).conjugate() * (y*w) * coherence[i][j] * (
                            clock[(b-i) % DIM][(c-j) % DIM] / DIM)
        assert abs(total.imag) < 1e-12 and total.real >= -1e-14
        return total.real

    mass, score = 0.0, 0.0
    for a, s, left in outcomes(setting):
        for b, t, right in outcomes(setting):
            p = born(left, right)
            mass += p
            if a == b:
                score += p * ((s != t) if setting == "Z" else s*t)
    assert isclose(mass, 0.5, abs_tol=1e-13)  # Remaining attempts are flagged failures.
    return score


def main():
    width, visibility = 0.6, 0.5
    times = [round_trip(0.5 + i/28) for i in range(DIM)]
    r = [[exp(-(a-b)**2/(8*width**2)) for b in times] for a in times]
    clock = filtered_clock(visibility)
    xx, yy, crossed = (readout(setting, clock, r) for setting in "XYZ")
    score = (xx - yy)/2 - crossed
    predicted = sum(((1+7*visibility)*r[i][j] - (1-visibility))/64 for i,j in MATCHING)
    assert isclose(score, predicted, abs_tol=1e-13)
    # Removing all path coherence produces a separable control.
    incoherent = [[int(i == j) for j in range(DIM)] for i in range(DIM)]
    sx, sy, sz = (readout(setting, clock, incoherent) for setting in "XYZ")
    assert (sx-sy)/2 - sz <= 1e-13
    trials = 3 * ceil(6*log(20)/score**2)
    threshold = 3 * sqrt(log(20)/(2*trials))
    assert score >= 2*threshold and trials == 1803
    print(f"XX {xx:.10f}, YY {yy:.10f}, crossed Z {crossed:.10f}")
    print(f"Score per attempted trial {score:.12f}; separable ceiling 0")
    print(f"At 5% size and 95% power: {trials//3} per setting, threshold {threshold:.8f}")


if __name__ == "__main__":
    main()
