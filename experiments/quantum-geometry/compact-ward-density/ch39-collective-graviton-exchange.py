"""Replay the three-emitter retarded exchange and collective modal decay."""

from decimal import Decimal, localcontext
from pathlib import Path
from runpy import run_path


def sine_cosine(x):
    """Evaluate both Taylor series at the active decimal precision."""
    sine = sine_term = x
    cosine = cosine_term = Decimal(1)
    for n in range(1, 200):
        sine_term *= -x*x / ((2*n)*(2*n+1))
        cosine_term *= -x*x / ((2*n-1)*(2*n))
        sine += sine_term
        cosine += cosine_term
        if max(abs(sine_term), abs(cosine_term)) < Decimal("1e-95"):
            return sine, cosine
    raise ArithmeticError("sine/cosine series failed to converge")


def retarded_transfer(y):
    """Real and imaginary parts of Z = 5 exp(iy) H(y)/(4y)."""
    sine, cosine = sine_cosine(y)
    h_real = 1 - 3/y**2 + 3/y**4
    h_imag = 2/y - 3/y**3
    scale = 5/(4*y)
    return scale*(cosine*h_real - sine*h_imag), scale*(sine*h_real + cosine*h_imag)


def even_rates(a, b, j, j2, delta):
    """Direct complex eigenvalues of H_e - i G_e/2 in decimal arithmetic."""
    sqrt2 = Decimal(2).sqrt()
    d_real, d_imag = j2-delta, -b/2
    off_real, off_imag = sqrt2*j, -sqrt2*a/2
    discriminant_real = d_real**2 - d_imag**2 + 4*(off_real**2 - off_imag**2)
    discriminant_imag = 2*d_real*d_imag + 8*off_real*off_imag
    magnitude = (discriminant_real**2 + discriminant_imag**2).sqrt()
    root_real = ((magnitude + discriminant_real)/2).sqrt()
    root_imag = discriminant_imag/(2*root_real)
    # Rationalized linewidth excess in terms of the commutator.
    p = d_real**2 + 8*j*j
    q = b*b/4 + 2*a*a
    v2 = root_imag**2
    defect = a*d_real-b*j
    assert p > 0 and q > 0
    assert abs((q-v2)*(p+v2)-2*defect**2) < Decimal("1e-85")*p*q
    leakage = 2*defect**2/((p+v2)*(q.sqrt()+abs(root_imag)))
    gram_dark = (2+b)/2-q.sqrt()

    rates = []
    for sign in (-1, 1):
        eigen_real = (j2 + delta + sign*root_real)/2
        eigen_imag = -(2+b)/4 + sign*root_imag/2

        # Right eigenvector (M12, eigenvalue - M11). Check its second row;
        # the first row is satisfied by this construction.
        v_real, v_imag = eigen_real-j2, eigen_imag+(1+b)/2
        row_real = off_real**2 - off_imag**2 + (delta-eigen_real)*v_real + (Decimal("0.5")+eigen_imag)*v_imag
        row_imag = 2*off_real*off_imag + (delta-eigen_real)*v_imag - (Decimal("0.5")+eigen_imag)*v_real
        scale = max(Decimal(1), abs(j), abs(j2), abs(delta))**2
        assert max(abs(row_real), abs(row_imag)) < Decimal("1e-85")*scale

        # For this right eigenvector, -2 Im eigenvalue = v* G_e v / ||v||².
        norm_first = off_real**2 + off_imag**2
        norm_second = v_real**2 + v_imag**2
        cross = off_real*v_real + off_imag*v_imag
        rate = ((1+b)*norm_first + norm_second + 2*sqrt2*a*cross)/(norm_first+norm_second)
        assert 0 < rate < 3
        assert abs(rate+2*eigen_imag) < Decimal("1e-88")
        rates.append(rate)
    rates.sort()
    assert abs(rates[0]-gram_dark-leakage) < Decimal("1e-88")
    return rates


def check_transfer(overlap):
    for y in map(Decimal, ("0.00001", "0.001", "0.1", "0.9", "2.5", "5")):
        real, imag = retarded_transfer(y)
        assert abs(2*imag-overlap(y)) < Decimal("1e-70")
        if y <= Decimal("0.1"):
            assert abs(real*y**5/ (Decimal(15)/4)-1) < y**2
    print("Six retarded transfers agree with the independent cosine-moment damping.")


def check_modes(overlap):
    untuned_limit = (3 - Decimal(257)/Decimal(8193).sqrt())/2
    odd_limit = Decimal(22)/21
    dark_limit = Decimal(20)/1323
    leakage_limit = Decimal(2)/27
    print(f"Untuned lower even-mode limit: {untuned_limit:.12g}")
    print("y          untuned min/y²      tuned min/y⁴      excess/r² (r=3y²)")
    for y in map(Decimal, ("0.1", "0.03", "0.01", "0.003", "0.001", "0.0001", "0.00001")):
        a, b = overlap(y), overlap(2*y)
        j = -retarded_transfer(y)[0]
        j2 = -retarded_transfer(2*y)[0]
        assert abs(j2/j-Decimal(1)/32) < y**2

        odd = 1-b
        untuned_even = even_rates(a, b, j, j2, Decimal(0))
        assert abs(untuned_even[0]-untuned_limit) < 2*y**2
        assert abs(untuned_even[1]-(3-untuned_limit)) < 4*y**2
        untuned_min = min(odd, untuned_even[0])
        assert untuned_min == odd
        assert abs(untuned_min/y**2-odd_limit) < y**2

        delta = j2-b*j/a
        assert abs(a*(j2-delta)-b*j) < Decimal("1e-85")*abs(j)
        radius = (b*b+8*a*a).sqrt()
        gram_dark = 2*(1+b-2*a*a)/(2+b+radius)
        gram_bright = (2+b+radius)/2
        tuned_even = even_rates(a, b, j, j2, delta)
        assert abs(tuned_even[0]-gram_dark) < Decimal("1e-88")
        assert abs(tuned_even[1]-gram_bright) < Decimal("1e-88")
        tuned_min = min(odd, tuned_even[0])
        assert tuned_min == tuned_even[0]
        assert abs(tuned_min/y**4-dark_limit) < y**2

        # Two signs of the offset check that the leading leakage is quadratic
        # in the relative error. Include a more accurate r=y³ and a coarser
        # r=y detuning to distinguish the quartic and quadratic regimes.
        for r in (3*y**2, -3*y**2, y**3, y):
            shifted_dark = even_rates(a, b, j, j2, delta+j*r)[0]
            excess = (shifted_dark-gram_dark)/r**2
            assert 0 < excess
            assert abs(excess-leakage_limit) < 2*(abs(r)+y**2)
            if abs(r) == 3*y**2:
                assert abs(shifted_dark/y**4-(dark_limit+9*leakage_limit)) < 20*y**2
        excess = (even_rates(a, b, j, j2, delta+3*j*y**2)[0]-gram_dark)/(9*y**4)
        print(f"{y:<10g} {untuned_min/y**2:<19.12g} {tuned_min/y**4:<18.12g} {excess:.12g}")
    print("Seven spacings and four detuning-error paths satisfy the modal limits.")


def main():
    emission = run_path(str(Path(__file__).with_name("ch39-collective-graviton-emission.py")))
    overlap = emission["overlap"]
    with localcontext() as context:
        context.prec = 100
        check_transfer(overlap)
        check_modes(overlap)


if __name__ == "__main__":
    main()
