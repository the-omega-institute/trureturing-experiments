"""Matched two-clock words and signed conditional Ramsey readout in a common shell well."""
from cmath import exp, phase
from math import pi, sin, sqrt

from sudden_ramsey import ROOTS, shell_scale


A = (1, 1, -1, -1, -1, 1, -1, 1)
B = (1, -1, 1, -1, -1, -1, 1, 1)
STEP = pi/8


def sequence(half, offset):
    return (half[offset:] + half[:offset])*2


def radial_and_direct(a, b, g_a, g_b, loads):
    """Compute four diagonal phases by composing the physical constant-force segments."""
    values = {}
    for bit_a in (0, 1):
        for bit_b in (0, 1):
            displacement = 0j
            angle = 0.
            for j, (ya, yb, direct_integral) in enumerate(zip(a,b,loads)):
                n_a = (1 - (1-2*bit_a)*ya)/2
                n_b = (1 - (1-2*bit_b)*yb)/2
                force = g_a*n_a + g_b*n_b
                kick = force*(1-exp(1j*STEP))*exp(1j*j*STEP)
                angle += (force**2*(STEP-sin(STEP)) + (kick*displacement.conjugate()).imag
                          - direct_integral*n_a*n_b)
                displacement += kick
            assert abs(displacement) < 1e-12
            values[bit_a,bit_b] = angle
    return values


def ramsey_phasor(values):
    """Reconstruct the conditional phase from four ordinary binary event probabilities."""
    contrasts = []
    for bit_b in (0,1):
        coherence = exp(1j*(values[1,bit_b]-values[0,bit_b]))
        px = (1+coherence.real)/2
        py = (1+coherence.imag)/2
        contrasts.append(complex(2*px-1,2*py-1))
    return contrasts[1]*contrasts[0].conjugate()


def main():
    spring, _, omega = shell_scale(ROOTS[3])
    g = 1e-22/sqrt(2*1e-19*spring*omega)
    sequences = [(sequence(A,k),sequence(B,k)) for k in (0,2)]
    first, second = sequences
    assert all(u*v == -x*y for u,v,x,y in zip(*first,*second))
    expected = {}
    for a,b in sequences:
        assert sum(a) == sum(b) == sum(x*y for x,y in zip(a,b)) == 0
        coefficient = 4*sin(STEP/2)**2*sum(
            (a[j]*b[k]+b[j]*a[k])*sin((j-k)*STEP)
            for j in range(16) for k in range(j))
        expected[a] = coefficient*g*g
    target = expected[first[0]]
    assert abs(target-expected[second[0]]) < 1e-12
    signal = exp(1j*target)
    # Exact integrals of J4 cos(4s), or of a piecewise-constant arbitrary waveform.
    j4 = -target/4
    tone = [j4*(sin(4*(j+1)*STEP)-sin(4*j*STEP))/4 for j in range(16)]
    arbitrary = [STEP*((j*j+17*j+11)%23-5)/7 for j in range(16)]
    zero = [0.]*16
    for name, coupling, loads in [('radial', g, zero), ('direct only', 0., tone),
                                  ('radial + common drift', g, arbitrary)]:
        c,d = [ramsey_phasor(radial_and_direct(a,b,coupling,coupling,loads))
               for a,b in sequences]
        predicted = signal**2 if coupling else 1
        assert abs(c*d-predicted) < 1e-12
        if name == 'direct only':
            assert abs(c-signal) < 1e-12
        print(f"{name}: conditional angles {phase(c):.9f}, {phase(d):.9f}, "
              f"product {phase(c*d):.9f} rad")
    opposite_tone = [-val for val in tone]
    spoof = [ramsey_phasor(radial_and_direct(*sequence_pair,0.,0.,waveform))
             for sequence_pair,waveform in zip(sequences,[tone,opposite_tone])]
    assert abs(spoof[0]*spoof[1]-signal**2) < 1e-12
    print(f"Cross coefficient {target/g**2:.12f}; concurrence {abs(sin(target/2)):.9f}")


if __name__ == "__main__":
    main()
