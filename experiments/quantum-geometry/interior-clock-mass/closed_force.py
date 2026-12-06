"""Enumerate closed piecewise-constant controls and test the oscillator phase."""
from itertools import combinations, product
from math import cos, pi, sin


def trajectory(word, omega):
    dt = 1/len(word)
    x = v = 0.0
    areas = []
    for y in word:
        if omega == 0:
            areas.append(dt*x + v*dt**2/2 + y*dt**3/6)
            x, v = x+v*dt+y*dt**2/2, v+y*dt
        else:
            c, s = cos(omega*dt), sin(omega*dt)
            areas.append(x*s/omega + v*(1-c)/omega**2 + y*(dt-s/omega)/omega**2)
            x, v = x*c+v*s/omega+y*(1-c)/omega**2, -omega*x*s+v*c+y*s/omega
    return (x, v), areas


def vertices(size, omega):
    # The box with two closure equalities has at most two free entries per vertex.
    columns = [trajectory([int(j == i) for j in range(size)], omega)[0] for i in range(size)]
    words = set()
    for a, b in combinations(range(size), 2):
        ax, av = columns[a]
        bx, bv = columns[b]
        det = ax*bv - bx*av
        if abs(det) < 1e-12:
            continue
        fixed = [j for j in range(size) if j not in (a, b)]
        for signs in product((-1, 1), repeat=len(fixed)):
            word = [0.0]*size
            for j, value in zip(fixed, signs):
                word[j] = value
            x, v = trajectory(word, omega)[0]
            word[a] = (-x*bv+v*bx)/det
            word[b] = (x*av-v*ax)/det
            if max(map(abs, word)) <= 1+1e-10:
                words.add(tuple(round(value, 12) for value in word))
    return sorted(words)


def main():
    cap = 1/(4*pi*pi)
    for omega in (0, pi/2, pi, 1.5*pi, 1.8*pi, 1.99*pi, 2*pi, 2.1*pi, 3*pi):
        words = vertices(6, omega)
        tracks = [trajectory(w, omega) for w in words]
        assert words and all(max(map(abs, end)) < 1e-10 for end, _ in tracks)
        # On closed drives integration by parts makes this form symmetric.
        best = max(abs(sum(y*x for y, x in zip(other, area)))
                   for _, area in tracks for other in words)
        assert best <= cap + 1e-12
        if omega == 2*pi:
            assert abs(best-cap) < 1e-12
        print(f'ωT/π={omega/pi:.2f}: {len(words)} vertices, maximum {best:.9f}')
    # SI example: one breathing coordinate, two equal gravitational force differences.
    grav, c, hbar, eV = 6.67430e-11, 299792458., 1.0545718176461565e-34, 1.602176634e-19
    mass, radius = 1., 0.1
    force = eV*grav*mass / (radius**2*c**2)
    per_second = cap*force**2/(mass*hbar)
    print(f'One-second phase bound {per_second:.5e} rad; '
          f'one-radian lower duration {(1/per_second)**(1/3):.5e} s')


if __name__ == '__main__':
    main()
