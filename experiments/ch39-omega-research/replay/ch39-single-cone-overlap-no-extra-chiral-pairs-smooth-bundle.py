"""Five-step m=1 bounds and small numerical consistency checks.

The global smooth-bundle compactness argument is in the companion report.
Only free scalar symbols and 8-by-8 blocks are evaluated here.
"""

from hashlib import sha256
from itertools import product
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-native-five-step-species-three-vs-nine.md":
        "e5bc8ab664f33365fcfe61907d75783fdd070b73a77bc4d375136e3f5bc1db3b",
    "ch39-native-five-step-species-three-vs-nine.py":
        "0c8cc56e33755a7a44876b410dc3c12c505531dda9d0db29229172920a2f4781",
    "ch39-simplex-overlap.py":
        "3eee21bb706020b70fd88d6e5079308efa8a270f4be9b9501462361b378d786c",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
}


def check_sources():
    for name, expected in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    print("source SHA-256: all five match")


def free_symbol(p, mass=1.0):
    angles = (*p, -sum(p))
    w = sum(1 - cos(x) for x in angles)
    sines = tuple(sin(x) for x in angles)
    s2 = sum(x*x for x in sines) - sum(sines)**2/5
    r2 = (w - mass)**2 + s2
    r = sqrt(r2)
    # Avoid cancellation in the small momentum region.
    d2 = (2*s2/(r*(r + mass - w)) if w < mass
          else 2*(1 + (w - mass)/r))
    coordinate_difference = sum(2*(1 - cos(x)) for x in p)
    return w, s2, r2, d2, coordinate_difference


def check_free():
    # The analytic bounds hold for all p. These finite representative grids
    # check their normalization and the implementation with nontrivial twists.
    count = 0
    min_gap2 = float("inf")
    min_ratio = float("inf")
    for side, theta in ((13, (0,)*4), (9, (0, 0, 0.5, 0.5)),
                        (7, (1/7, -2/7, 1/5, -1/5))):
        for n in product(range(side), repeat=4):
            p = tuple(2*pi*(j+t)/side for j, t in zip(n, theta))
            w, s2, r2, d2, difference = free_symbol(p)
            assert r2 >= 1/20 - 1e-12
            assert d2 >= difference/60 - 1e-12
            if w <= 1.5:
                assert s2 >= w/10 - 1e-12
            if w <= 1:
                assert s2 >= w/5 - 1e-12
            if difference > 1e-12:
                min_ratio = min(min_ratio, d2/difference)
            min_gap2 = min(min_gap2, r2)
            count += 1
    assert free_symbol((0,)*4)[3] == 0
    for p in ((2*pi/5,)*4, (-2*pi/5,)*4):
        assert free_symbol(p)[3] > 3.99
        assert abs(free_symbol(p, 139/40)[3]) < 1e-10
    print(f"free samples={count}, min R^2={min_gap2:.9g}, "
          f"min D^*D/coordinate difference={min_ratio:.9g}")
    print("m=1 origin zero; two fifth-root points zero only in the compared three-cone window")


def clifford_frame():
    sigma = (
        np.array([[0, 1], [1, 0]], complex),
        np.array([[0, -1j], [1j, 0]], complex),
        np.diag([1, -1]).astype(complex),
    )
    eye = np.eye(2)
    gamma = [np.kron(sigma[0], sigma[0]), np.kron(sigma[0], sigma[1]),
             np.kron(sigma[0], sigma[2]), np.kron(sigma[1], eye)]
    chirality = gamma[0] @ gamma[1] @ gamma[2] @ gamma[3]
    for a, b in product(range(4), repeat=2):
        np.testing.assert_array_equal(gamma[a] @ gamma[b] + gamma[b] @ gamma[a],
                                      2*int(a == b)*np.eye(4))
    np.testing.assert_array_equal(chirality @ chirality, np.eye(4))
    # Self-dual e12+e34 and its cyclic companions annihilate Gamma=+1.
    for a, b, c, d in ((0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2)):
        np.testing.assert_array_equal(
            (gamma[a] @ gamma[b] + gamma[c] @ gamma[d]) @ (np.eye(4) + chirality),
            np.zeros((4, 4)))
    gram = np.eye(4) - np.ones((4, 4))/5
    frame = np.eye(4) - (1 - 1/sqrt(5))*np.ones((4, 4))/4
    steps = np.vstack((np.eye(4), -np.ones((1, 4))))
    vectors = steps @ frame
    np.testing.assert_allclose(frame @ frame, gram, atol=1e-14)
    np.testing.assert_allclose(vectors @ vectors.T, np.eye(5)-np.ones((5, 5))/5,
                               atol=1e-14)
    np.testing.assert_allclose(vectors.T @ steps, np.linalg.inv(frame), atol=1e-14)
    assert np.linalg.det(frame) > 0
    return sigma, gamma, chirality, vectors


def gamma_vector(gamma, vector):
    return sum(coefficient*matrix for coefficient, matrix in zip(vector, gamma))


def check_consistency():
    sigma, gamma, chirality, vectors = clifford_frame()
    identity = np.eye(8)
    chirality = np.kron(chirality, np.eye(2))
    # Constant anti-Hermitian rank-two connection on a trivial auxiliary
    # bundle, with noncommuting components and a genuine half-period twist.
    # A single Bloch block suffices to test the ordered product and signs.
    n = np.array([1, -1, 0, 2])
    theta = np.array([1/7, -1/5, 1/2, -1/2])
    k = 2*pi*(n+theta)
    connection = (0.4j*sigma[0], -0.7j*sigma[1], 0.3j*sigma[2],
                  0.2j*(sigma[0]+sigma[2]))
    generators = [1j*momentum*np.eye(2) + component
                  for momentum, component in zip(k, connection)]
    continuum = sum(np.kron(gamma_vector(gamma, vectors[a]-vectors[4]), generators[a])
                    for a in range(4))
    assert np.linalg.norm(continuum+continuum.conj().T) < 1e-12
    norm = lambda matrix: np.linalg.norm(matrix, ord=2)
    previous = None
    for side in (128, 256, 512, 1024):
        h = 1/side
        links = []
        for generator in generators:
            values, basis = np.linalg.eigh(-1j*generator)
            links.append((basis*np.exp(1j*h*values)) @ basis.conj().T)
        ordered = links[0] @ links[1] @ links[2] @ links[3]
        fifth = ordered.conj().T
        reversed_fifth = (links[3] @ links[2] @ links[1] @ links[0]).conj().T
        assert norm(ordered @ fifth - np.eye(2)) < 1e-12
        assert norm(fifth-reversed_fifth) > 1e-9*h
        assert norm(fifth-np.eye(2)+h*sum(generators)) < 1000*h*h
        links.append(fifth)
        wilson = sum(np.eye(2)-(link+link.conj().T)/2 for link in links)
        kinetic = sum(np.kron(gamma_vector(gamma, vector), (link-link.conj().T)/2)
                      for vector, link in zip(vectors, links))
        x = np.kron(np.eye(4), wilson-np.eye(2)) + kinetic
        hermitian = chirality @ x
        assert norm(hermitian-hermitian.conj().T) < 1e-12
        ev, basis = np.linalg.eigh(hermitian)
        assert min(abs(ev)) > 0.5
        sign = (basis*np.sign(ev)) @ basis.conj().T
        overlap = identity + chirality @ sign
        squared = overlap.conj().T @ overlap
        odd = (overlap-overlap.conj().T)/2
        # Exact algebra tested up to floating-point error.
        assert norm(overlap+overlap.conj().T-squared) < 1e-12
        assert norm(chirality @ overlap @ chirality-overlap.conj().T) < 1e-12
        assert norm(chirality @ odd + odd @ chirality) < 1e-12
        assert norm(odd.conj().T @ odd - (squared-squared @ squared/4)) < 1e-12
        x_error = norm(x+identity-h*continuum)/h**2
        square_error = norm(hermitian @ hermitian-identity)/h**2
        scaled_error = norm(overlap/h-continuum)
        assert x_error < 1000
        # H^2 has no O(h) term. D/h has first-order convergence.
        assert square_error < 1000
        assert scaled_error < 1000*h
        if previous is not None:
            assert scaled_error < 0.6*previous
        previous = scaled_error
        print(f"N={side:4d}  ||X+1-hK||/h^2={x_error:.7g}  "
              f"||H^2-1||/h^2={square_error:.7g}  ||D/h-K||={scaled_error:.7g}")
    print("Clifford orientation, ordered fifth link and GW pairing identities checked")


def main():
    check_sources()
    check_free()
    check_consistency()


if __name__ == "__main__":
    main()
