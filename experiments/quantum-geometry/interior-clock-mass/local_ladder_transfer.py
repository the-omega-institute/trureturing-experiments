"""Two local, finite energy references in a reciprocal controlled-phase transfer."""

import cmath
import math
from collections import defaultdict
from itertools import product


def sine_state(d, phase):
    return [math.sqrt(2/(d+1)) * math.sin(math.pi*n/(d+1)) * cmath.exp(1j*n*phase)
            for n in range(1, d+1)]


def rotate(state, bit, top):
    """Hadamard on each resonant doublet, identity on the two singleton sectors."""
    out = defaultdict(complex)
    for key, amp in state.items():
        q, n = key[bit], key[bit+2]
        partner = n + 2*q - 1
        if not 0 <= partner <= top:
            out[key] += amp
            continue
        flipped = list(key)
        flipped[bit], flipped[bit+2] = 1-q, partner
        out[key] += (1-2*q)*amp / math.sqrt(2)
        out[tuple(flipped)] += amp / math.sqrt(2)
    return out


def phase_gate(state):
    return {key: (-amp if key[1] == key[2] == 1 else amp) for key, amp in state.items()}


def sectors(state):
    weights = defaultdict(float)
    for (_, a, b, n, m), amp in state.items():
        weights[a+n, b+m] += abs(amp)**2
    return weights


def circuit(va, vb, warm, s):
    """Choi state after tracing the source and both batteries; no coherent shift shortcuts."""
    out = [[0j]*4 for _ in range(4)]
    for j, pop in enumerate((1-warm, warm)):
        initial = {(i, i, j, n, m): v*w/math.sqrt(2)
                   for i in range(2) for n, v in enumerate(va, 1) for m, w in enumerate(vb, 1)}
        initial_energy = sectors(initial)
        after = rotate(phase_gate(rotate(initial, 2, len(vb)+1)), 2, len(vb)+1)
        for sign, prob in ((1, (1+s)/2), (-1, (1-s)/2)):
            mid = {key: amp*sign**key[1] for key, amp in after.items()}
            final = rotate(phase_gate(rotate(mid, 1, len(va)+1)), 1, len(va)+1)
            final_energy = sectors(final)
            assert initial_energy.keys() == final_energy.keys()
            assert max(abs(w-final_energy[k]) for k,w in initial_energy.items()) < 2e-14
            by_env = defaultdict(lambda: [0j]*4)
            for (r, a, b, n, m), amp in final.items():
                by_env[a, n, m][2*r+b] += amp
            for amps in by_env.values():
                for row, col in product(range(4), repeat=2):
                    out[row][col] += pop*prob*amps[row]*amps[col].conjugate()
    return out


def expected(s, b, cold_overlap, warm_overlap):
    t = 1-b
    h, k = t*s*cold_overlap, b*s*warm_overlap
    return [[z/2 for z in row] for row in (
        (t, 0, 0, h), (0, b, k, 0), (0, k.conjugate(), b, 0), (h.conjugate(), 0, 0, t))]


def compare(actual, target):
    error = max(abs(actual[i][j]-target[i][j]) for i,j in product(range(4), repeat=2))
    assert error < 3e-14
    return error


def compare_mixture(d, phase_pairs, cold, warm):
    actual = [[0j]*4 for _ in range(4)]
    for pa, pb in phase_pairs:
        j = circuit(sine_state(d, pa), sine_state(d, pb), 1/4, 3/8)
        for r,c in product(range(4), repeat=2):
            actual[r][c] += j[r][c] / len(phase_pairs)
    return compare(actual, expected(3/8, 1/4, cold, warm))


def exchange_readout(j):
    # Pauli X/Y within each local pair's single-excitation sector, zero outside.
    correlations = []
    for phase in (1, 1j):
        value = 0j
        for r,b in product(range(2), repeat=2):
            i, k = 2*r+b, 2*(1-r)+(1-b)
            rr = phase if r == 0 else phase.conjugate()
            bb = phase if b == 0 else phase.conjugate()
            value += rr*bb*j[i][k]*j[k][i]
        correlations.append(value.real)
    return (correlations[0] - correlations[1])/2


def main():
    s, b = 3/8, 1/4
    for d in (1, 2, 8, 9, 15):
        eta = math.cos(math.pi/(d+1))**2
        direct = circuit(sine_state(d, 0), sine_state(d, 0), b, s)
        error = compare(direct, expected(s, b, eta, eta))
        fidelity = (direct[0][0].real + direct[3][3].real)/2 + direct[0][3].real
        score = exchange_readout(direct)
        assert abs(score - 2*abs(direct[0][3])**2) < 1e-14
        assert (score > 2*(b/2)**2) == (d >= 9)
        print(f"d={d:2} overlap={eta:.9f} Bell fidelity={fidelity:.9f}  Choi error={error:.2g}")
        assert (fidelity > 0.5) == (d >= 9)
    # Non-real phases and different support sizes distinguish the two complex overlaps.
    va, vb = sine_state(3, 0.3), sine_state(5, -0.8)
    overlap = math.cos(math.pi/4)*math.cos(math.pi/6)
    compare(circuit(va, vb, .31, .83),
            expected(.83, .31, overlap*cmath.exp(1.1j), overlap*cmath.exp(-0.5j)))
    d = 3
    phases = [math.tau*j/13 for j in range(13)]
    eta = math.cos(math.pi/(d+1))**2
    for name, pairs, cold, warm in (
            ("common phase", [(p,p) for p in phases], eta, 0),
            ("independent phases", list(product(phases, repeat=2)), 0, 0),
            ("common time, gap ratio 2:3", [(2*p,3*p) for p in phases], 0, 0)):
        error = compare_mixture(d, pairs, cold, warm)
        print(f"{name}: cold overlap={cold:g}, warm overlap={warm:g}, Choi error={error:.2g}")


if __name__ == "__main__":
    main()
