"""Replay the entanglement threshold of the lossy vacuum/one-quantum code."""
from math import sqrt

import numpy as np
from scipy.special import roots_laguerre


def choi_from_environments(transmission, noise, coherence, levels):
    """Trace the beam splitter and amplifier environments in a Fock window."""
    gain = 1 + noise
    survival = transmission / gain
    loss = np.zeros((2, 2, 2))
    loss[0, 0, 0] = 1
    loss[1, 0, 1] = sqrt(survival)
    loss[0, 1, 1] = sqrt(1 - survival)

    amp = np.zeros((levels, levels, 2))
    ratio = sqrt(noise / gain)
    for internal in range(2):
        coefficient = gain ** (-(internal + 1) / 2)
        for added in range(levels - internal):
            amp[internal + added, added, internal] = coefficient
            coefficient *= ratio * sqrt((internal + added + 1) / (added + 1))

    ket = np.einsum("bqi,ilr->rblq", amp, loss) / sqrt(2)
    density = np.einsum("rblq,sclq->rbsc", ket, ket)
    density[0, :, 1, :] *= coherence
    density[1, :, 0, :] *= coherence
    return density


def replay_blocks(transmission, noise, coherence, levels):
    density = choi_from_environments(transmission, noise, coherence, levels)
    pt = density.transpose(2, 1, 0, 3).reshape(2 * levels, 2 * levels)
    gain = 1 + noise
    ratio = noise / gain
    survival = transmission / gain
    blocks = np.zeros_like(pt)
    blocks[0, 0] = 1 / (2 * gain)
    thermal = ratio ** np.arange(levels) / gain
    excited = (1 - survival) * thermal
    excited[1:] += survival * np.arange(1, levels) * thermal[:-1] / gain
    blocks[-1, -1] = excited[-1] / 2
    for k in range(levels - 1):
        i, j = k + 1, levels + k
        cross = coherence * sqrt(survival * (k + 1) / gain) * thermal[k]
        blocks[i, i], blocks[j, j] = thermal[k + 1] / 2, excited[k] / 2
        blocks[j, i] = blocks[i, j] = cross / 2
        expected_det = (ratio ** (2 * k) / (4 * gain ** 3)
                        * (noise * (1 - survival) - coherence ** 2 * survival
                           + survival * k * (1 - coherence ** 2)))
        observed_det = np.linalg.det(pt[np.ix_([i, j], [i, j])])
        np.testing.assert_allclose(observed_det, expected_det, rtol=4e-11, atol=4e-17)
    np.testing.assert_allclose(pt, blocks, atol=4e-16)
    # The omitted trace is exactly the sum of two thermal and one amplifier tails.
    tail = ((2 - survival) * ratio ** levels
            + survival * ratio ** (levels - 1) * (levels - (levels - 1) * ratio)) / 2
    np.testing.assert_allclose(1 - np.trace(density.reshape(2 * levels, -1)), tail, atol=9e-16)
    eig = np.linalg.eigvalsh(pt)
    threshold = coherence ** 2 * transmission - noise * (1 + noise - transmission)
    if threshold > 1e-12:
        assert eig[0] < -1e-12
        np.testing.assert_allclose(eig[0], np.linalg.eigvalsh(pt[np.ix_([1, levels], [1, levels])])[0])
    else:
        assert eig[0] >= -4e-16
    return density, eig[0]


def replay_separable_integral(transmission, noise, coherence, density):
    levels = density.shape[1]
    gain = 1 + noise
    survival = transmission / gain
    ratio = noise / gain
    coefficient = coherence * sqrt(survival / gain) / ratio
    nodes, radial_weights = roots_laguerre(levels + 1)
    nr_angles = 2 * levels + 1
    z = np.sqrt(ratio * nodes[:, None]) * np.exp(2j * np.pi * np.arange(nr_angles) / nr_angles)
    # The coherent-state Gaussian factor is already in the Laguerre weight.
    number_coefficients = np.ones((*z.shape, levels), dtype=complex)
    for k in range(1, levels):
        number_coefficients[:, :, k] = number_coefficients[:, :, k - 1] * z / sqrt(k)
    product = np.stack((number_coefficients, coefficient * z.conj()[..., None] * number_coefficients), axis=2)
    weights = radial_weights / (2 * gain * nr_angles)
    integral = np.einsum("p,parb,pasc->rbsc", weights, product, product.conj(), optimize=True)

    numbers = np.arange(levels)
    remainder = (ratio ** numbers / (2 * gain * noise)
                 * (noise * (1 - survival) + survival * numbers
                    - coherence ** 2 * survival * (numbers + 1)))
    assert np.min(remainder) >= -2e-16
    integral[1, :, 1, :] += np.diag(remainder)
    np.testing.assert_allclose(integral, density, rtol=5e-11, atol=6e-15)


def replay_weak_link(coherence, noise_ratio):
    print("transmission    accept/transmission    filtered PT minimum    (1-f²)/transmission")
    minimum = np.linalg.eigvalsh([[noise_ratio, coherence], [coherence, 1]])[0]
    minimum /= 3 + 2 * noise_ratio
    for transmission in (1e-2, 1e-4, 1e-6, 1e-8):
        noise = noise_ratio * transmission
        density = choi_from_environments(transmission, noise, coherence, levels=2)
        attenuation = np.tile([sqrt(transmission), 1], 2)
        accepted = attenuation[:, None] * density.reshape(4, 4) * attenuation
        probability = np.trace(accepted)
        pt = accepted.reshape(2, 2, 2, 2).transpose(2, 1, 0, 3).reshape(4, 4)
        filtered = np.linalg.eigvalsh(pt / probability)[0]
        assert filtered < 0
        survival = transmission / (1 + noise)
        # Exact squared root fidelity to a channel which always prepares vacuum.
        fidelity_squared = (1 + sqrt(1 - survival)) ** 2 / (4 * (1 + noise))
        fidelity_cost = (1 - fidelity_squared) / transmission
        print(f"{transmission:12.0e} {probability / transmission:21.8f}"
              f" {filtered:22.8f} {fidelity_cost:22.8f}")
    np.testing.assert_allclose(probability / transmission, (3 + 2 * noise_ratio) / 2, atol=3e-8)
    np.testing.assert_allclose(filtered, minimum, atol=3e-8)
    np.testing.assert_allclose(fidelity_cost, noise_ratio + 0.5, atol=3e-8)


if __name__ == "__main__":
    print("transmission  blank noise   coherence    smallest partial-transpose eigenvalue")
    for loss, noise, phase in (
        (0.4, 0., 0.5), (0.4, 0., 0.), (1., 0., 1.), (0., 0.3, 1.),
        (0.625, 0.25, 0.6), (0.625, 0.25, 0.5), (0.625, 0.25, 0.4),
        (0.4, 0.4, 1.), (0.4, 0.6, 1.), (0.8, 2., 0.95),
    ):
        for levels in (2, 9, 33):
            density, eigenvalue = replay_blocks(loss, noise, phase, levels)
            if noise > 0 and phase ** 2 * loss <= noise * (1 + noise - loss) + 1e-15:
                replay_separable_integral(loss, noise, phase, density)
        print(f"{loss:12g} {noise:12g} {phase:11g} {eigenvalue:17.9g}")
    replay_weak_link(0.8, 0.25)
