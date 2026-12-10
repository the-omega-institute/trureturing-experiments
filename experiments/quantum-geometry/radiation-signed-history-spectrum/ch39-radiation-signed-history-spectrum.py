"""Finite chronological record spectra, including common zero atoms."""
import numpy as np


def projectors(size, basis, columns):
    if not columns:
        return np.zeros((size, size), dtype=complex)
    selected = basis[:, columns]
    return selected @ selected.conj().T


def main():
    rng = np.random.default_rng(39043)
    dim = 4
    steps = 6
    size = dim * (steps + 1)
    basis, _ = np.linalg.qr(rng.normal(size=(size, size)) +
                           1j * rng.normal(size=(size, size)))
    # Each disjoint time cell is a block of dim physical record modes.
    # The last block is the common bulk.
    record_times = np.repeat(np.linspace(0.0, 1.0, steps), dim)
    history_times = np.r_[record_times, np.full(dim, np.nan)]
    energy_rates = np.r_[np.linspace(.2, .6, steps * dim), np.zeros(dim)]
    common_bulk = list(range(steps * dim, size))
    previous = None
    previous_time = None
    for t in (0., .12, .4, .55, .8, 1.):
        energies = np.nan_to_num(t-history_times, nan=0.) * energy_rates
        p_past = projectors(size, basis, np.flatnonzero(history_times<t).tolist())
        p_future = projectors(size, basis, np.flatnonzero(history_times>t).tolist())
        p_bulk = projectors(size, basis, common_bulk +
                            np.flatnonzero(history_times==t).tolist())
        assert np.linalg.norm(p_past+p_bulk+p_future-np.eye(size), 2)<1e-12
        h = (basis*energies) @ basis.conj().T
        assert np.linalg.norm(h @ p_bulk, 2)<1e-12
        assert np.linalg.eigvalsh(p_past @ h @ p_past).min()>-1e-12
        assert np.linalg.eigvalsh(p_future @ h @ p_future).max()<1e-12

        # A POVM of half mass at signed energy and half mass at zero.
        # It has atoms at zero even when its first moment is nonzero.
        first = h/2
        positive = projectors(size, basis, np.flatnonzero(energies>0).tolist())/2
        negative = projectors(size, basis, np.flatnonzero(energies<0).tolist())/2
        zero = np.eye(size)-positive-negative
        for p in (positive, negative, zero):
            assert np.linalg.eigvalsh(p).min()>-1e-12
            assert np.linalg.norm(p_past @ p @ p_future, 2)<1e-12
            assert np.linalg.norm(p_bulk @ p @ (np.eye(size)-p_bulk), 2)<1e-12
        assert np.linalg.norm(zero @ p_bulk-p_bulk,2)<1e-12

        outgoing_age = np.where(history_times<t,t-history_times,0.)
        incoming_age = np.where(history_times>t,history_times-t,0.)
        age_o = (basis*outgoing_age) @ basis.conj().T
        age_i = (basis*incoming_age) @ basis.conj().T
        assert np.linalg.eigvalsh(.6*age_o-p_past@first@p_past).min()>-1e-12
        assert np.linalg.eigvalsh(.6*age_i+p_future@first@p_future).min()>-1e-12
        if previous is not None:
            drift = first-previous
            assert np.linalg.eigvalsh(drift).min()>-1e-12
            assert np.linalg.eigvalsh(drift).max()<=.6*(t-previous_time)+1e-12
        previous, previous_time = first,t
        print("time",t,"positive mass",np.trace(positive).real,
              "negative mass",np.trace(negative).real,"zero mass",np.trace(zero).real)


if __name__ == "__main__":
    main()
