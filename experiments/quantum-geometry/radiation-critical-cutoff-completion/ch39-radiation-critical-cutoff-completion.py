"""Critical completion with an explicit missing coordinate, finite comparison."""
import numpy as np


def main():
    rng = np.random.default_rng(435)
    # Three bulk coordinates, two incoming, three outgoing, one missing.
    bulk, incoming, outgoing, missing = 3, 2, 3, 1
    size = bulk + outgoing
    raw = rng.normal(size=(size, size)) + 1j * rng.normal(size=(size, size))
    completed, _ = np.linalg.qr(raw)
    physical = completed[:, :bulk + incoming]
    complement = completed[:, -missing:]
    projection = complement @ complement.conj().T
    v = physical[:bulk, :bulk]
    i = physical[:bulk, bulk:].conj().T
    defect = projection[:bulk, :bulk]
    assert np.allclose(np.eye(bulk) - v @ v.conj().T - i.conj().T @ i, defect)
    assert np.linalg.eigvalsh(defect).min() > -1e-12

    for cutoff in (23, 47, 95):
        basis = np.zeros((cutoff + 1, size), dtype=complex)
        indices = np.r_[np.arange(bulk), np.arange(cutoff-outgoing+1, cutoff+1)]
        basis[indices, np.arange(size)] = 1
        raw = rng.normal(size=(outgoing, outgoing)) + 1j*rng.normal(size=(outgoing, outgoing))
        input_rotation, _ = np.linalg.qr(raw)
        incoming_basis = basis.copy()
        incoming_basis[:, bulk:] = basis[:, bulk:] @ input_rotation
        evolution = (
            np.eye(cutoff+1, dtype=complex) - basis @ basis.conj().T
            + basis @ completed @ incoming_basis.conj().T
        )
        assert np.allclose(evolution.conj().T @ evolution, np.eye(cutoff+1))
        pullback = evolution.conj().T @ basis @ completed[:, bulk:]
        assert np.allclose(pullback, incoming_basis[:, bulk:])
        gram = pullback.conj().T @ pullback
        eigenvalues, eigenvectors = np.linalg.eigh(gram)
        normalized = pullback @ (eigenvectors * eigenvalues**(-0.5)) @ eigenvectors.conj().T
        assert np.allclose(normalized.conj().T @ normalized, np.eye(outgoing))
        assert np.allclose(evolution @ np.column_stack((basis[:, :bulk], normalized)), basis @ completed)

        for _ in range(5):
            eta = rng.normal(size=bulk) + 1j*rng.normal(size=bulk)
            eta /= np.linalg.norm(eta)
            received = basis[:, :bulk] @ eta
            residue = evolution.conj().T @ received - basis[:, :bulk] @ (v.conj().T @ eta)
            first = i @ eta
            second = complement[:bulk, :].conj().T @ eta
            assert np.allclose(residue, normalized @ np.r_[first, second])
            assert np.isclose(np.linalg.norm(second)**2, np.vdot(eta,defect @ eta))
            assert np.isclose(np.linalg.norm(residue)**2, np.linalg.norm(first)**2+np.linalg.norm(second)**2)
        print("cutoff", cutoff, "critical completion and orthogonal defect replay PASS")


if __name__ == "__main__":
    main()
