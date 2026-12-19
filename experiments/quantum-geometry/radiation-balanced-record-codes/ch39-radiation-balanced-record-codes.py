"""Finite Hermitian compression and reference-preserving erasure fixture."""
import numpy as np


def restrict(candidate, previous, gram):
    if previous:
        old = np.column_stack(previous)
        obstacles = np.column_stack((old, gram @ old))
        left, singular, _ = np.linalg.svd(obstacles, full_matrices=False)
        span = left[:, singular > 1e-10]
        candidate = candidate - span @ (span.conj().T @ candidate)
    length = np.linalg.norm(candidate)
    return candidate / length if length > 1e-8 else None


def select(columns, previous, gram, target, high):
    for column in columns.T:
        vector = restrict(column, previous, gram)
        if vector is None:
            continue
        expectation = np.vdot(vector, gram @ vector).real
        if (expectation > target if high else expectation < target):
            return vector, expectation
    raise AssertionError("candidate band exhausted")


def build_code(basis, eigenvalues, gram, target, dimension):
    prior = []
    code = []
    for _ in range(dimension):
        a, alpha = select(basis[:, eigenvalues > target], prior, gram, target, True)
        prior.append(a)
        b, beta = select(basis[:, eigenvalues < target], prior, gram, target, False)
        prior.append(b)
        mix = (target - beta) / (alpha - beta)
        assert 0 < mix < 1
        code.append(np.sqrt(mix) * a + np.sqrt(1 - mix) * b)
    orthogonal = np.column_stack(prior)
    weighted_gram = orthogonal.conj().T @ gram @ orthogonal
    assert np.allclose(weighted_gram, np.diag(np.diag(weighted_gram)), atol=1e-9)
    return np.column_stack(code)


def check_erasure(code, bulk, outgoing, target, rng):
    physical, logical = code.shape
    identity = np.eye(logical)
    b = bulk @ code
    o = outgoing @ code
    assert np.allclose(code.conj().T @ code, identity, atol=1e-9)
    assert np.allclose(b.conj().T @ b, target * identity, atol=1e-9)
    assert np.allclose(o.conj().T @ o, (1 - target) * identity, atol=1e-9)
    jb = b / np.sqrt(target)
    jo = o / np.sqrt(1 - target)
    assert np.allclose(jb.conj().T @ b, np.sqrt(target) * identity, atol=1e-9)
    assert np.allclose(jo.conj().T @ o, np.sqrt(1 - target) * identity, atol=1e-9)

    reference = 3
    state = rng.normal(size=(logical, reference)) + 1j * rng.normal(size=(logical, reference))
    state /= np.linalg.norm(state)
    reference_marginal = state.T @ state.conj()
    tensor = np.zeros((physical + 1, physical + 1, reference), dtype=complex)
    tensor[:physical, -1, :] = b @ state
    tensor[-1, :physical, :] = o @ state
    assert np.isclose(np.linalg.norm(tensor), 1)
    assert np.allclose(tensor[:physical, :physical], 0)

    for receive, decoder, probability in (
        (tensor, jb, target), (tensor.transpose(1, 0, 2), jo, 1 - target)
    ):
        # Arrange the receiver and reference as a joint subsystem.
        # The other receiver is traced out.
        reshaped = receive.transpose(0, 2, 1).reshape((physical + 1) * reference, physical + 1)
        reduced = reshaped @ reshaped.conj().T
        readout = np.kron(decoder.conj().T, np.eye(reference))
        received = reduced[:physical*reference, :physical*reference]
        recovered = readout @ received @ readout.conj().T
        original = state.ravel()
        assert np.allclose(recovered, probability * np.outer(original, original.conj()), atol=1e-9)
        assert np.allclose(reduced[-reference:, -reference:], (1-probability) * reference_marginal, atol=1e-9)
        assert np.allclose(reduced[:physical*reference, -reference:], 0, atol=1e-9)
    print("q =", target, "compression error =", np.linalg.norm(b.conj().T @ b - target * identity))


def main():
    rng = np.random.default_rng(413)
    raw = rng.normal(size=(24, 24)) + 1j * rng.normal(size=(24, 24))
    basis, _ = np.linalg.qr(raw)
    eigenvalues = np.r_[np.linspace(0.02, 0.13, 12), np.linspace(0.86, 0.98, 12)]
    gram = (basis * eigenvalues) @ basis.conj().T
    bulk = (basis * np.sqrt(eigenvalues)) @ basis.conj().T
    outgoing = (basis * np.sqrt(1 - eigenvalues)) @ basis.conj().T
    # Rotations within the high and low bands avoid starting with B-eigenvectors.
    for columns in (slice(0, 12), slice(12, 24)):
        raw = rng.normal(size=(12, 12)) + 1j * rng.normal(size=(12, 12))
        rotation, _ = np.linalg.qr(raw)
        basis[:, columns] = basis[:, columns] @ rotation
    for target in (0.2, 0.5, 0.8):
        code = build_code(basis, eigenvalues, gram, target, 5)
        check_erasure(code, bulk, outgoing, target, rng)


if __name__ == "__main__":
    main()
