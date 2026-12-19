"""Replay the coherent decoder on a finite non-diagonal leakage fixture."""
import numpy as np


def square_root(matrix):
    values, vectors = np.linalg.eigh(matrix)
    assert np.min(values) >= -1e-13
    return (vectors * np.sqrt(np.maximum(values, 0))) @ vectors.conj().T


def main():
    rng = np.random.default_rng(39043)
    dimension = 6
    reference = 4
    # Dense leakage with controlled norm, so record Gram need not be diagonal.
    leakage = rng.normal(size=(3, dimension)) + 1j * rng.normal(size=(3, dimension))
    leakage *= .2 / np.linalg.norm(leakage, 2)
    gram = np.eye(dimension) - leakage.conj().T @ leakage
    record = square_root(gram)
    probability = 1 - .2**2
    decoder = np.sqrt(probability) * np.linalg.solve(gram, record.conj().T)
    assert np.linalg.norm(decoder, 2) <= 1 + 1e-12
    np.testing.assert_allclose(decoder @ record, np.sqrt(probability) * np.eye(dimension), atol=1e-12)
    np.testing.assert_allclose(record.conj().T @ record + leakage.conj().T @ leakage, np.eye(dimension), atol=1e-12)
    joint = rng.normal(size=dimension*reference) + 1j*rng.normal(size=dimension*reference)
    joint /= np.linalg.norm(joint)
    received = np.kron(record, np.eye(reference)) @ joint
    recovered = np.kron(decoder, np.eye(reference)) @ received
    np.testing.assert_allclose(recovered, np.sqrt(probability)*joint, atol=1e-12)
    assert abs(np.vdot(recovered, recovered).real-probability) < 1e-12
    state = np.outer(joint,joint.conj())
    reference_state = np.trace(state.reshape(dimension,reference,dimension,reference),axis1=0,axis2=2)
    replacement = np.zeros((dimension,dimension))
    replacement[0,0] = 1
    output = probability*state+(1-probability)*np.kron(replacement,reference_state)
    error = np.linalg.norm(output-state,ord='nuc')
    assert error <= 2*(1-probability)+1e-12
    # An exact inverse filter cannot exceed the least Gram eigenvalue.
    optimal = np.linalg.eigvalsh(gram)[0]
    np.testing.assert_allclose(optimal, probability, atol=1e-12)
    print('success probability', probability, 'joint trace-norm error', error)
    print('Gram balance, filter contraction, coherent reference recovery and optimal bound passed')


if __name__ == '__main__':
    main()
