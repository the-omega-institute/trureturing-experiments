"""A finite moving-record unitary fixture for the strict record identities."""
import numpy as np


def unitary(rng, size):
    raw = rng.normal(size=(size, size)) + 1j * rng.normal(size=(size, size))
    matrix, _ = np.linalg.qr(raw)
    return matrix


def compose(steps, start, end):
    result = np.eye(steps[0].shape[0], dtype=complex)
    for step in steps[start:end]:
        result = step @ result
    return result


def main():
    rng = np.random.default_rng(43)
    bulk = 3
    number = 4
    size = bulk * (1 + number)
    physical = []
    for j in range(number):
        ports = np.r_[np.arange(bulk), np.arange((j+1)*bulk, (j+2)*bulk)]
        matrix = np.eye(size, dtype=complex)
        matrix[np.ix_(ports, ports)] = unitary(rng, 2 * bulk)
        physical.append(matrix)

    complete = compose(physical, 0, number)
    # Move the record coordinates to increasing retained occupations.
    for cutoff in (31, 63, 127):
        embedding = np.zeros((cutoff+1, size), dtype=complex)
        ports = np.r_[np.arange(bulk), np.arange(cutoff-number*bulk+1, cutoff+1)]
        embedding[ports, np.arange(size)] = 1
        high = embedding[:, bulk:]
        assert np.allclose(high[:cutoff-number*bulk+1], 0)
        section = [
            np.eye(cutoff+1, dtype=complex) + embedding @ (step-np.eye(size)) @ embedding.conj().T
            for step in physical
        ]
        finite = compose(section, 0, number)
        assert np.allclose(finite.conj().T @ finite, np.eye(cutoff+1))
        assert np.allclose(finite @ embedding, embedding @ complete, atol=1e-12)

        outgoing = {}
        incoming = {}
        for s in range(number):
            for t in range(s+1, number+1):
                ordered = compose(physical, s, t)
                retained = ordered[:bulk, :bulk]
                record = ordered[bulk:, :bulk]
                reverse_record = ordered[:bulk, bulk:].conj().T
                f = compose(section, t, number) @ (
                    compose(section, s, t) @ embedding[:, :bulk] - embedding[:, :bulk] @ retained
                )
                g = compose(section, 0, t).conj().T @ embedding[:, :bulk] - (
                    compose(section, 0, s).conj().T @ embedding[:, :bulk] @ retained.conj().T
                )
                assert np.allclose(f, high @ record, atol=1e-12)
                assert np.allclose(g, high @ reverse_record, atol=1e-12)
                physical_response = complete @ np.vstack((np.zeros((bulk, bulk)), reverse_record))
                assert np.allclose(finite @ g, embedding @ physical_response, atol=1e-12)
                outgoing[s,t] = (f, record)
                incoming[s,t] = (g, reverse_record)

        for records in (outgoing, incoming):
            for (s,t), (left, record_left) in records.items():
                for (r,v), (right, record_right) in records.items():
                    assert np.allclose(left.conj().T @ right, record_left.conj().T @ record_right)
                    if t <= r or v <= s:
                        assert np.allclose(left.conj().T @ right, 0, atol=1e-12)
        response = rng.normal(size=size) + 1j*rng.normal(size=size)
        assert np.allclose(finite @ embedding @ response, embedding @ complete @ response)
        print("cutoff", cutoff, "interval-pair Gram and full scattering replay PASS")


if __name__ == "__main__":
    main()
