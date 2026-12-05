# A fixed six-plus-two reference for cube-vertex detection

Seven signal qubits occupy identical copies of one uniformly chosen cube vertex. The eight reference ports contain a fixed pure state, prepared as a product across a six-port block and an antipodal two-port block. One unknown rotation acts on every qubit. An invariant measurement reports a vertex or abstains. The error is the mean probability of reporting a wrong vertex per attempted trial.

At correct probability at least 1/40 for **each** vertex, this preparation admits a detector with error below 0.002743353745. Every invariant detector used with the same preparation has error above 0.0020211300. The detector also supplies an upper bound when all biseparable references are allowed. [Written proof and notation](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7434231439) · [Formalization request](https://github.com/the-omega-institute/trureturing-requests/issues/1566)

Run with Python 3 and python-flint 0.9.0. From the experiment directory use

    python3 -m pip install python-flint==0.9.0
    python3 verify.py

The program uses 256-bit Arb interval arithmetic. It constructs the block product, adds the eight reference spins consecutively and reads off the multiplicity matrices in the eight total-spin sectors. At spin 1/2 it uses the established zero-error detector with probability 4/397. At spins 3/2 and 5/2 it encloses the mean wrong probabilities and certifies that the effects leave a positive abstention operator. A dual inequality on every spin sector then bounds all invariant detectors on this preparation. [Zero-error detector](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7431466918)

The upper bound requires two positive matrices of order eight. The lower bound checks eight vertices in each of the eight sectors, of multiplicities 8, 28, 56, 70, 56, 28, 8 and 1. A pivot interval containing zero, an unresolved target inequality or a failed interval solve causes the verifier to fail.
