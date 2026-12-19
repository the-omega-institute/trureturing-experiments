# Block translations on finite rings

## Question and scope

For the same jump rank, can one distinguish a growing zero eigenspace
from nonzero spectral points approaching zero? This experiment varies the
displacement of a translated block while keeping its rank fixed. It tests
finite periodic models of the lattice question in [Klausen, Section 4.1
and Section 6.2](https://arxiv.org/pdf/2206.09879v3). It does not resolve
the unrestricted infinite-lattice question. The [trureturing kernel
definition](https://github.com/the-omega-institute/trureturing/blob/668f6931dafc72ab740d561a3ef0fa0978f1e557/D5/S3/QuantumChannels/LatticeLindbladianZeroSpectrum.lean)
uses the infinite lattice. Here all indices are modulo the ring length n.

## Predictions before running

Set the Hamiltonian to zero and the coupling to one. At each k, let
L_k send each basis state in the cyclic interval [k,k+m) to the state
d steps ahead, annihilating states outside the interval. For each
n in {5, 8, 12, 16, 24, 32}, test every m from 1 to n-1 and d in {0,1,2}.
This includes intervals wrapping around the ring and m greater than n/2.

* Each matrix unit E_xy should map to
  c(h) E_(x+d,y+d) - m E_xy, where h = (y-x) mod n and
  c(h) = max(0,m-h) + max(0,m-(n-h)).
* Nullity should equal gcd(n,d). Nonzero eigenvalues should have minimum
  modulus 1 for d=0 and min(1,2m sin(pi gcd(n,d)/n)) otherwise.
  Modulus measures distance to zero, not decay of the real part.
* Compare every matrix-unit coefficient with the direct generator using
  twice its value for integer arithmetic. Compute nullity and distances
  independently from the cycles of its action. Stop on the first unequal
  column, unequal nullity or distance discrepancy greater than 1e-10.
  A run passes only if it covers every declared case. No extrapolation
  from the finitely many sizes counts as a proof of an infinite-volume gap.

## Why displacement matters

For E_xy the two loss terms count the blocks covering x and y separately,
with weight -1/2 each. Each site lies in m blocks. The gain term requires
both sites in the same block. Counting starts along the two arcs gives
the two contributions to c(h). The second term matters when the interval
wraps around the ring. The simultaneous shift preserves h, and each
orbit has length n/gcd(n,d). On that orbit the generator is c(h) times a
cyclic permutation minus m times the identity. Its eigenvalues are
c(h) z - m for the roots of unity z of that order.

For h unequal to zero, c(h) is at most m-1 and equality occurs at h=1.
These sectors have distance at least one from zero and attain one. At h=0,
each orbit contributes one constant vector to the kernel. If its length is
greater than one, the nearest other root gives the chord length in the
prediction above. Thus rank alone does not distinguish the two behaviors.

## Replay

Run `python3 experiments/lindblad-block-translations/replay.py` from the
repository root with Python 3.12 or later. Only the standard library is used.
The program recovers cycles from the direct action and evaluates their
roots numerically. It checks the matrix entries and nullity exactly.
The first run covered 273 generators and 152,892 matrix units.

| Ring length | Rank | Shift | Nullity | Nearest nonzero modulus |
| --- | --- | --- | --- | --- |
| 16 | 2 | 1 | 1 | 0.780361288 |
| 32 | 2 | 0 | 32 | 1.000000000 |
| 32 | 2 | 1 | 1 | 0.392068561 |
| 32 | 2 | 2 | 2 | 0.780361288 |

On the infinite lattice the ring's constant diagonal vector is no longer
square summable. The finite nullity therefore cannot be carried over by
simply taking a limit. The block calculation isolates the diagonal shift
as the sector to study for approximate eigenvectors.
