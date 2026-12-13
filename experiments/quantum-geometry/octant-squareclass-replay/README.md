# Square-class exclusions for third-layer octant vertices

For a positive rational subdivision parameter \(\lambda=p/q\), the third-layer condition on prime support reduces to six equations \(Q_i(p,q)=d_i z_i^2\). The support counts primes with odd valuation in vertex norms. This replay verifies the local sieve and the Jacobian identifications that reduce the equations to the twist containing \(\lambda=1\). [Reduction to six forms](https://github.com/the-omega-institute/trureturing-books/issues/9395) · [Local and rank-zero exclusions](https://github.com/the-omega-institute/trureturing-books/issues/9415)

Run from the repository root with Python 3.11 or later.

~~~sh
python3 experiments/quantum-geometry/octant-squareclass-replay/replay.py
~~~

## Third-layer vertex reduction

Starting from the three standard basis vectors, the replay uses \(\lambda(a+b)\) on every edge. After three rounds it obtains 64 cells and 45 distinct polynomial vertex expressions in the chart \(q=1\). Sorting the coordinates gives ten orbits. The table lists the exact norm powers and orbit sizes before rescaling each vertex to a primitive representative.

| Squared norm | Orbit size |
| --- | ---: |
| \(1\) | 3 |
| \(2\lambda^2\) | 3 |
| \(6\lambda^4\) | 3 |
| \(22\lambda^6\) | 3 |
| \(\lambda^2 B\) | 6 |
| \(\lambda^2 AB\) | 6 |
| \(\lambda^4 C\) | 6 |
| \(2\lambda^4 D\) | 3 |
| \(2\lambda^4 G\) | 6 |
| \(\lambda^4 F\) | 6 |

Here each quadratic is evaluated at \((p,q)=(\lambda,1)\). For positive rational \(\lambda\), the displayed powers of \(\lambda\) and the rescalings used to clear denominators and take primitive representatives contribute only rational squares. Returning to coprime integer coordinates multiplies a quadratic by \(q^2\). The four constant classes use only primes at most 13. Since both \(B\) and \(AB\) appear, primes outside that bound occur in either of those classes exactly when they occur in \(A\) or \(B\). The factors \(2\) next to \(D\) and \(G\) affect only the prime \(2\). This gives the six forms used in the sieve.

## Local exclusions

Use the forms \(A,B,C,D,G,F\) in that order.

| Form | Polynomial | Square-free part divides |
| --- | --- | --- |
| \(A\) | \(p^2+q^2\) | \(130\) |
| \(B\) | \(2p^2+2pq+q^2\) | \(130\) |
| \(C\) | \(2p^2+6pq+5q^2\) | \(130\) |
| \(D\) | \(3p^2+4pq+2q^2\) | \(66\) |
| \(G\) | \(3p^2+3pq+q^2\) | \(273\) |
| \(F\) | \(14p^2+6pq+q^2\) | \(210\) |

Every primitive pair modulo \(\ell^k\) has a unit coordinate. Dividing by that coordinate gives either \((p:1)\) or \((1:q)\) with \(\ell\mid q\). This division scales every quadratic value by a square. For odd \(\ell\), parity of valuation and the Legendre symbol of the unit determine the local square class. At \(2\), the unit is read modulo \(8\). When the modulus leaves either datum undetermined, the sieve retains every square class in that column. Thus every discarded tuple fails a necessary local condition.

| Modulus | Surviving tuples |
| --- | ---: |
| Initial set | 524,288 |
| \(2^6\) | 768 |
| \(3^4\) | 52 |
| \(5^3\) | 9 |
| \(7^3\) | 8 |
| \(13^3\) | 7 |

## Six exclusions over the rationals

Take the indicated two equations from each twist. If \(Q_i,Q_j\) also denote their symmetric \(2\times2\) matrices, the two quadrics in variables \((p,q,z_i,z_j)\) have pencil determinant \(x d_i d_j\det(xQ_i+Q_j)\) in the affine chart. Its double cover has the same Jacobian as the intersection. Here the determinant is a cubic with a rational point at infinity. For a cubic \(a x^3+b x^2+c x\), the change \(X=ax,\ Y=ay\) gives \(Y^2=X^3+bX^2+acX\). The replay verifies an explicit rational change of coordinates from each resulting curve to a curve in the pinned Cremona table. [Fisher, §1](https://msp.org/ant/2018/12-9/ant-v12-n9-p03-s.pdf) · [Cremona table, conductors below 10,000](https://github.com/JohnCremona/ecdata/blob/6fedd3ab463a70e52061ebc0b04832ad19fd2e01/allcurves/allcurves.00000-09999) · [Cremona table, conductor 16,800](https://github.com/JohnCremona/ecdata/blob/6fedd3ab463a70e52061ebc0b04832ad19fd2e01/allcurves/allcurves.10000-19999)

| Tuple | Conditions used | Curve | Known slope |
| --- | --- | --- | --- |
| \((1,1,5,2,1,1)\) | \(A,B\) | 40a3 | \(0\) |
| \((1,2,2,3,3,14)\) | \(B,C\) | 32a4 | \(\infty\) |
| \((1,10,26,11,7,70)\) | \(G,F\) | 16800j1 | \(-3/4\) |
| \((2,1,1,1,1,1)\) | \(B,C\) | 32a4 | \(-1\) |
| \((5,2,10,3,1,6)\) | \(B,G\) | 96a1 | \(-1/2\) |
| \((5,5,1,6,7,5)\) | \(A,B\) | 40a3 | \(-2\) |

The table gives rank zero and torsion order four for each curve. At the known slope, positive definiteness gives four distinct points from the two independent square-root signs. A rational point identifies the genus-one intersection with its Jacobian, so those four points exhaust it. The only surviving tuple for positive slopes is \((2,5,13,1,7,21)\). Excluding other slopes within this tuple uses the separate descent over \(\mathbb Q(i)\) and elliptic Chabauty. [Gaussian descent](https://github.com/the-omega-institute/trureturing-books/issues/9446) · [Elliptic Chabauty](https://github.com/the-omega-institute/trureturing-books/issues/9447)
