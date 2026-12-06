# Ordinary Jacobi closure on a scalar lattice

A scalar bracket with a translation-invariant finite-range stencil on an infinite lattice is zero if it satisfies the ordinary Jacobi identity. On a periodic grid a nonzero scalar Lie bracket requires an interaction radius of at least one quarter of the period in some direction. This limits a nonlinear fixed-grid construction that assumes a closed scalar coefficient sector for tangential diffeomorphisms. [Research issue #1393](https://github.com/the-omega-institute/trureturing-experiments/issues/1393) · [Staggered linearized scalar source](../staggered-point-split-source/README.md)

## A constraint on the Fourier symbol

Over \(\mathbb R\) or \(\mathbb C\), let a scalar bilinear alternating bracket on \(\mathbb Z^d\) be given by finitely many coefficients \(b_{ij}\):
\[
 [f,g](x)=\sum_{i,j} b_{ij} f(x+i)g(x+j).
\]
Translation invariance makes the coefficients independent of \(x\). For \(z\in(\mathbb C^\times)^d\) let \(e_z(x)=z^x\). On characters the bracket is \( [e_z,e_w]=B(z,w)e_{zw}\), where \(B(z,w)=\sum_{i,j}b_{ij}z^i w^j\) and multiplication of the frequency vectors is coordinatewise. Alternation means \(B(z,w)=-B(w,z)\). The Jacobi identity gives the Laurent polynomial identity
\[
 B(z,w)B(zw,u)+B(w,u)B(wu,z)+B(u,z)B(uz,w)=0.
\]
It suffices to test on the unit tori, since a Laurent polynomial vanishing there has all Fourier coefficients zero. If the bracket is initially defined only on finite-support sequences, the same symbol identity follows by testing its finite Jacobi stencil on finite patches of characters.

Suppose \(B\ne0\). Formally expand the Laurent polynomial \(B(z,1+t)\) in the components of \(t\) at zero. This expansion is nonzero because multiplying by a monomial in \(1+t\) clears its denominators, and substitution \(u=1+t\) is injective on polynomials. Take the least total degree \(m\) with a nonzero coefficient and choose a monomial \(t^\gamma\) of that degree whose coefficient \(b(z)\) is nonzero. In the Jacobi identity, each summand includes a factor with all orders below \(m\) zero. The coefficient of \(t^\gamma\) is therefore
\[
 B(z,w)b(zw)+B(w,z)b(w)-B(z,w)b(z)
 =B(z,w)[b(zw)-b(w)-b(z)] .
\]
The Laurent polynomial ring is a domain, so \(b(zw)=b(z)+b(w)\). For each nonzero Laurent exponent \(k\), the \(z^k w^k\) coefficient of this equality forces the corresponding coefficient of \(b\) to vanish. The constant coefficient also vanishes because it would equal twice itself. This contradicts the choice of \(b\). The argument includes \(m=0\) and does not assume a product or a derivative formula for the bracket. Related lattice Leibniz obstructions start from a specified bilinear product and difference operator. [Kato, Sakamoto and So](https://arxiv.org/abs/0803.3121)

The Jacobi defect also has an explicit nonzero coefficient whenever the stencil is nonzero. Use the lexicographic order on \(\mathbb Z^d\). By alternation the supports in the two exponent arguments have the same extrema. If the largest exponent \(M\) is positive, write \(b_M(z)\) for the coefficient of \(u^M\) in \(B(z,u)\). The coefficient of \(u^{2M}\) in the Jacobi polynomial is \(b_M(z)b_M(w)(z^M-w^M)\), since \(2M>M\) and the only extremal sum of two exponents is \(M+M\). If \(A\) is the largest exponent of \(b_M\), the coefficient at \((z,w,u)\) exponents \((A+M,A,2M)\) is \(b_{A,M}^2\). The opposing term requires \(A+M\) in the support of \(b_M\), where it is absent. If the smallest exponent \(M\) is negative, the same argument takes the smallest \(A\) and the coefficient at the same expression \((A+M,A,2M)\). A nonzero alternating symbol always has at least one such extremum, because a support with only zero exponents yields a constant.

## Finite periods and exact examples

For a rectangular periodic lattice with periods \(N_\ell\), suppose the representatives of every stencil offset in each direction \(\ell\) have absolute value at most \(R_\ell\). If \(N_\ell>4R_\ell\) for every \(\ell\), the Jacobi identity on all discrete characters forces the same Laurent identity. Indeed every exponent of each \(z_\ell,w_\ell,u_\ell\) in the Jacobi polynomial is between \(-2R_\ell\) and \(2R_\ell\). After multiplying by a monomial the coordinate degrees are at most \(4R_\ell\). Vanishing on the product of all \(N_\ell\)-th roots of unity yields the zero polynomial by interpolation one coordinate at a time. Thus every nonzero scalar Lie stencil must use \(R_\ell\ge N_\ell/4\) in at least one direction.

For example, take the centered difference \(D f(x)=[f(x+1)-f(x-1)]/2\) on a cycle of length eight. For the natural bracket \([f,g]=fDg-gDf\), the cyclic sum \([[f,g],h]+[[g,h],f]+[[h,f],g]\) on the impulses at sites \(0,1,2\) is \((-e_0+e_2)/4\), where \(e_i\) here denotes the site impulse. A nonzero ordinary Lie bracket is available on every even cycle by coupling antipodal sites:
\[
 [f,g](x)=f(x)g(x+N/2)-g(x)f(x+N/2).
\]
On each independent pair it has output \((\det,-\det)\). Its Jacobiator is alternating trilinear on a two-dimensional space and thus vanishes. Translation maps antipodal pairs to antipodal pairs. The interaction distance is half the cycle.

The continuum one-axis vector-field bracket \([f\partial_x,g\partial_x]=(fg'-gf')\partial_x\) is nonzero. A fixed-width scalar local stencil with ordinary Jacobi therefore cannot reproduce it on a closed axis sector as the mesh shrinks. The conclusion assumes a fixed lattice, scalar coefficients, a field-independent bilinear law and closure on that sector. Metric-dependent brackets, representations on a larger space of operators, and twisted Jacobi relations require distinct analyses.

The replay computes the exact impulse counterexample and its Laurent Jacobi coefficients. It checks the extremal coefficient formula for both a positive upper extremum and a negative lower extremum. It verifies all basis triples of the antipodal bracket on three finite cycles.

~~~sh
python3 experiments/quantum-geometry/lattice-scalar-jacobi/ch39-lattice-scalar-jacobi.py
~~~
