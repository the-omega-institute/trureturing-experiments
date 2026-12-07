# Exact world-operator pinching from a quadratic volume clock

For the tensor code with eight distinct radiative energies, the quadratic volume-clock evolution and a trace over a prepared shape packet realize the uniform world-operator pinching channel exactly at every sufficiently large hold. Any prescribed diagonal phase can be included before pinching, including the seven-plus, one-minus sign. The packet is chosen for the hold and the pinching fraction. [Physical volume-clock space](https://github.com/the-omega-institute/trureturing-experiments/pull/1742) · [Distinct tensor code energies](https://github.com/the-omega-institute/trureturing-experiments/pull/1756) · [Research issue #1762](https://github.com/the-omega-institute/trureturing-experiments/issues/1762)

## Shape averaging is a phase correlation

In the normally ordered quadratic Taub model on the expanding branch, take \(N\ge2\) logical basis states of distinct radiative energies \(E_0,\ldots,E_{N-1}>0\). Each word has total spatial momentum zero. In the normalized fixed-volume Hilbert space, the logical input is independent of the common shape packet in \(L^2(\mathbb R^5,dp)\). Its shape energy is \(e=|p|^2/(2\mathcal I)\) with \(\mathcal I=M_P^2V_0\). For dimensionless hold \(t=\Delta a/\sqrt b\), the phase of word \(j\), relative to word zero, is
\[
z_j(e)=\exp[-it(\sqrt{E_j+e}-\sqrt{E_0+e})],\qquad z_0=1 .
\]
Tracing the shape momentum multiplies each off-diagonal logical matrix entry by the corresponding entry of
\[
C=\int z(e)z(e)^*\,d\nu(e),
\]
where \(\nu\) is the shape-energy law in the normalized physical norm. In radial coordinates \(dp\) is a positive constant times \(e^{3/2}de\,d\Omega\). Every probability density built from squared smooth, mutually disjoint bumps supported inside a positive bounded energy interval is therefore realized by a smooth radial \(L^2\) shape packet. This is a Schur channel on every logical input. [Schur mixed-unitary characterization](https://arxiv.org/abs/1807.06491)

## Sampling all relative phases with one clock

Fix a nonempty open interval of positive shape energies and choose a smooth probability bump supported strictly inside it. For an integer Fourier character of the \((N-1)\)-torus of relative phases, its phase divided by \(t\) is \(\sum_j n_j\sqrt{E_j+e}\) for integers \(n_j\) summing to zero. If a nontrivial such combination were constant on an interval, real analyticity would extend that identity to all \(e>0\). Its large-\(e\) expansion first makes the constant zero. Then the first \(N\) coefficients give \(\sum_j n_jE_j^\ell=0\) for \(0\le\ell<N\), since the binomial coefficients of the square root never vanish. The Vandermonde matrix for the distinct energies is invertible. Thus the combination is nonconstant.

Its derivative has finitely many zeros on the compact support of the bump. Leaving small neighborhoods of these critical energies and applying integration by parts to the remainder shows that every nontrivial torus Fourier moment tends to zero as \(t\to+\infty\). Trigonometric polynomial approximation gives weak convergence of the new relative-phase law to the Haar probability. Consequently at every sufficiently large hold, the phase curve meets all members of any fixed finite collection of nonempty phase neighborhoods within the prescribed energy interval.

## A finite interior margin for pinching

Use coordinates \((\operatorname{Re}C_{ij},\operatorname{Im}C_{ij})_{i<j}\) for the affine space of Hermitian matrices with unit diagonal. Write \(m=N(N-1)/2\), so the relative coordinate dimension is \(2m\), the identity gives zero, and each phase matrix has Euclidean off-diagonal coordinate norm \(\sqrt m\). For an odd prime \(p\ge N\), take the \(p^2\) phase vectors indexed by \(r,s\in\mathbb F_p\),
\[
v_j(r,s)=\exp(2\pi i(rj+sj^2)/p),\qquad 0\le j<N.
\]
The ordered off-diagonal character frequencies \((i-j,i^2-j^2)\) are distinct and nonzero. One recovers \(i+j\) by dividing the second entry by the first, then recovers the ordered pair because \(2\) is invertible. Character orthogonality implies zero off-diagonal mean and covariance \(I_{2m}/2\). Real and imaginary cross terms vanish, with the two opposite frequencies on each unordered pair supplying its real and imaginary variances.

Let \(Z\) be any unit real functional evaluated on the grid coordinates, and let \(h\) be its maximum. Then \(Z\in[-\sqrt m,h]\), with mean zero and second moment \(1/2\). Averaging \((h-Z)(Z+\sqrt m)\ge0\) gives \(h\ge1/(2\sqrt m)\). The support-function inequality in every direction shows that the grid convex hull contains the centered ball of that radius.

For any target phases \(v\) and fixed \(0<\eta\le1\), the points of this grid and \(vv^*\) therefore have a convex hull containing a ball of radius \(\eta/(2\sqrt m)\) about
\[
C_{\eta,v}=(1-\eta)vv^*+\eta I.
\]
Choose phase neighborhoods of the grid and the target so small that the change of each off-diagonal vector is less than half this radius. Every sufficiently large fixed hold visits all the neighborhoods. Choose disjoint energy intervals of visits and average each vector against a normalized squared smooth bump there. The resulting finitely many averaged vectors retain the exact target in their convex hull: the support function decreases by at most the chosen vector error. Their nonnegative convex weights specify a single normalized radial shape packet, formed from the disjoint subpackets with amplitudes equal to the square roots of the weights. Carathéodory's theorem needs at most \(2m+1\) nonzero weights in the final packet. For eight words, \(p=11\) supplies 121 grid phases and at most 57 subpackets are used. The argument also realizes any fixed interior point of the convex hull of all phase matrices, using a finite set whose convex hull contains the point with positive margin.

For \(v=(1,1,1,1,1,1,1,-1)\) and the equal-amplitude logical input, this yields the exact density \(\bigl((1-\eta)vv^*+\eta I_8\bigr)/8\), the world operator for that signed seed. Setting \(v=(1,\ldots,1)\) realizes the uniform pinching map itself on arbitrary logical inputs. The construction proves a finite waiting threshold for each chosen target and support interval. It leaves the quantitative size of that threshold open.

## Exact attainable masks at a fixed hold

Fix \(t\ne0\). Let \(K_t\) be the closed convex hull of the phase masks along the allowed energy interval. It is full dimensional in the real off-diagonal coordinates. To see this, suppose there is an affine relation among \(1\) and the functions \(Z_i/Z_j\), with \(Z_j(e)=\exp(it\sqrt{e+E_j})\). Continue the relation in complex \(e\) around the separate branch points \(-E_j\). The loop at \(-E_j\) replaces \(Z_j\) by \(Z_j^{-1}\) and preserves the other roots. Apply the differences with respect to the two branch flips at \(i,j\). Only the ordered pair \(i,j\) and its reverse survive. Both receive the same nonzero analytic factor, so their original coefficients satisfy \(a_{ij}+a_{ji}=0\). Applying one branch difference at \(i\) to the resulting antisymmetric sum and dividing its nonzero factor gives
\[
\sum_{j\ne i} a_{ij}\cos(t\sqrt{e+E_j})=0.
\]
These cosine functions are entire in \(e\) and are linearly independent. At \(e=-R\) with \(R\) large, divide their hyperbolic-cosine values by \(e^{|t|\sqrt R}/2\). The expansion in \(R^{-1/2}\) at each fixed order \(r\) has a polynomial in \(E_j\) of degree \(r\) with leading coefficient \((-|t|/2)^r/r!\). The exponentially small opposite branch has zero coefficients in this expansion. The polynomials through degree \(N-1\) form a triangular basis of the ordinary monomials, so the Vandermonde matrix implies all \(a_{ij}=0\). The constant coefficient also vanishes. This excludes an affine relation for the real mask curve.

Every normalizable common shape packet at that hold gives a point in the interior of \(K_t\). If it gave a boundary point, a supporting functional would have to take its maximum value almost surely along the energy law. The functional on the phase curve is analytic and nonconstant by full dimension, so the maximizing energy set is discrete inside the interval and has zero probability. Conversely, for a fixed interior target there is a finite set of phase-curve points whose convex hull contains the target with positive margin. For example, approximate the vertices of a small full-dimensional cross-polytope around the target by finite convex combinations of curve points and take their union. Replacing these points by the smooth energy subpacket averages preserves the margin at small enough errors. Thus smooth common packets attain exactly the interior of \(K_t\).

## Exact boundary and energy degeneracy

At a fixed nonzero hold, a normalizable common packet cannot produce a diagonal unitary channel. For any pair of distinct energies, its relative phase is strictly monotone before reduction modulo \(2\pi\), so it agrees with any one prescribed phase only at a countable set of shape energies. The packet's absolutely continuous shape law assigns that set zero mass. An averaged phase correlation of modulus one would require agreement almost surely. In particular, \(\eta=0\) is unavailable at any nonzero hold. Repeated energies instead give common phases in each equal-energy block, with no attenuation of coherences inside it. The same construction on distinct blocks can pinch between those blocks.

The calculation supplies a target-dependent clock preparation in the specified quadratic model. A clock preparation rule from nonlinear dynamics, and local spacetime implementations of the tensor mode readouts, remain open.

## Replay

The rational replay verifies the actual square energies, the prime-field frequency injection, orthogonality for the real off-diagonal coordinates, and the finite margin and packet count. The phase visits and normalizable packet existence follow from the analytic and convexity arguments.

~~~text
python3 ch39-volume-pinching.py
~~~
