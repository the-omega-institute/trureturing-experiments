# The critical same-sign pressure tangency

At the repeated-root pressure threshold, a same-sign even tangency in the three-amplitude model gives a sharp polynomial transfer in the balanced Fourier variables. The transfer grows as \(k^{(m-2)/(3(m+2))}\) for contact order \(m>2\), uniformly over all pairs of times in a fixed slab, with a matching lower bound on shrinking intervals. [Warm detuning on either side of the threshold](https://github.com/the-omega-institute/trureturing-experiments/pull/1886) · [Research issue #1887](https://github.com/the-omega-institute/trureturing-experiments/issues/1887)

## The repeated pair has a simple squared gap

Fix constant real \(\beta,F,D\) with \(D>0\) and \(-\beta FD=2r^3\), \(r>0\). Take the critical scaled pressure \(\sigma^2=3r^2\), so the physical pressure parameter is \(\sigma k^{-2/3}\). Assume \(\Delta(t)=t^m c(t)\) with \(m>2\) even and \(c\) smooth and strictly positive on the slab. Let \(K=k^{1/3}\), \(\delta=k^{-2/(3m)}\), \(\tau=t/\delta\), \(L=K\delta\), and \(\eta=K^2\Delta(t)\). In \((s,k^{-2/3}\nu,k^{-1/3}d)\) the generator in time \(\tau\) is \(L A(\eta)\) with
\[
 A(\eta)=
 \begin{pmatrix}
 -i\eta&0&\beta\\
 iF&0&\sigma^2/D\\
 0&-D&0
 \end{pmatrix},
 \qquad \det(zI-A(\eta))=(z+i\eta)(z^2+3r^2)-2ir^3 .
\]
At \(\eta=0\) the roots are \(ir,ir,-2ir\). At every \(\eta>0\) they are distinct and imaginary. In the real \(z=iy\) equation the function \((y+\eta)(3r^2-y^2)\) exceeds \(2r^3\) at \(y=r\), vanishes at both acoustic endpoints, and tends to infinity at negative infinity. Three disjoint sign changes give the three real roots.

Near \(\eta=0\), project onto the repeated cluster and the isolated simple root by separate spectral contours. These projections are smooth at zero. Use smooth bases to split the matrix and subtract half the cluster trace \(\lambda_{\rm av}(\eta)\), which is imaginary. Denote the traceless cluster by \(B(\eta)\). The cluster satisfies \(B(\eta)^2=-G(\eta)I\), where \(G(0)=0\) and \(G>0\) for small \(\eta>0\). To compute its linear term, factor the characteristic polynomial as
\[
 (z-\lambda_3(\eta))\bigl((z-\lambda_{\rm av}(\eta))^2+G(\eta)\bigr).
\]
Differentiate at \(\eta=0,z=ir\). The left side contributes \(2ir^2\), while the factored expression contributes \(3irG'(0)\). Hence \(G'(0)=2r/3>0\). At zero the repeated eigenvector space is one-dimensional, since \(d=0\) in an eigenvector forces \(\nu=s=0\) by the last two equations. Choose a vector \(v\) for which \(B(0)v\ne0\). In the smooth basis \((B(\eta)v,v)\), the traceless cluster has rows \((0,1),(-G,0)\).

## An upper bound retaining the sharp norm factors

Write the two cluster components as \(a,b\), and the simple component as \(z_3\). The connection from the smooth basis contributes a matrix bounded in norm by \(C|\eta'|\), with prime now denoting \(\tau\) differentiation. This follows because the matrices and bases depend only on \(\eta\). Set \(\rho=L^{-2/(m+2)}\), \(q_0=\rho^{m/2}\) and
\[
 q=\max(\sqrt{G(\eta)},q_0),\qquad Z=(q a,b,z_3).
\]
Choose the cluster neighborhood \(0\le\eta\le\eta_0\) small enough that \(G\) is increasing and \(q\le1\) for large \(k\). The two off-diagonal terms in the \(Z\) equations are \(+Lq,-Lq\), plus a lower entry \(L(q^2-G)/q\). The skew pair and the common imaginary phase leave the norm unchanged. The extra lower entry is supported where \(|\tau|\le C\rho\), since \(\eta=c(\delta\tau)\tau^m\) and \(G(\eta)\) is comparable to \(\eta\). Its integrated magnitude is at most \(C L q_0\rho=C\). The connection contributes at most \(C\int|\eta'|/q\,d\tau\), bounded uniformly because \(\eta\) is monotone on each near-zero side and \(1/\sqrt{G(\eta)}\) is integrable at zero.

The weight adds \(q'/q\) to the first diagonal entry of the \(Z\) system. On an incoming segment it is nonpositive in the direction of evolution. On an outgoing segment its contribution to the norm bound is the ratio of the final and initial \(q\). Writing this bound in the original cluster variables divides by the final \(q\), so the loss is at most \(C/q_0\). This applies also to segments wholly incoming or wholly outgoing. For a transfer across zero one first applies the incoming bound and then the outgoing bound in \(Z\), undoing the weight just once at the final time. Thus near zero all pairs of times have balanced transfer at most \(C L^{m/(m+2)}\). All steps apply in either orientation of time.

At \(\eta\ge\eta_0\), use the uniformly bounded imaginary-band projectors. As in the strictly warm calculation their derivatives in \(\eta\) decay as \(O(\eta^{-2})\) at infinity. The symmetrizer energy gives a bounded transfer through these outside segments. In fact the total variation of \(\arctan\eta\) there is uniformly bounded, by monotonicity near zero and the large lower bound on \(\eta\) away from zero. Joining the outer and near-zero estimates preserves the claimed power.

## A matching lower bound in the balanced variables

Choose data at \(t=0\) with \((a,b,z_3)=(0,1,0)\). On a one-sided window \(\tau=\rho \xi\) use the pair \((q_0a,b)\) while retaining \(z_3\), and remove the imaginary average phase and the simple-root phase separately. These scalar unitary operations preserve norms. The pair equations converge on every bounded \(\xi\) interval to
\[
 X_\xi=Y,\qquad Y_\xi=-G'(0)c(0)\xi^m X,\qquad (X(0),Y(0))=(0,1).
\]
Indeed \(L q_0\rho=1\) and \(G(c(t)\rho^m\xi^m)/q_0^2\) tends uniformly to \(G'(0)c(0)\xi^m\). The basis connection after the rescaling has integrated norm \(O(\rho^{m}/q_0)=O(\rho^{m/2})\). The removed phases do not affect this bound. Continuous dependence in the finite-dimensional system gives \(|X(\xi_*)|\ge c_*>0\) at a fixed sufficiently small positive \(\xi_*\), since the limiting derivative at zero is one. It follows that \(|a|\ge c_*/q_0\) there. Smooth basis changes have uniform inverse bounds, so this is a lower bound on the transfer in balanced Fourier variables.

Since \(L=k^{(m-2)/(3m)}\), the sharp balanced exponent is \((m-2)/(3(m+2))\). In unscaled field variables the earlier Fourier rescaling gives at most an additional \(k^{2/3}\) factor for the upper bound. The claim here uses fixed feedback coefficients and the exact critical value throughout the slab. More general variation of the feedback at the critical repeated pair, and realization of the model in a fully constrained fluid–gravity solution, remain open.

## Replay

The exact fixture checks the squared-gap coefficient obtained from the determinant. The numerical test integrates the full three-mode generator on the inner scale for several normalization factors, starting from a generalized eigenvector of the repeated cluster. The estimates above give the continuum bounds.

~~~sh
python3 -B ch39-critical-warm-tangency.py
~~~
