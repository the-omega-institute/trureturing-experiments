# A finite invariant-mass cutoff for the tensor response

Use the retarded Pauli–Villars logarithm with finite regulator mass \(M>0\) from Anderson, Molina-París and Mottola, Appendix A. Choose zero finite local Weyl contact in this subtraction convention. On flat spacetime let \(z\) denote the symbol of \(\partial_t^2-\Delta\), write \(B=M^2\), and let \(\lambda>0\) be the coefficient multiplying the quantum term in the normalized tensor equation. For the conformal scalar convention, \(\lambda=16\pi G_{\mathrm N}\epsilon b_0\). The inverse tensor symbol is
\[
 K_M(z)=\log z-\log(z+B),\qquad
 Q(z)=1+\lambda zK_M(z),\qquad F(z)=\frac1{zQ(z)} .
\]
The difference of logarithms has its cut on \([-B,0]\). The cutoff criterion below depends on the stated choice of local contact. [Retarded regulator, Eqs. (A20)–(A21)](https://arxiv.org/pdf/0907.0823#page=55)

## The spectral measure and the threshold

Write \(A=1-\lambda B\). The identity \(K_M(z)=-\int_0^B (z+s)^{-1}\,ds\) gives
\[
 Q(z)=A+\lambda\int_0^B \frac{s}{z+s}\,ds .
\]
For nonreal \(z\), the imaginary part of \(Q\) has the opposite strict sign to the imaginary part of \(z\). On each real interval outside the cut \(Q'<0\). The limits are \(Q(0^+)=1\), \(Q(-B^-)=-\infty\), and \(Q(\pm\infty)=A\). Consequently \(Q\) has one simple zero \(p_a<-B\) for \(A>0\), no zero for \(A=0\), and one simple zero \(p_a>0\) for \(A<0\). When this zero exists, the residue \(R=1/(p_a Q'(p_a))\) has the sign of \(-p_a\).

For \(0<s<B\), the value of \(Q\) on the upper side of the cut is \(1-\lambda s\log(s/(B-s))-i\pi\lambda s\). The spectral density is therefore
\[
 \rho(s)=-\frac1\pi\operatorname{Im}F(-s+i0)
    =\frac{\lambda}{[1-\lambda s\log(s/(B-s))]^2+(\pi\lambda s)^2}.
\]
It is positive and integrable, with limits \(\lambda\) at zero and zero at \(B\). The resulting inverse is
\[
 F(z)=C+\frac1z+\int_0^B\frac{\rho(s)}{z+s}\,ds+
                    \frac{R}{z-p_a},
\]
where the isolated term is omitted at \(A=0\). For \(A\ne0\), \(C=0\). At \(A=0\), expanding \(Q=B/(2z)-B^2/(3z^2)+O(z^{-3})\) gives \(F=2/B+4/(3z)+O(z^{-2})\), so \(C=2/B\). To prove the representation, subtract the constant and the isolated poles from \(F\). Deform its Cauchy contour around the cut. The remainder is \(O(1+|\log |z||)\) at zero, bounded at \(-B\), and \(O(1/z)\) at infinity, so the endpoint and outer circles give zero in the limit. The upper-lip imaginary part then gives the displayed integral. Comparing the coefficient of \(1/z\) gives \(1+\int_0^B\rho+R=1/A\) away from threshold and \(\int_0^B\rho=1/3\) at threshold.

Every resolvent in this expression can use its zero-incoming retarded prescription. A constant gives a spacetime delta. Thus the inverse is a nonnegative mixture of retarded Klein–Gordon kernels with nonnegative squared masses, with an additional nonnegative local contact at threshold, exactly when \(\lambda M^2\le1\). Below threshold the atom lies at squared mass \(-p_a>B\) and has positive residue. Above threshold the squared mass is \(-p_a<0\), with negative residue. At spatial frequency \(k<\sqrt{p_a}\), the latter retarded kernel contains an exponentially growing term.

## Exact inverse for a covariant scalar model

On a prescribed smooth globally hyperbolic metric, put \(P=-\Box_g\) and \(G_s=(P+s)^{-1}_{\rm ret}\). Work on smooth zero-incoming sources on a finite Cauchy slab with a compact causal corridor. The finite-slab wave estimates and the retarded resolvent identity give continuous \(G_s\) with uniform bounds in each fixed smooth seminorm for \(s\) in a compact real mass interval. Put
\[
 K_M(P)=-\int_0^B G_s\,ds,\qquad
 Q(P)=I+\lambda P K_M(P)=AI+\lambda\int_0^B sG_s\,ds .
\]
Let \(dm(t)=\delta_0+\rho(t)\mathbf1_{(0,B)}\,dt+R\delta_{-p_a}\), omitting the last term at threshold, and define \(\mathcal R=CI+\int G_t\,dm(t)\). These operations preserve causal support and commute on this source space. We show \(P Q(P)\mathcal R=\mathcal R P Q(P)=I\). [Finite-slab retarded resolvents](https://github.com/the-omega-institute/trureturing-experiments/blob/af7084b1ba03421e7be8a45085e02334aab6170d/experiments/quantum-geometry/radiation-covariant-frozen-inverse/README.md)

Expand the product using \(PG_t=I-tG_t\), and use \(AC=0\). Its constant term is
\(A m(\mathbb R)+C\lambda\int_0^B s\,ds=1\).
The remaining terms are integrals of \(G_t\) and \(G_sG_t\) against finite compactly supported signed measures. The identities
\[
 G_sG_t=\int_0^1 G_{(1-u)s+ut}^2\,du,\qquad
 G_s=G_d+\int_s^d G_u^2\,du
\]
follow by differentiating the resolvent with respect to its mass parameter. Choose \(d\) an upper bound on all masses. The resulting coefficient of \(G_d\) equals the coefficient of \(1/z\) in the scalar product \(zQ(z)F(z)-1\), so it vanishes. The remaining operator is \(\int G_u^2\,d\nu(u)\) for a finite compactly supported signed measure \(\nu\). The scalar product shows that \(\int(z+u)^{-2}\,d\nu(u)=0\) for all sufficiently large real \(z\). Expanding in \(1/z\) gives vanishing polynomial moments and hence \(\nu=0\). Compact mass ranges and the finite-slab seminorm bounds justify the integrations and their interchange. Commutation gives the other inverse identity.

This construction specifies a scalar functional model on a fixed geometry. Deriving the finite regulator's full tensor stress variation on the expanding radiation branch and proving a corresponding stability estimate remain open. [Unregulated radiation response](https://github.com/the-omega-institute/trureturing-experiments/pull/3461)

## Replay

Run the script from this directory.

    python3 ch39-radiation-finite-regulator.py

It checks the three regimes against the exact scalar inverse, including the signs of the atom residues, the continuum sum rules and the critical contact. A first-derivative check tests the resolvent identity on a two-dimensional Jordan block.
