# Frozen boundary channels at the first four-standing radiation threshold

At the first critical reading of the actual \(1,2,3,4\) standing-mode Hamiltonian, each of the two mixed quartic null rays has a nonzero cubic coefficient. Each null ray supplies two opposite boundary fluxes on the oriented end where the cubic is positive. Along that end the eikonal momentum is of order \(\sqrt{x}\), and an infinite sequence of three-oscillator boundary references has amplitude \(x^{-5/4}\) and square-integrable polynomial action. The minimal symmetric operator has deficiency indices \((\infty,\infty)\).

## Canonical reduction at each null ray

Use the exact quartic root and critical cubic enclosure from the preceding threshold calculation. [Four-standing threshold certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md) The real polynomial \(H\) includes the free oscillators, the actual cubic and quartic Wick terms at fixed nonzero coupling, and all lower Weyl terms. Multiplying the frozen expression by a positive clock factor preserves its maximal and minimal domains. The geometry and root box are pinned to the threshold verifier SHA-256 `4304504eaa910c854f00a43270a05dcdf1affd38f259d38a707739eddb479925`. Choose a fixed real symplectic chart sending the selected null line to the \(x\)-axis. Orient \(x\) so that the pure \(x^3\) coefficient \(C\) is positive. Write \(\eta\) for its conjugate momentum and \(U\in\mathbb R^6\) for the transverse phase-space variables.

The radical of the quartic Hessian at \((x,\eta,U)=(1,0,0)\) contains the \(x\)-axis by homogeneity and stationarity. Its form on the other seven variables is strictly negative definite. A constant symplectic shear fixes the ray and removes the mixed \(\eta U\) term from this form. In fact if the negative Hessian block is \(a_0\eta^2+2\eta d^{\mathsf T}U+U^{\mathsf T}B_+U\), complete the square by \(U'=U+B_+^{-1}d\,\eta\) and change \(x\) by the uniquely prescribed transverse linear functional to preserve the symplectic form. The new slope coefficient is \(a=a_0-d^{\mathsf T}B_+^{-1}d>0\). The normal block is still negative definite. Metaplectic covariance of the Weyl polynomial implements these fixed changes exactly.

The quartic and cubic thus have the exact decompositions
\[
 H_4=x^2[-a\eta^2+B(U)]+x\,Q_3(\eta,U)+Q_4(\eta,U),\qquad
 H_3=C x^3+x^2[\ell_\eta\eta+\ell_U(U)]+x\,T_2(\eta,U)+T_3(\eta,U),       \tag{1}
\]
where \(B<0\) and the numbered polynomials are homogeneous of the indicated degrees. Keep every transverse coefficient. In particular the term of \(Q_3\) proportional to \(\eta^2 U\) contributes an additional affine row to the leading transverse oscillator. The lower Weyl polynomial has degrees at most two. The other critical line need not be a coordinate axis in this chart. All estimates below concern a cone about the chosen oriented half-line. The two half-lines are distinct by the certified global geometry.

## The half-density expansion

On \(x>0\), put \(y=\sqrt{x}\) and unitarily pass to \(v(y)=\sqrt{2y}\,u(y^2)\). Let \(s\) be either of the two real numbers \(\pm\sqrt{C/a}\). Choose an eikonal
\[
 S(x)=\tfrac23 s x^{3/2}+b x,\qquad
 b=\frac{q s^2+\ell_\eta}{2a},
 \qquad q=Q_3(1,0).
\]
Conjugate \(H^w\) by \(e^{iS}\) and the half-density. The terms of powers \(y^6,y^5\) then vanish. The first is \(C-as^2\), and the second is \(s(-2ab+q s^2+\ell_\eta)\). There is no \(y^5 U\) term because the critical \(\eta U\) block has been removed.

For precision write the resulting differential expression, with \(U\) Weyl quantized separately, as
\[
 K=V_0(y)+\sum_{m=1}^4 \tfrac12\{V_m(y),D_y^m\}_+ ,                     \tag{2}
\]
where the \(V_m\) are finite Laurent polynomials in \(y\) with formally self-adjoint transverse polynomial coefficients. This symmetric ordering exists by induction on differential order. The highest left-ordered coefficient of a formally symmetric differential expression equals its adjoint. Subtract its symmetrized product with \(D_y^m\) and descend in order. The transformation is explicit: the rephased image of \(D_x\) is
\[
       s y+b+\frac1{2y}D_y+\frac{i}{4y^2}.
\]
For an original Weyl monomial \(x^j\eta^k\), its left-ordered representation before the change is
\(\sum_{l=0}^k \binom{k}{l}(-i/2)^l(j)_l x^{j-l}D_x^{k-l}\).
Here \((j)_l=j(j-1)\cdots(j-l+1)\). Replacing \(x\) by \(y^2\) and \(D_x\) by the displayed expression gives (2) by a finite expansion.

The retained coefficients in (2) are
\[
 \begin{split}
 V_0(y)&=y^4 L+y^3 L_1+y^2 L_2+O_{\rm pol}(y),\\
 V_1(y)&=g y^4+ g_1 y^3+y^2 G_2+O_{\rm pol}(y),\qquad g=-as,\\
 V_2(y)&=d_2y^2+O_{\rm pol}(y),\qquad d_2=-a/4,\\
 V_3(y)&=O_{\rm pol}(1),\qquad V_4(y)=O_{\rm pol}(y^{-2}).              \tag{3}
 \end{split}
\]
The notation \(O_{\rm pol}(y^d)\) means a finite Laurent polynomial whose exponents are at most \(d\) and whose coefficients are fixed transverse polynomial operators. All estimates below are on \(y\ge1\) and finite transverse oscillator spans, so each of these powers is an actual norm bound there. In (3), \(g_1\) is real scalar, \(L=B^w+\) a real affine polynomial of degree at most one, and \(L_1,L_2,G_2\) are the full real coefficient operators at those powers. Their formulas are the finite coefficient extraction in (2).

Here is the degree check on (3). Give \(x,\eta,U\) weights \(2,1,0\) in \(y\). The largest weight in (1) is six. Each retained transverse derivative in \(U\) commutes with the longitudinal calculation. Replacing an eikonal \(\eta\) factor by the coefficient of \(D_y\) loses two powers of \(y\). A longitudinal ordering derivative loses three powers, whether it differentiates a physical \(x^j\) or a power of the eikonal in \(y\). The half-density correction also loses three. Hence the coefficients at powers \(4,3\) in \(V_1\), and at power \(2\) in \(V_2\), arise from their real symbolic terms before ordering. The leading \(V_1\) comes from \(-a y^4(sy+(2y)^{-1}D_y)^2\), and the coefficient of \(y^3D_y\) comes only from pure longitudinal rows of weight at least five. The transverse quadratic at power four in \(V_0\) is exactly \(B^w\). The affine additions there come from \(x^2\ell_U\) and from the \(\eta^2 U\) row of \(xQ_3\) after substituting \(s\sqrt{x}\). Symmetrizing can alter \(V_0\) by lower ordering powers, all included in \(L_1,L_2\). This proves (3) for the full operator.

## Compensated references with square-integrable action

Complete the square in \(L\) by a fixed Weyl displacement, and diagonalize its negative definite quadratic by a fixed linear symplectic congruence. Its affine metaplectic implementation gives a full Schwartz product Hermite basis with real eigenvalues of the form \(d-\sum_{j=1}^3\omega_j(2n_j+1)\), where \(\omega_j>0\). Each eigenspace is finite even at resonant frequencies. Every fixed transverse polynomial maps a finite set of these basis vectors into a finite set.

For a chosen eigenvalue \(\lambda\), write \(A=L-\lambda\), let \(\Pi\) be its eigenprojection, and put \(\beta=-\lambda/g\). Diagonalize the finite Hermitian operator \(\Pi L_1\Pi\) on this eigenspace. For each normalized eigenvector \(\phi\) with eigenvalue \(\nu\), put
\[
 \gamma=-(\nu+g_1\beta)/g,\qquad K_1=L_1+g_1\beta+g\gamma.
\]
The compression \(\Pi K_1\Pi\) annihilates \(\phi\). Consider
\[
       v(y)=e^{i\beta y}y^{-2+i\gamma}
                          (\phi+y^{-1}v_1+y^{-2}v_2).                 \tag{4}
\]
The conjugated \(y^4\) row on its bracketed amplitude is \(A\), and the \(y^3\) row on a constant amplitude is \(K_1\). The real exponent \(-2\) in (4) cancels the imaginary contribution of \(\tfrac12\{g y^4,D_y\}_+\). Its derivative on \(y^{-1}v_1\) adds \(ig\) to the \(y^2\) row. More explicitly the \(y^2\) coefficient on the constant vector in (4) is
\[
        M=L_2+\beta G_2+d_2\beta^2+g_1\gamma+\tfrac i2 g_1 .
\]
Indeed the symmetrization of \(g_1y^3 D_y\) and the derivative of \(y^{-2+i\gamma}\) give \(g_1(\gamma+i/2)y^2\). The second derivative term at order \(y^2\) uses only \(\beta^2\). These equalities follow directly by substituting \(D_y\mapsto D_y+\beta+(\gamma+2i)/y\) in (2).

Choose the corrections as follows:
\[
 \begin{split}
 (1-\Pi)v_1&=-A^{-1}(1-\Pi)K_1\phi,\\
 \Pi v_1&=-(\Pi K_1\Pi+ig)^{-1}\Pi\big(K_1(1-\Pi)v_1+M\phi\big),\\
 v_2&=-A^{-1}(1-\Pi)\big((K_1+ig)v_1+M\phi\big).                     \tag{5}
 \end{split}
\]
The inverses of \(A\) here act only off its eigenspace on finite sets of Hermite modes. The compressed inverse in the second line exists since \(g\ne0\) and \(\Pi K_1\Pi\) is self-adjoint. Formula (5) cancels successively the \(y^3,y^2\) rows, including the resonant part of the latter. The remaining terms in the bracketed amplitude have powers at most \(y\), so after multiplying by \(y^{-2+i\gamma}\) the residual is \(O(y^{-1})\) in every fixed transverse Schwartz seminorm. Each correction in (5) is itself a finite combination of Schwartz oscillator vectors.

Multiply (4) by a smooth cutoff equal to one for \(y\ge2\) and zero for \(y\le1\), and return by the half-density, chirp and metaplectic coordinates. Denote the resulting vector by \(u_{s,\lambda,\phi}\). It has leading amplitude \(2^{-1/2}x^{-5/4}\), with \(L^2\) expression \(H^w u_{s,\lambda,\phi}\). The cutoff commutators lie on a fixed compact longitudinal interval and have Schwartz transverse coefficients. The minimal operator \(S\) is the closure on finite physical Hermite vectors. Those vectors are a core for the Schwartz topology, so its adjoint is exactly the distributional maximal expression with both vector and action in \(L^2\). Hence every reference belongs to \(D(S^*)\).

## Green form and deficiency indices

Use the antilinear-first convention
\[
 {\cal B}(u,v)=\langle u,S^*v\rangle-\langle S^*u,v\rangle .
\]
For references with the same eikonal sign, use their common chirp and half-density. In the truncated Green formula in \(y\), the leading boundary term is \(-ig y^4\langle v_\phi(y),v_\psi(y)\rangle\), from \(\tfrac12\{g y^4,D_y\}_+\). Correction or lower terms decay by a power of \(y\), even after fixed transverse polynomial actions. The terms of order at least two in \(D_y\) have coefficients of size at most \(y^2\) and yield vanishing boundary products, since \(D_y^m v=O(y^{-2})\) in fixed transverse norms. The fixed leading vectors for a sign are chosen orthonormally over the eigenspaces and their finite compressions. Their orthogonality and the unit phase factors then give \(-ig\) times the diagonal identity.

For opposite eikonal signs on the same ray use the unchirped \(x\) coordinates. In transverse norm, derivatives of orders zero through three have leading slope factor \((s\sqrt{x})^m\) multiplying the leading phase-amplitude, with an absolute \(O(x^{-5/4+m/2-1/2})\) remainder in each fixed transverse norm. A monomial of weight \(w=2j+k\le6\) with longitudinal differential order \(k\ge1\) contributes to the boundary form at most \(O(x^{(w-6)/2})\). Indeed one derivative is omitted in the boundary expression, and both reference amplitudes have size \(x^{-5/4}\). The sole weight-six differential monomial is \(-a x^2\eta^2\). Its leading divided difference is \(-a(s+s')\), which is zero at opposite signs. All remaining terms vanish in the limit.

For different rays the Green form is zero by phase-space separation. The following cutoff argument supplies the operator meaning of this statement. In fixed physical quadratures let \(G_R=g_0(z/R)^w\) where \(g_0=1\) on a ball around zero and is smooth and compactly supported. Then \(G_R\) is smoothing for fixed \(R\) and tends strongly to \(1\). Using the distributional action and symmetry,
\[
       {\cal B}(u,v)=-\lim_{R\to\infty}\langle u,[H^w,G_R]v\rangle .
\]
The commutator symbol has support in a fixed rescaled annulus, as the polynomial Weyl commutator is finite. Its derivatives in the \(z/R\) coordinates have size \(O(R^2)\). The two reference vectors on any such annulus are localized to arbitrarily narrow conical neighborhoods of their distinct oriented rays, with errors \(O(R^{-N})\) in every fixed polynomial graph norm, for each \(N\). To check this localization in one ray's own chart, partition the longitudinal position into smooth dyadic shells. On a shell \(x\asymp L\), the transverse coefficients are uniformly Schwartz with amplitude \(O(L^{-5/4})\), and all derivatives of the scalar phase have size \(O(\sqrt L)\) at first order and \(O(L^{3/2-j})\) at higher order \(j\). Against a frequency with transverse coordinate or longitudinal momentum comparable to \(L\), the transverse Schwartz bounds or integration by parts in longitudinal position give arbitrary inverse powers of \(L\). More precisely in the local Weyl kernel \(x\asymp L\) and \(|\eta|\ge cL\), the phase derivative in the integration coordinate is at least \(cL/2\) for large \(L\), including \(S'\) and the logarithmic and linear-in-\(y\) phase derivatives. Repeated integration by parts then gains inverse powers, with the dyadic cutoff derivatives \(O(L^{-j})\). When a shell and the annulus have longitudinal radii separated by fixed large factors, use kernel integration by parts in momentum for separated output positions. If both longitudinal positions are much smaller than the annulus scale, its remaining annulus support has a large transverse coordinate or a large longitudinal momentum, and the preceding Schwartz or phase derivative estimate uses the annulus scale. These bounds prove the stated localization after summing the dyadic pieces and allow fixed polynomial factors by increasing the number of integrations. The same estimates in every other chart follow by linear metaplectic Weyl covariance.

Choose slightly enlarged disjoint conical cutoffs around the two rays on the annulus. After the dilation \(z/R\), the annular Weyl parameter is \(R^{-2}\). The product expansions between the disjoint cutoffs and the commutator vanish to any chosen finite order, leaving \(O(R^{-N})\) in operator norm for each \(N\), including the \(O(R^2)\) symbol factor. Equivalently the separated cutoff Weyl kernel integrations give the same rapid bound directly. The graph localization errors just established have vanishing pairing with the annular commutator. This proves the cross-ray Green orthogonality.

Each oriented ray therefore supplies infinitely many mutually independent charge-normalized references of each flux sign, with the two ray families orthogonal for the Green form. The von Neumann graph decomposition of \(D(S^*)/D(S)\) identifies this form with \(2i\) times the difference of the two deficiency inner products. A subspace where one sign is definite projects injectively into the deficiency space of that sign. Since the constructed spans have arbitrarily large dimension and the Hilbert space is separable, both deficiency indices are countably infinite. The construction supplies explicit definite subspaces suitable for boundary records at the exactly critical reading. Completeness of these frozen channels and the time-dependent crossing remain open.

## Replay

The replay reconstructs the actual physical cubic, quartic, free oscillator, and Wick-to-Weyl contractions from the pinned threshold recurrence using unit physical constants and coupling. From the rational root-box midpoint it builds both canonical charts and checks the sign of the Hessian and of the oriented cubic. It bounds the numerical stationary row discrepancies before substituting the exact zero rows guaranteed by the interval certificate. Its differential algebra expands (2) at both slopes and verifies the leading coefficients in (3), including the nonzero affine transverse row. The slopes are approximately \(\pm0.001540152792\) in those normalized charts. The largest affine coefficient is approximately \(0.0005824460168\). A separate finite Hermitian fixture with a repeated eigenvalue tests all three cancellations in (5) for both signs of the flux. The maximal-domain and Green-form assertions use the written proof.

Run with Python and mpmath, using the named source paths when the sibling experiments use local directory names.

```sh
python ch39-radiation-four-standing-frozen-channels.py \
  --threshold ../radiation-four-standing-threshold/ch39-radiation-four-standing-threshold.py \
  --root-seed ../radiation-four-standing-threshold/root-seed.json \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py
```
