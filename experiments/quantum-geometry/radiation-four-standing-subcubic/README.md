# Excluding bounded cubic-scale radii in four-standing radiation

Let \(A(t)\) be the actual four-standing precritical Weyl Hamiltonian in the positive analytic drift clock, \(h=c-t\), and \(\psi_h=U(c-h,t_0)f\). Suppose \(f\) is in the kernel of the forward weak endpoint and is orthogonal to both fixed-source moving-well families. With \(\mu_{\psi_h}\) the coherent-state measure for the fixed physical oscillator, for every fixed \(K>0\),
\[
                    \mu_{\psi_h}\{|z|\le K h^{-2/3}\}\longrightarrow0.            \tag{1}
\]
The probability also tends to zero outside any fixed neighborhood of the two positive-cubic oriented rays. The compact cubic-chart theorem treats bounded normal coordinates in those charts. To obtain (1) there is an additional range below the cubic radius where the scaled normals can grow. At a physical longitudinal radius \(R\) in this range their natural bound is \(|(\eta,U)|=O((hR)^{-1})\).

Use the actual critical nonnegative quartic \(p_c=-A_4(c)\), the oscillator weight \(W=1+\sum_{j=1}^4N_j\), and \(B_0=C_0-h^3A(t)\) with its lower bound \(B_0\ge1+d h^4W^2\). Use a fixed symplectic chart on each critical ray, oriented with \(x>0\). Its normal coordinates are \((\eta,U)\) and its leading quartic is \(-x^2(a\eta^2+B(U))\), with \(a>0\), \(B>0\). The chart uses the fixed shear removing the mixed \(x^2\eta U\) terms. Denote its longitudinal cubic coefficient by \(C\), which has either sign. [Logarithmic occupation exclusion](https://github.com/the-omega-institute/trureturing-experiments/pull/2683) · [Compact cubic-chart exclusion](https://github.com/the-omega-institute/trureturing-experiments/pull/2760) · [Cubic-scale energy](https://github.com/the-omega-institute/trureturing-experiments/pull/2784)

## Phase-space consequences of the energy window

Fix \(L\) large. The cubic-scale spectral estimate gives
\[
 \limsup_{h\downarrow0}\|\mathbf1_{(-\infty,-L)}(h^2 A(c-h))\psi_h\|
                    \le C L^{-1}\|f\|.
\]
Use physical \(z\) and isotropic \(Y=h^{1/3}z\), with Weyl parameter \(h^{2/3}\). Put \(H=h^2 A(c-h)\) for its symbol here and
\[
 G=1+h^2p_c(z)+h^2\langle z\rangle^3+h^3\langle z\rangle^4.
\]
The phase-space inequality
\[
 H\le -h^2p_c(z)-d' h^3|z|^4+h^2 A_3(c,z)
                   +C' h^3|z|^3+C'h^2\langle z\rangle^2
\]
comes from integrating the positive quartic drift and bounding lower polynomial terms. The following guards can be chosen to satisfy \(H\le-L-1-d''G\), with a uniform \(d''>0\) on each at fixed \(L,K\).

- Outside a fixed neighborhood of the four ray orientations, take \(|z|\ge c_*\sqrt{h^{-1}\log(1/h)}\) for a fixed \(c_*>0\). There \(p_c\gtrsim |z|^4\).
- In a sufficiently small fixed cone about a negative-cubic orientation, take \(|z|\ge D_Lh^{-2/3}\) with \(D_L\) large. The signed cubic now contributes a uniformly negative multiple of \(h^2|z|^3\).
- Inside a ray cone and \(|z|\le K_1h^{-2/3}\), take \(h x |(\eta,U)|\ge M_{L,K_1}\) with \(M_{L,K_1}\) large. Here \(p_c(z)\gtrsim x^2|(\eta,U)|^2\) and \(h^2|z|^3\) is bounded.

The smooth detector cutoffs can equal one on the indicated sets and be supported on slightly enlarged guards, using smaller \(c_*,D_L,M_{L,K_1}\) there and a larger upper radius \(K_1\) if necessary. Derivatives of radial and fixed angular factors are uniformly bounded in \(Y\). For the third guard one may use a cutoff of \(h^2p_c(z)\) above a fixed threshold, with fixed margins, enlarged \(K_1\) and slightly enlarged angular support where the same estimates hold. The first derivatives in \(Y\) of the quadratic factors \(h q_\nu(z)\), where \(p_c=\sum_\nu q_\nu^2\), are bounded by \(C h^{2/3}|z|\le C G^{1/3}\). Their second derivatives are \(O(h^{1/3})\). This proves uniform polynomial moderation, by Taylor expansion of the factors and interchange of the two points. It gives derivative bounds for \(H\) and \(G\) in \(S(G)\). On the transition of the third cutoff, the factors themselves are bounded and \(h^{2/3}|z|\le 2 K_1\), giving all the uniform detector bounds.

For clarity, use the reciprocal-symbol argument in the earlier residual-energy estimate at the new width. For each eigenvalue \(E\ge -L\), the enlarged guards give \(|H-E|\ge d_L(G+|E|)\). Divide a detector by \(H-E\) on its support, extend by zero and recursively correct its right Weyl product. All coefficients are supported in the guard and their seminorms are bounded in the reciprocal weight. The product estimate gives bounded remainder \(O((h^{2/3})^N)\) at arbitrary fixed order \(N\). Application to an eigenvector is valid by strict oscillator graph density. The allowed eigenvalues are discrete, with multiplicities of total order \(O_L(h^{-8})\), since the equivalent window \(B_0\le C_0+Lh\) has this count from \(B_0\ge1+d h^4W^2\). Summing by Cauchy–Schwarz proves norm \(o(1)\) for the detector on that window. Comparison of the squared Weyl detector with the anti-Wick detector square costs \(O(h^{2/3})\) in norm by the fixed scaled Gaussian variance and the bounded second derivatives. Thus each detector region has limiting upper probability \(O(L^{-2})\|f\|^2\). [Reciprocal-symbol method](https://github.com/the-omega-institute/trureturing-experiments/pull/2762)

The inner position region \(|z|\le 2c_*\sqrt{h^{-1}\log(1/h)}\) has probability \(o(1)\) for \(c_*\) small enough. Indeed its anti-Wick radial indicator is diagonal in the oscillator basis. In the \(n\)th total occupation block the squared radius divided by two has the gamma law with shape \(n+4\) and unit scale. Take the radius so that its squared radius divided by two is below one half of the logarithmic occupation cutoff in #2683. On the subspace above that cutoff the gamma lower-tail bound is exponentially small in the cutoff, and the kernel-state norm in the subspace below it vanishes by the projection estimate.

## Propagation on subcubic shells

Fix the bound \(M\) on \(|h x(\eta,U)|\) on the allowed phase-space sector. For each dyadic shell \(R\le x\le2R\) use fixed-reference variables
\[
 X=x/R,\qquad P=hR\eta,\qquad Q=hR U,\qquad
 t(\tau)=c-h+h\tau,\qquad 0\le\tau\le1 .
\]
The longitudinal Weyl parameter is \(h\), the transverse Weyl parameter is \((hR)^2\), and the generator in \(ih\partial_\tau\) is \(H_R=h^2 A(t(\tau),z)\). All three scalings are held fixed during this interval. Use
\[
 \theta=h^2R^3,\qquad \varepsilon_R=(hR^2)^{-1}+hR,\qquad
 H_R^{(0)}=-X^2(aP^2+B(Q))+C\theta X^3 .
\]
On any fixed compact guard in \(X>0,P,Q\),
\[
                   H_R-H_R^{(0)}=O_{C^k}(\varepsilon_R)                          \tag{2}
\]
uniformly for \(\theta\) bounded and \(hR^2\ge1\), including a first \(\tau\)-derivative. Indeed the critical quartic rows with three and four normal letters carry respectively \((hR^2)^{-1}\) and \((hR^2)^{-2}\). The opening quartic is \(O((hR)\theta)\) on the guard, its first normal row costs \(O((hR)^2)\), and subsequent rows are smaller. The longitudinal cubic is retained and its first normal row costs \(O(hR)\). Remaining cubic rows and lower-degree rows are bounded by the same errors. For example the largest quadratic row is \(h^2R^2\). Each monomial has fixed degree and the estimates also apply after differentiation in the displayed coordinates.

Use the exact readout
\[
                J_R=\frac{C\theta X^3-H_R}{X^2}-aP^2 .
\]
It is \(B(Q)+O_{C^k}(\varepsilon_R)\) on the guard. The transverse bracket \(\{J_R,H_R\}_Q\) vanishes identically, since all other terms in the readout are independent of \(Q\). This cancellation removes the large transverse coefficient \(hR^2\) from the material derivative of a function of \(X,P,J_R\). The slow physical material derivatives satisfy
\[
 D_\tau X=-2aX^2P+O(\varepsilon_R),\qquad
 D_\tau P=2X(aP^2+J_R)-3C\theta X^2+O(\varepsilon_R),\qquad
 D_\tau J_R=O(\varepsilon_R).                                          \tag{3}
\]
The first two follow by (2) and substituting \(J_R\) for \(B(Q)\). The last uses \(\partial_\tau J_R=O(\varepsilon_R)\), the zero transverse bracket and the \(O(\varepsilon_R)\) longitudinal derivatives of \(J_R\). These estimates hold with all fixed \(X,P,Q\) derivatives on the guard.

Choose a compact nonnegative launch cutoff \(b_0(X,P,j)\) equal to one on \(1\le X\le2,\ |P|\le M,\ 0\le j\le \max_{|Q|\le M} B(Q)\), with a fixed larger plateau. Transport it under the autonomous flow in \(X,P\) of \(-X^2(aP^2+j)+C\theta X^3\), with \(j\) fixed. The transport supports stay uniformly in a fixed compact interior of \(X>0\) during \(0\le\tau\le1\), if the launch support admits only a small negative \(j\) and \(0\le\theta\le\theta_M\) for a sufficiently small fixed \(\theta_M>0\). For \(\theta=0\) and \(j\ge0\), conservation of the negative Hamiltonian bounds \(|XP|\) and \(|d\log X/d\tau|\), and hence bounds \(X,P\) above and \(X\) away from zero throughout the interval. Continuous dependence of the smooth vector field on compact guards gives the asserted extension in \(j,\theta\), including uniform derivative bounds of the transported cutoff \(b_\tau\). A fixed compact extension of the vector field yields the same transport along these supports.

Choose a compact transverse cutoff with plateau containing \(|Q|\le M\). Put its transition where \(B(Q)\) exceeds the entire transported \(j\)-interval by a fixed margin. On its transition, (2) makes \(b_\tau(X,P,J_R)\) vanish wherever the latter's longitudinal support can meet the transverse cutoff. The product
\[
                   d_\tau(X,P,Q)= b_\tau(X,P,J_R)\chi(Q)
\]
has compact support in a fixed guard, is nonnegative, and equals one on the required shell at \(\tau=0\) for sufficiently small \(\varepsilon_R\). Equation (3) and transport give \(D_\tau d_\tau=O_{C^k}(\varepsilon_R)\). The transverse transition contributes zero. The definition uses only the component of the exact \(J_R\)-level set inside the chosen transverse cutoff, irrespective of any other component farther out.

At each fixed \(h,R\) these symbols are smoothing. The Heisenberg derivative of \(d_\tau^w\) for the actual strict evolution equals \((D_\tau d_\tau)^w\) plus the third-order Weyl term divided by \(h\), since \(H_R\) is a polynomial of degree at most four. Uniform derivative bounds on the guard and fixed-parameter Weyl boundedness give
\[
 \left\|\partial_\tau d_\tau^w + \frac{i}{h}[H_R^w,d_\tau^w]\right\|
                \le C_M\left((hR^2)^{-1}+hR+\frac{(hR)^6}{h}\right).
\]
Here \(hR^2\ge1\), so \((hR)^2\) is the larger of the two Weyl parameters. The bounded derivative identity holds first on the strict oscillator graph and then on all inputs by density. As \(\tau\uparrow1\) the actual trajectory converges weakly to zero on the endpoint kernel at this fixed reference reading. The terminal cutoff is compact and \(d_\tau^w\) converges to it in norm, so the cutoff expectation tends to zero there.

Finally the fixed physical Gaussian, rescaled in \(X,P,Q\) after the fixed linear chart, has centered covariance bounded by \(C(R^{-2}+(hR)^2)\). Comparing \(d_0^w\) to its positive anti-Wick operator therefore costs \(O(R^{-2}+(hR)^2)\) in norm. The expectation argument proves
\[
 \mu_{\psi_h}\{R\le x\le2R,\ |hR\eta|,\ |hR U|\le M\}
 \le C_M \big((hR^2)^{-1}+hR+h^5R^6+R^{-2}+(hR)^2\big)\|f\|^2.          \tag{4}
\]
This estimate uses only the weak kernel condition.

## Joining the scales

For fixed \(L,K\), first discard the three energy detector tails within their stated regions, taking \(K_1\) large enough to cover the fixed chart comparisons. Outside the inner radius and these tails, the phase point is in a ray chart with \(x\gtrsim\sqrt{h^{-1}\log(1/h)}\), \(|h x(\eta,U)|\le M_{L,K_1}\) and \(x\lesssim K_1 h^{-2/3}\). Choose \(0<\delta_M<\theta_M^{1/3}/2\). Sum (4) over the dyadic shells covering the interval from a small fixed multiple of \(\sqrt{h^{-1}\log(1/h)}\) to \(\delta_M h^{-2/3}\). The inverse powers are geometrically summable and dominated by \(O(1/\log(1/h))\). The positive powers are dominated by the upper endpoint, where \(hR=O(h^{1/3})\) and \(h^5R^6=O(h)\). Thus the full shell bound tends to zero. All constants are fixed before taking the small-\(h\) limit. In the remaining interval \(\delta_M h^{-2/3}\le x\le K_1 h^{-2/3}\), the cubic variables
\[
          h^{2/3}x,\qquad h^{1/3}\eta,\qquad h^{1/3}U
\]
lie in a fixed compact set, since the product \(h x(\eta,U)\) is bounded. The compact cubic-chart theorem excludes its probability on the residual trajectory. The four cone estimates and the inner region now give an upper bound \(O(L^{-2})\|f\|^2\) for the limit superior in (1). Let \(L\) increase without bound.

For orientation, use the off-angle detector above already beyond the inner radius, (1) for the negative orientation radii up to \(D_L h^{-2/3}\), and the negative-cubic detector at all larger radii. Sending \(L\) to infinity proves the stated concentration near the two positive orientations. Remaining residual probability would have to occur above every fixed cubic-scale radius on those orientations. The bound concerns the polynomial model and the precritical kernel.

## Replay

The standard-library replay pins the logarithmic localization, compact cubic exclusion and cubic energy manuscripts. It checks the normalized monomial powers, exact action readout with a coupled normal perturbation, and dyadic bounds. The shell propagation and spectral argument are in the written proof.

~~~sh
python ch39-radiation-four-standing-subcubic.py
~~~
