# The first unmatched material correction gives sharp \(R^{11}\) growth

Two distinct time profiles can match the leading material Gram of their combined curvature–strain Wick probes. When their first inverse-wave-number corrections differ after the same proportional calibration in one nonvertical direction, the common radial variance has sharp order \(R^{11}\). Correlations with radiation and between spatial modes cannot remove this lower bound in centered regular quasifree states. [Research issue #1964](https://github.com/the-omega-institute/trureturing-experiments/issues/1964) · [Leading-moment matching](https://github.com/the-omega-institute/trureturing-experiments/pull/1963)

## The first correction comes from the shift

Use the marked LRS linear model and its full horizontal-curl sector on the three-torus. Let \(h_1,h_2\) be nonzero smooth nonnegative time profiles uniform in space. For \(K=|k|\), \(\lambda=|k_h|\), write \(\beta=|\widehat k_h|\) and \(R_{\widehat k}=r/K^2=I_h\beta^2+I_z\widehat k_z^2\). Use the canonical real data \((Q,p,X,Y)\) at \(t_0\), with \(X,Y\) balanced to give radiative curvature amplitude of order \(K^{1/2}\), and write
\[
 \theta(t)=\int_{t_0}^t f^{-1},\qquad
 \chi_{\widehat k}(t)=\int_{t_0}^t \frac{1}{\kappa R_{\widehat k}} .
\]
The forced curvature profile for unit \(p\) is \(O(K^{-2})\). In \(q'\) it is multiplied by a coefficient \(O(K^{-2})\). The explicit shift term in \(q'\) is \(p/(\kappa r)\). Thus the material profile is
\[
 q_{\mathrm{mat}}(t)=Q+\bigl(\theta(t)+K^{-2}\chi_{\widehat k}(t)+O(K^{-4})\bigr)p.
\]
The strain amplitude is \(\lambda r q\), while the material contribution to \(F_3\) is \(O(1)|p|\). In the combined mode matrix divided by \(K^6\), the material block is
\[
 \beta^2 \left(N_j+K^{-2}C_j\right)+O(K^{-4}),\quad
 N_j=\int h_jR_{\widehat k}^2
       \begin{pmatrix}1&\theta\\\theta&\theta^2\end{pmatrix},\quad
 C_j=\int h_jR_{\widehat k}^2\chi_{\widehat k}
       \begin{pmatrix}0&1\\1&2\theta\end{pmatrix}.
\]
The normalized mixed blocks are \(O(K^{-5/2})\) from the radiative displacement and the material curvature estimates. The normalized radiation block is \(K^{-1}\) times a uniformly positive matrix on closed cones with \(\beta\) bounded away from zero. The leading scalar radiative block comes from integrating the squared amplitude and averaging the homogeneous phase. The strain's pure radiation part is smaller.

Assume the leading matrices are proportional at every nonvertical direction, say \(N_2=a(\widehat k)N_1\) with \(a>0\). Suppose \(C_2/a-C_1\) is not proportional to \(N_1\) at one such direction. All these matrices are continuous in direction, so the difference stays uniformly separated from proportionality on a smaller closed solid cone. Since the upper left entry of each \(C_j\) is zero, proportionality of this difference to \(N_1\) would require equality \(C_2=a C_1\).

For example, suppose the continuous function \(R_{\widehat k}^2\chi_{\widehat k}\) for some nonvertical direction is outside the linear span of the nine leading moment functions on an open time interval. There exists a smooth compactly supported perturbation \(g\) in that interval with all leading moments zero and \(\int g R_{\widehat k}^2\chi_{\widehat k}\ne0\). Otherwise the latter functional would factor through the nine leading moment functionals and hence be their linear combination on smooth compactly supported tests. A common baseline positive on the support of \(g\) gives two nonnegative profiles \(h_0\pm\epsilon g\) for sufficiently small \(\epsilon>0\). Their leading matrices agree, and their \(C_{12}\) entries differ. This is a sufficient test on the background functions and time profiles.

## The softer radiation pair does not remove the first correction

Write \(G_j\) for the raw positive combined mode matrix and \(\widehat G_j=K^{-6}G_j\). The real Hamilton matrix \(J\widehat G_j\) has a material two-plane with frequency comparable to one and a radiation two-plane with frequency comparable to \(K^{-1}\). For the block diagonal matrix obtained by setting the mixed entries to zero, these planes are the coordinate planes. On a fixed circle in the complex plane separating the small frequencies from the large ones, the resolvents of the block diagonal Hamilton matrix are uniformly bounded. Each block is similar, with bounded conditioning, to its corresponding frequency times the standard skew matrix. The resolvent identity and a contour projection show that the two real invariant planes of the full Hamilton matrix are graphs over the original planes with slopes \(O(K^{-5/2})\). The planes are symplectically orthogonal. This follows from the Hamilton property of \(J\widehat G_j\), since no eigenvalue of the large block sums to zero with an eigenvalue of the small block.

For a graph over a real plane with slope \(T\), its symplectic form is \((1+\det T)J_2\) in its graph coordinates. Normalize each graph basis by \((1+\det T)^{-1/2}\). The resulting symplectic map has off-diagonal entries \(O(K^{-5/2})\) and diagonal change \(O(K^{-5})\). It diagonalizes the two blocks of each \(\widehat G_j\) because the planes are invariant under \(J\widehat G_j\) and symplectically orthogonal. The material quadratic matrix in this basis differs from the original material block by \(O(K^{-5})\). The radiation block remains comparable to \(K^{-1}\) times the identity.

For a positive real two-by-two matrix \(M\) the ground covariance is \(\mathcal S(M)=\sqrt{\det M}\,M^{-1}/2\). Its derivative in a symmetric perturbation \(C\) vanishes precisely when \(C\) is proportional to \(M\). The formula follows by differentiating the determinant and inverse. Consequently the two material ground covariances in the nearly unmixed block bases differ by at least \(cK^{-2}\) on the cone. This uses the stated subleading difference and the \(O(K^{-5})\) graph correction. The finite positive matrices that normalize each one-pair block to its oscillator form have bounded conditioning because their shapes stay in compact positive sets.

In oscillator coordinates, physical one-pair covariance \(\Sigma\) has \(\operatorname{tr}\Sigma\ge1\). Its Wick variance for a quadratic with oscillator coefficient \(\nu\) is \(\nu^2(2\operatorname{tr}\Sigma^2-1)\), bounded below by \(2\nu^2\|\Sigma-I/2\|_{\mathrm{HS}}^2\). The cross term between the two block variances is nonnegative, since the block observables commute and have positive matrices. In the raw \(G_j\), the weights \(\nu\) are of order \(K^6\) for material and \(K^5\) for radiation. If the joint raw variance were \(o(K^8)\) on a sequence, the material marginal would be within \(o(K^{-2})\) of the ground for each \(j\), and the radiation marginal within \(o(K^{-1})\). It follows that the full covariance is uniformly bounded, including its cross terms by positivity. Returning from the graph bases to the original coordinates changes the material marginal by \(O(K^{-5/2})\). One material marginal cannot be \(o(K^{-2})\) from the two separated grounds. This gives a uniform per-phase lower bound \(cK^8\) at high modes on the cone.

## Sharp radial order

Cross covariances between different canonical mode blocks of either positive quadratic are nonnegative in a centered quasifree state. A common radial cutoff through \(R\) retains order \(R^3\) high real phases on the fixed solid cone, so the lower bound is of order \(R^{11}\), even allowing cutoff-dependent states. The common state obtained from leading Gram matching gives the same upper power. If the calibrated first corrections also agree in every available direction, this proof leaves the remaining cutoff order open.

## Replay

The standard-library control cancels the leading moments using rational translates and exhibits one nonzero first correction in a coefficient fixture. It also checks an exact common covariance cost in a matched one-pair family with subleading off-diagonal mismatch. The continuum lower bound uses the invariant-plane estimate above.

~~~sh
python3 -B ch39-3d-window-subleading.py
~~~
