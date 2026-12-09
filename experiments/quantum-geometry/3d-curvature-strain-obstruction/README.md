# A common-state obstruction for curvature and material strain Wick probes

On the marked LRS background, the two spacetime Wick probes of \(F_3^2\) and \(A_3^2\) cannot both converge on the state's cyclic GNS vector under Fourier cutoffs in any one centered regular quasifree state of the linear theory. Use the same nonzero nonnegative smooth time test, constant in space and supported where the shear is bounded away from zero. The obstruction holds with arbitrary quasifree correlations between the conserved material momenta, the metric radiation and other Fourier modes. [Research issue #1954](https://github.com/the-omega-institute/trureturing-experiments/issues/1954) · [Three-dimensional local readouts](https://github.com/the-omega-institute/trureturing-experiments/pull/1949) · [Material source and wave Gram bound](https://github.com/the-omega-institute/trureturing-experiments/pull/1953)

## Mode quadratics and their covariances

Use the linear marked odd channel on the three-torus. Let \(K=|k|\), and restrict the estimates to a fixed solid cone with \(|k_h|/K\) and \(|k_z|/K\) bounded away from zero. Each cutoff retains complete canonical blocks, with wave and material variables kept at the same wave index. The cutoffs exhaust the chosen cone. A spatially uniform test makes each integrated square a sum of positive quadratic forms on the separate real mode phases. The strain's horizontal Fourier derivative can interchange the real sine and cosine phases. Squaring and integrating adds exactly their two squares. Fix a single real phase of a wave pair for the following variance estimates.

Let \(\Sigma\) be the real symmetric covariance and \(J\) the commutator matrix in finite real coordinates \(R\), with \([R_i,R_j]=iJ_{ij}\). For the positive symmetric matrix \(G\) of a block readout, Wick's rule gives the variance of the centered symmetric quadratic,
\[
 \mathcal V(G,\Sigma,J)
 =2\operatorname{tr}(G\Sigma G\Sigma)+\tfrac12\operatorname{tr}(GJ GJ).
\]
The centering may depend on the state or on a separate fixed subtraction convention. The variance is unchanged. For disjoint canonical blocks \(i,j\) the cross commutators vanish. Their covariance of two centered quadratics with positive matrices is
\[
 2\operatorname{tr}(G_i\Sigma_{ij}G_j\Sigma_{ji})
   =2\|G_i^{1/2}\Sigma_{ij}G_j^{1/2}\|_{\mathrm{HS}}^2\ge0 .
\]
Thus state correlations across blocks cannot decrease the lower sum of the individual variances. This applies to the two real phases of each conjugate pair, as well as to different pairs.

## Curvature variance forces small momentum variance

Fix the mode with radiation coordinates \(X,Y\) and material coordinates \(Q,p\) at \(t_0\), each with canonical commutator of magnitude one. The local metric curl \(F_3(t)\) depends on \(p,X,Y\), so \(p\) is central in its finite-dimensional readout algebra. Its time-integrated matrix \(G_F\) is positive. Denote the momentum variance by \(v>0\), its cross covariance with the radiation by the vector \(c\), and write \(z=(1,c/v)\). The Schur complement gives
\[
 \Sigma=\Sigma_0+vzz^\top,\qquad \Sigma_0+iJ/2\succeq0 .
\]
Indeed the first row of the commutator matrix on \((p,X,Y)\) is zero. The matrix \(\Sigma_0\) is the covariance with the central momentum fixed at zero and with the radiation covariance adjusted by \(cc^\top/v\). In the Wick variance the part with \(\Sigma_0,J\) is nonnegative, while the cross trace between the two positive covariance terms is nonnegative. Hence
\[
 \mathcal V(G_F,\Sigma,J)\ge 2v^2(z^\top G_Fz)^2 .
\]
The response along \(z\) has unit material momentum with an arbitrary homogeneous addition. A matched slowly varying particular solution has curvature of uniformly positive \(L^2(h\,dt)\) norm on the chosen cone. Its overlap with either normalized radiative homogeneous mode is \(O(K^{-1})\); the two radiative modes have a uniformly positive Gram matrix. This is the weighted wave-distance estimate with the specified nonnegative \(h\). It yields \(z^\top G_Fz\ge c_0>0\), uniformly at high modes. Convergence of the centered curvature cutoff on the quasifree state vector therefore requires the sum of \(v_k^2\) to be finite on this cone. This conclusion uses neither an independent radiation preparation nor independence of distinct momenta. [Uniform material response bound](https://github.com/the-omega-institute/trureturing-experiments/pull/1953)

## Strain variance at small momentum variance

The transverse marked gauge gives \(A_3=ik_n r q\), where \(r=I_h|k_h|^2+I_z k_z^2\) and \(q(t_0)=Q\). The signed \(k_n\) is the horizontal wave number in the fixed conjugate-pair frame. The displacement law is
\[
 q'=\left(\frac{1}{f}+\frac{1}{\kappa r}\right)p+\eta_F F,\qquad
 \eta_F=-2\sigma I_h I_z k_n k_z/r^2,\quad f=D_0\mathfrak hY>0 .
\]
The curvature forced profile with zero initial value and velocity is \(O(K^{-2})\). Hence the coefficient of \(p\) in \(q(t)\) is \(\theta(t)+O(K^{-2})\) with \(\theta(t)=\int_{t_0}^t f^{-1}\), and the coefficient of \(Q\) is one. In normalized radiative canonical coordinates the two homogeneous profiles of \(F\) are \(K^{1/2} a(t,\widehat k)\) times cosine and sine of the positive phase, up to a uniform \(O(K^{-3/2})\) error. Any fixed normalization factor of the real basis can be absorbed in \(a>0\). The phase derivative \(W_3\) is comparable to \(K\). With
\[
 g(t,k)=K^3\eta_F(t,k)a(t,\widehat k)/W_3(t,k),
\]
integration from \(t_0\) to \(t\) gives the two scaled displacement coefficients
\[
 K^{5/2}q_X = g(t,k)\sin\varphi(t,k)+O(K^{-1}),\qquad
 K^{5/2}q_Y=-g(t,k)\cos\varphi(t,k)+g(t_0,k)+O(K^{-1}).
\]
An overall real sign in either profile amounts to the choice of canonical phase. The bounds follow by one boundary integration and a second integration by parts to estimate the remainder. The smooth \(g\) is uniformly bounded with its time derivatives, and its absolute value is bounded below on the time support and cone.

Use the Gram matrix in \(L^2(h\,dt)\) of \(1,\theta+O(K^{-2}),K^{5/2}q_X,K^{5/2}q_Y\). First subtract the bounded constant \(g(t_0,k)\) times the first function from the fourth. Then the mixed pairings between slow and oscillating profiles and between cosine and sine are \(O(K^{-1})\). The slow \(2\times2\) Gram matrix of \(1,\theta\) is positive definite because \(\theta\) is strictly increasing on the open set where \(h>0\). The oscillating Gram matrix has leading diagonal \(\frac12\int h g^2\) uniformly bounded below. The bounded change of basis preserves a uniform positive lower bound after undoing it. Since \(|k_n|r\asymp K^3\) on the cone, the time-integrated strain matrix satisfies \(G_A\succeq c_1K^6 e_Qe_Q^\top\). Its norm has the upper bound \(C_1 K^6\) in the canonical \(Q,p,X,Y\) coordinates since all four components of \(q\)'s row are uniformly bounded. [Oblique strain and vorticity data](https://github.com/the-omega-institute/trureturing-experiments/pull/1935)

Apply the trace estimate on the positive matrix \(G_A^{1/2}\Sigma G_A^{1/2}\), using its dimension four and the bound on \(\operatorname{tr}(G_A J G_A J)\). This gives per real block
\[
 \mathcal V(G_A,\Sigma,J)\ge c_2 K^{12}\operatorname{Var}(Q)^2-C_2 K^{12}
\]
for positive constants independent of the mode and the state. The canonical uncertainty bound \(\operatorname{Var}(Q)v\ge1/4\) then shows that whenever \(v_k\) tends to zero on the cone, each high-mode strain variance eventually exceeds a constant times \(K^{12}\). The total variance cannot remain bounded, by the nonnegative cross-block covariances. The curvature cutoff would force \(v_k\to0\), so the two centered cutoff sequences cannot both converge on the same state vector.

For a common radial cutoff through \(R\), the sum of the two variances has a state-independent lower bound of order \(R^3\). Fix a positive momentum variance threshold small enough that the strain bound exceeds a constant times \(K^{12}\) below that threshold. Above it the curvature variance exceeds a fixed positive constant. Every sufficiently high complete block in the cone contributes at least this fixed order, and the number of such blocks grows as \(R^3\). This lower bound even allows a different centered quasifree covariance at each cutoff.

This obstruction involves two separate smeared Wick squares in the stated linear model. Each condition follows from the same finite time window and the same angular set of modes. The proof is independent of additive Wick subtractions. More general observable choices and the nonlinear quantum dynamics remain open.

## Replay

The script evaluates exact rational covariance matrices of canonically correlated mode pairs. It checks the curvature Schur estimate, the strain trace and uncertainty bound, and the sign of covariance between commuting blocks. The continuum lower bounds use the weighted mode Gram estimates above.

~~~sh
python3 -B ch39-3d-curvature-strain-obstruction.py
~~~
