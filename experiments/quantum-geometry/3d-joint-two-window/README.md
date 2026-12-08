# Two time windows of the combined curvature–strain Wick observable

On the marked LRS background, two nonzero smooth nonnegative time tests with strictly ordered supports give incompatible combined Wick observables. Both tests are spatially uniform. Under a common radial cutoff \(R\), the sum of their two variances is bounded below by a positive constant times \(R^{15}\) in every centered regular quasifree state. The bound permits arbitrary covariance between mode pairs and even a state chosen separately at each cutoff. A regular product covariance attains the same order of growth. [Research issue #1960](https://github.com/the-omega-institute/trureturing-experiments/issues/1960) · [Single combined observable](https://github.com/the-omega-institute/trureturing-experiments/pull/1959)

## The material limit of the two positive forms

Let \(h_1,h_2\) be the two time tests, with the support of \(h_1\) strictly earlier than that of \(h_2\) in a common smooth positive-density slab. For each real phase of a conjugate Fourier pair use the canonical material data \(m=(Q,p)\) and balanced canonical radiation data \(\xi=(X,Y)\). Write \(K=|k|\), \(\lambda=|k_h|>0\), \(r=I_h\lambda^2+I_zk_z^2\), and \(\theta(t)=\int_{t_0}^t f^{-1}\) with \(f>0\). Use the fixed conventions of the horizontal-curl sector. The two spatially integrated quadratic forms have positive matrices \(G_{j,k}\) and amplitudes
\[
 F_3=-\lambda^2F,\qquad A_3=\lambda r q,\qquad
 q=Q+(\theta+O(K^{-2}))p+O(K^{-5/2})|\xi| .
\]
The curvature has a \(p\)-driven component of size \(O(K^{-2})|p|\). Its homogeneous part has leading amplitude \(K^{1/2}a(t,\widehat k)\) times cosine and sine of the same rapidly varying phase, with relative error \(O(K^{-2})\). The positive smooth function \(a\) is bounded above and below on the slab, uniformly in direction. [Mode estimates and canonical normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/1959)

Fix a closed solid cone with \(\lambda/K\) bounded below. Let \(L_K=\operatorname{diag}(I_2,K^{-1/2}I_2)\), and write
\[
 K^{-6}G_{j,k}=L_K^\top H_{j,k} L_K .
\]
The bounds for the combined readout imply \(cI\preceq H_{j,k}\preceq CI\), with constants independent of wave number in the cone. Along any subsequence of directions converging to \(\widehat k\), the matrices \(H_{j,k}\) converge to
\[
 \operatorname{diag}\bigl(M_j(\widehat k),\rho_j(\widehat k) I_2\bigr),\qquad
 M_j(\widehat k)=
 \int h_j(t)|\widehat k_h|^2(r/K^2)^2
       \begin{pmatrix}1&\theta(t)\\\theta(t)&\theta(t)^2\end{pmatrix}dt .
\]
Here \(r/K^2=I_h|\widehat k_h|^2+I_z\widehat k_z^2\) in the limiting direction. The scalar \(\rho_j>0\) is the limiting normalized radiative Gram weight. The radiation part of the curvature gives this scalar by averaging cosine squared and sine squared, and its mixed pairing averages to zero by time integration by parts. The strain's radiative coefficient and the curvature's material coefficient vanish at the required powers after the rescaling, so the off-diagonal blocks tend to zero. The radiation contribution to the strain and the material contribution to the curvature also vanish in their normalized diagonal blocks.

Each \(M_j\) is positive definite because \(\theta\) strictly increases. Their normalized first moments \(M_{j,12}/M_{j,11}\) are strictly ordered, since the weights are positive and their time supports are strictly ordered. Thus \(M_1,M_2\) are never proportional. These conclusions hold uniformly on the closed cone.

## A uniform lower bound from incompatible one-pair vacua

For real symmetric covariance \(\Sigma\), commutator matrix \(J\) and positive readout \(G\), the centered Wick variance is
\[
 \mathcal V(G,\Sigma,J)=2\operatorname{tr}(G\Sigma G\Sigma)
                         +\tfrac12\operatorname{tr}(GJGJ).
\]
In the variables \(L_K(m,\xi)\) let \(\Sigma_K=L_K\Sigma L_K^\top\) and \(J_K=\operatorname{diag}(J_2,K^{-1}J_2)\), with the standard real one-pair commutator \(J_2\). The variance divided by \(K^{12}\) is \(\mathcal V(H_{j,k},\Sigma_K,J_K)\). The physical covariance condition is \(\Sigma_K+iJ_K/2\succeq0\).

Suppose the sum of the normalized variances has no positive uniform lower bound at high wave number. Along a sequence with sum tending to zero, each normalized variance tends to zero by its nonnegativity. The trace correction involving \(J_K\) is uniformly bounded. Positivity \(H_{j,k}\succeq cI\) then bounds \(\operatorname{tr}(\Sigma_K^2)\) by the positive classical trace term. Passing to a subsequence gives a limiting direction and a limiting physical covariance with commutator \(\operatorname{diag}(J_2,0)\). Each limiting variance decomposes into the one-pair material Wick variance, the nonnegative classical radiation term, and a nonnegative cross-covariance trace. The latter two follow from the positive classical trace formula for block diagonal \(H_j\). The material Wick variance is also nonnegative by the uncertainty condition. Thus each one-pair material variance has to vanish at the same material covariance \(\Sigma_m\).

For a single positive \(2\times2\) matrix \(M\), write \(T=M^{1/2}\Sigma_mM^{1/2}\). The material variance is \(2\operatorname{tr}(T^2)-\det M\), and \(\det\Sigma_m\ge1/4\). Equality of the variance to zero requires \(T\) to be scalar with \(\det\Sigma_m=1/4\), since \(\operatorname{tr}(T^2)\ge2\det T\). The only such covariance is \(\sqrt{\det M}\,M^{-1}/2\). The two nonproportional matrices \(M_1,M_2\) would require distinct covariances. This contradiction gives the uniform lower bound \(c K^{12}\) for the sum of variances of the two combined real-phase readouts.

## Three-dimensional cutoff order

For each test, the spatially uniform square is a sum over separate canonical blocks. Distinct blocks commute, and their centered quadratic cross covariance is \(2\|G_{j,k}^{1/2}\Sigma_{kl}G_{j,l}^{1/2}\|_{\mathrm{HS}}^2\ge0\), even in a correlated state. The common radial cutoff retains order \(R^3\) real wave phases in a fixed dyadic portion of the cone. Summing their \(|k|^{12}\) lower bound gives the claimed \(R^{15}\) variance lower bound. The calculations allow any physical centered quasifree covariance at each cutoff.

For the upper bound choose the independent reference Gaussian with uniformly bounded covariance in the canonical coordinates \(Q,p,X,Y\). Each integrated form has norm \(O(K^6)\) uniformly in direction, by the separate component bounds. The variance is therefore \(O(K^{12})\) for each mode, and intermode covariances vanish in this reference state. Summing the bound proves an \(O(R^{15})\) upper bound. The sharp power concerns a pair of temporally ordered homogeneous spatial tests of the combined linear-model quadratic. It does not require a sign assumption on shear.

## Replay

The rational replay checks two ordered material moment Grams, their different zero-variance covariances, and an exact positive joint cost. It also checks the matching cutoff power on integer shells. The continuum proof uses the high-mode limits of the smooth time-window tests.

~~~sh
python3 -B ch39-3d-joint-two-window.py
~~~
