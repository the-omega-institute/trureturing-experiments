# Identifying a shared marker record through mixed detector responses

Use the eight uniform paths, real marker overlap \(1/2\), and two independent Walsh contrasts \(A,B\). A fixed finite marker POVM produces one record \(R\). Define \(m(R)=(\mathbb E[A\mid R],\mathbb E[B\mid R])^T\) and \(C=\mathbb E[m(R)m(R)^T]\). Both posterior means have zero unconditional mean, so \(C\) is their between-record covariance. All complete marker measurements induce the same unread path channel in this model. [Marker model and sharp trace bound](pinching-stress-variance.md)

## One scalar response

Suppose the independently calibrated response, in units of its gain, has conditional mean \(k^T m(R)\) for a real unit vector \(k\) in the two-contrast space. Its between-record variance is \(k^TCk\). The centered contrast \(k_1 A+k_2 B\) has prior variance one. Its symmetric logarithmic derivative has a spectral measurement attaining \(k^TCk=3/5\). Erasing the record gives zero. Retaining the setting label when randomizing between these two measurements fills \([0,3/5]\).

Thus every single direction can reproduce the variance it would have under the reference covariance \((3/5)I\), provided the marker measurement may be chosen for that direction. The reference represents two separately optimized estimates with zero cross covariance, for example on independent marker preparations. A common instrument attains the entire scalar interval along its chosen direction without changing the unread path channel. The squared-error construction is the finite-contrast instance of the Bayesian spectral-measurement argument. [Bayesian multiparameter estimation and sensor readouts](https://doi.org/10.1103/PRXQuantum.4.020333)

## Equality at the maximal shared trace

The common-readout bound is \(\operatorname{tr} C\le7/6\), with equality only at
\[
C=(7/12)I.
\]
To prove uniqueness, refine each effect by the two invariant four-mode blocks and to rank one as in the trace proof. For a coarse record \(R\) and its refinement \(R'\), the difference \(C_{R'}-C_R\) equals the average conditional covariance of the refined posterior means given \(R\). It is positive semidefinite. If both traces coincide, the difference vanishes.

In the block containing the constant mode, let \((u,y,z,v)\) be the moduli of the normalized posterior vector in the order \(1,A,B,AB\). Let \(S=y^2+z^2\). Equality in the score majorant \((16v^2+40S)/9\) forces either \(v=S=0\), or
\[
S=2v^2,\qquad uv=v^2+S,\qquad y=z.
\]
For \(v^2+S>0\), the first two identities follow by setting the sum-of-squares certificate to zero. This implies \(S>0\) and \(uv>0\). The slack in the comparison with \(4S(u+v)^2\) is \(8uv(y-z)^2\), giving the third identity. Unit norm fixes the nontrivial moduli to \((3,1,1,1)/\sqrt{12}\).

For these moduli, attaining equality in the complex score comparison requires both real parts in each sign expectation to attain its absolute-product bound with aligned signs. Choose the constant coordinate positive by a global phase. The other three coordinates are then real. Their relative signs must be \((1,\epsilon,\delta,\epsilon\delta)\), with \(\epsilon,\delta=\pm1\). Consequently
\[
m_A^2=m_B^2=4/9,\qquad m_A m_B=(4/9)\epsilon\delta=(16/9)\operatorname{Re}(\overline{x_0}x_3).
\]
A constant-mode vector contributes zero to all these quantities. The moment \(\sum_h p_h|x_{h,3}|^2=1/16\) forces canonical vectors to have total weight \(3/4\), the entire weight of the block. The block contribution to each diagonal entry of \(C\) is \(1/3\). The off-diagonal entry is zero because \(\sum_h p_h x_h x_h^*=\rho\) is diagonal in the Walsh basis.

In the other block, equality requires both sign means to have absolute value one. Each normalized posterior vector then lies in a joint eigenspace of both Walsh shifts, so \(m_A m_B=x_h^*ABx_h\). Its weighted mean vanishes by the zero diagonal of the product shift and the scalar density in this block. The diagonal contribution is \(1/4\) in each direction. Adding the blocks gives the stated unique covariance, and the complete blockwise Hadamard measurement attains it.

## Two scalar responses with a fixed record

Single-contrast optimality in every direction gives \(D=(3/5)I-C\succeq0\). The trace bound gives \(\operatorname{tr}D\ge1/30\). For unit response directions \(k,\ell\), write \(c=|k^T\ell|\). The eigenvalues of \(kk^T+\ell\ell^T\) are \(1-c\) and \(1+c\), so the sum of the two directional deficits satisfies
\[
\big(3/5-k^TCk\big)+\big(3/5-\ell^TC\ell\big)
=\operatorname{tr}\big((kk^T+\ell\ell^T)D\big)
\ge (1-c)/30 .
\]
Parallel directions have minimum deficit zero by the single-direction spectral measurement. Orthogonal directions have sharp minimum \(1/30\), attained by the blockwise Hadamard measurement. For \(0<c<1\), equality would require \(\operatorname{tr}D=1/30\) and \(D\) supported on the smaller-eigenvalue line. The unique trace-maximizing covariance gives \(D=I/60\), excluding equality.

The minimum over finite POVMs is attained. Indeed let \(\sigma_h=\sqrt{\rho}E_h\sqrt{\rho}/p_h\) be the normalized marker state for an outcome, so \(\sum_h p_h\sigma_h=\rho\). Conversely any finite ensemble summing to \(\rho\) yields effects \(E_h=p_h\rho^{-1/2}\sigma_h\rho^{-1/2}\). The covariance set is the fiber at \(\rho\) of the convex hull of \((\sigma,m(\sigma)m(\sigma)^T)\) over density matrices \(\sigma\), with \(m(\sigma)=(\operatorname{tr}(\sigma A),\operatorname{tr}(\sigma B))^T\). This hull is compact in finite dimension. Thus the tilted-axis minimum is strictly above \((1-c)/30\). The Hadamard record yields the explicit upper bound \(1/30\) on the minimum for every angle.

## Calibrated retarded detector test

Use the same received record to drive two conserved stress profiles at the actuator. Suppose two defined detector outputs have conditional mean \(b+Gm(R)\), with fixed linear retarded gains \(G\) and an outcome-independent baseline \(b\). The record must reach the actuator before either profile is launched. Detector noise with vanishing conditional mean can be averaged within each record class. The relevant covariance is between those class means.

With variances alone, divide each output by the Euclidean norm of its calibrated gain row. The two resulting directions obey the angle-dependent deficit bound. With both variances and their cross covariance, an independently calibrated invertible \(G\) gives
\[
C=G^{-1}C_{\rm det}G^{-T},\qquad \operatorname{tr}C\le7/6.
\]
This test recovers the \(1/30\) trace separation from the independent reference even for nonorthogonal rows. For unit gain rows and a known operator norm error at most \(\varepsilon\) on \(C_{\rm det}\), the propagated trace error is bounded by \(2\varepsilon/(1-c^2)\). This follows from the two singular values squared \(1\pm c\). A fitted trace above \(7/6\) by more than this uncertainty rejects the fixed-record model under those calibrations. Near parallel rows the trace reconstruction becomes ill-conditioned. Independent instruments, a change of marker POVM with the direction, or additional stress components each define a different measurement model. The gain and stress assumptions can be checked with separately driven conserved profiles and the same retarded detector. [Finite-distance source and response calibration](../compact-ward-density/README.md)

## Exact measurement controls

The spectral measurements for the sum and difference of the two contrasts give covariances
\[
C_{\pm}=\frac{3}{10}\begin{pmatrix}1&\pm1\\\pm1&1\end{pmatrix}.
\]
Each instrument reports the entire zero-eigenvalue space as one outcome. On the normalized sum and difference directions their variances are \((3/5,0)\) and \((0,3/5)\), respectively. These instruments attain the largest possible change \(3/5\) in any one directional variance at fixed unread channel. A rank-one refinement of the sum measurement keeps its \(3/5\) variance and raises the orthogonal variance to \(1/4\).

The trace bound also shows that \((3/5)I\) lies at operator norm distance exactly \(1/60\) from the set of common-record covariances. Every deficit matrix is positive semidefinite with trace at least \(1/30\), so its largest eigenvalue is at least \(1/60\). The Hadamard record realizes equal deficits of \(1/60\).

Run `python3 ch39-shared-detector-mixing.py` from this directory. The replay constructs the marker states directly and computes the joint Born probabilities over the real quadratic field generated by \(\sqrt{17}\). It verifies completeness of all projective bases and the exact covariances for the blind, axis, mixed, and shared readouts.
