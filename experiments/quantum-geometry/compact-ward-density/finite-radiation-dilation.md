# The dimension required by a closed model of collective decay

Three identical quadrupole transitions and their common ground provide four addressable source states. If the field record also belongs to the same eight-dimensional world operator, a closed excitation-preserving evolution has at most seven dimensions in its single-excitation sector. The common-carrier Markov model predicts an exact minimum total dimension of ten for two successive intervals, with a positive lower bound on the discrepancy of an eight-dimensional unitary. [Collective exchange model](collective-graviton-exchange.md)

## Coherent survival amplitudes on a time grid

Let \(S\) be a \(d\)-dimensional source excitation subspace of a closed one-excitation Hilbert space \(E\) of dimension \(n\). Write \(i:S\to E\) for its isometric inclusion and \(P=i^\dagger\). The vacuum is an additional stable state with its phase calibrated out. Let \(U\) be a single unitary step on \(E\), with no intervening reset or driving. A time-homogeneous Markov survival law given by a contraction \(K\) on \(S\) predicts

\[
A_j=P U^j i=K^j,\qquad 0\le j\le m.
\]

To measure the matrices \(A_j\), use a fresh preparation at time zero in a coherent superposition of the stable vacuum and each addressed source excitation. At time \(j\tau\) measure the two quadratures of the coherence between the vacuum and each addressable source state. For the input \((|0\rangle+|k\rangle)/\sqrt 2\) the vacuum–source block has matrix elements \((A_j)_{\ell k}/2\) or their conjugates, depending on block order. The two quadratures thus determine the complex matrix in the calibrated phase convention. All times use the same closed evolution and initial vacuum record. Measuring excitation populations alone would give only absolute-square information. The stable vacuum and the preparation and readout operations need physical calibration.

In the preceding three-emitter model the contraction is \(K=e^{s(-iH-G/2)}\), where \(s=\Gamma_0\tau>0\), and \(H,G\) are the dimensionless exchange and radiation matrices. For finite nonzero spacing \(G>0\). Any state propagated by this generator satisfies

\[
\frac{d}{ds}\|c(s)\|^2=-c(s)^\dagger Gc(s)
\le-\lambda_{\min}(G)\|c(s)\|^2.
\]

Consequently \(\|K\|\le e^{-s\lambda_{\min}(G)/2}<1\). Here and below \(\|\cdot\|\) on matrices denotes the operator norm.

## Optimal finite power dilation

Let \(Q=I-K^\dagger K\) and \(r=\operatorname{rank}Q\). In any exact dilation, the matrices \(V_j=U^j i\) satisfy \(V_j^\dagger V_j=I\) and \(V_i^\dagger V_j=K^{j-i}\) for \(i\le j\). Hence the Gram of the columns of \(V_0,\dots,V_m\) is the block Toeplitz matrix \(T\) with blocks \(T_{ij}=K^{j-i}\) for \(i\le j\), and \(T_{ij}=T_{ji}^\dagger\) otherwise.

For \(1\le j\le m\) put \(W_j=V_j-V_{j-1}K\). These are orthogonal to all earlier \(V_i\), since \(V_i^\dagger V_j-V_i^\dagger V_{j-1}K=0\) for \(i<j\), and \(W_j^\dagger W_j=Q\). Their columns therefore have mutually orthogonal spans of dimension \(r\), also orthogonal to the \(d\) columns of \(V_0\). Equivalently, if \(Z\) has identity diagonal blocks and \(-K\) on its first superdiagonal, then

\[
Z^\dagger T Z=\operatorname{diag}(I,Q,\ldots,Q),\qquad
\operatorname{rank}T=d+mr.
\]

The rank gives \(n\ge d+mr\). Equality can be achieved for every finite \(m\ge1\). On \(S\oplus(\operatorname{ran}Q^{1/2})^{\oplus m}\), the map

\[
(x,z_1,\ldots,z_{m-1},0)
\longmapsto (Kx,Q^{1/2}x,z_1,\ldots,z_{m-1})
\]

is an isometry on the displayed subspace. Its domain and range have equal-dimensional orthogonal complements, so it extends to a unitary on that space. In the first \(m\) iterations from \((x,0,\ldots,0)\), the last record coordinate has zero amplitude at the input of each step. The compressed powers are consequently \(K^j\) for \(j\le m\). This is the finite Sz.-Nagy power dilation result with minimum dimension \(d+mr\). [Levy and Shalit, Theorem 1.3, and the earlier work of Egerváry](https://arxiv.org/abs/1012.4514)

For three distinct quadrupole centers at a nonzero spacing the strict contraction has \(r=d=3\). One interval needs six excitation states plus the vacuum, fitting into seven dimensions. Two intervals need nine excitation states plus the vacuum. A literal closed eight-state world operator with stable vacuum and preserved one-excitation sector cannot supply the exact two-interval survival law. The dimension lower bound grows with each additional interval.

## Two-interval error bound

Suppose an eight-state candidate supplies \(A_1,A_2\), and the target supplies \(K,K^2\). Put

\[
T=\begin{pmatrix}I&K&K^2\\K^\dagger&I&K\\(K^2)^\dagger&K^\dagger&I\end{pmatrix},
\quad
\widetilde T=\begin{pmatrix}I&A_1&A_2\\A_1^\dagger&I&A_1\\A_2^\dagger&A_1^\dagger&I\end{pmatrix}.
\]

The measured candidate Gram \(\widetilde T\) has rank at most seven. Write the eigenvalues of \(T\) in decreasing order. Its first eight eigenvectors have a span intersecting \(\ker\widetilde T\) nontrivially, so \(\|T-\widetilde T\|\ge\lambda_8(T)\). With \(\epsilon_j=\|A_j-K^j\|\), the Hermitian block error has operator norm at most the maximum block-row sum of norms, \(\max(2\epsilon_1,\epsilon_1+\epsilon_2)\). Thus the uniform amplitude calibration error \(\epsilon=\max(\epsilon_1,\epsilon_2)\) must obey

\[
\epsilon\ge\frac{\lambda_8(T)}{2}\ge\frac{1-\|K\|}{2(1+\|K\|)}
\ge\frac12\tanh\bigl(s\lambda_{\min}(G)/4\bigr).
\]

The middle bound follows from \(Z^\dagger T Z=\operatorname{diag}(I,Q,Q)\), \(\lambda_{\min}(Q)=1-\|K\|^2\), and \(\|Z\|\le1+\|K\|\). Together these give \(\lambda_{\min}(T)\ge(1-\|K\|)/(1+\|K\|)\). The last bound uses the preceding differential inequality. The first bound permits the full spectrum of the calibrated complex evolution and can be stronger.

## Sharp return bound when the first interval is calibrated exactly

Partition a candidate unitary into source and record blocks \(U=\begin{pmatrix}A&B\\ C&D\end{pmatrix}\). Suppose the measured first step \(A=A_1\) is a strict contraction. The matrices

\[
Q_{\rm out}=I-AA^\dagger=BB^\dagger,\qquad
Q_{\rm in}=I-A^\dagger A=C^\dagger C
\]

are positive definite, with identical eigenvalues \(q_1\ge q_2\ge q_3>0\) for \(d=3\). The second-step return is \(R=A_2-A^2=BC\). Normalize it to \(F=Q_{\rm out}^{-1/2} R Q_{\rm in}^{-1/2}\). This is a coisometry times an isometry, with record dimension \(n-d\).

The isometric input image and the adjoint image of the coisometry each have dimension \(d\) in the record. Their intersection has dimension at least \(2d-(n-d)=3d-n\). On its preimage under the isometry \(F\) preserves the norm. For \(n\le7,d=3\), there is a subspace of dimension at least two on which \(F\) is isometric, so at least two of its singular values equal one. In particular \(\sigma_2(R)\ge q_3\). This follows by multiplying the singular-value bound by the least singular values \(\sqrt{q_3}\) of each defect square root.

A norm bound using the second-largest defect eigenvalue is stronger. The isometric subspace of \(F\) intersects the span of the top two eigenvectors of \(Q_{\rm in}\) nontrivially. Take a unit vector \(v\) there, so \(\|Fv\|=1\) and \(\|Q_{\rm in}^{-1/2}v\|\le1/\sqrt{q_2}\). Inserting \(Q_{\rm in}^{-1/2}v\) as a test vector in \(R\) gives

\[
\|A_2-A^2\|\ge\sqrt{q_2q_3}.
\]

This bound is sharp for three source dimensions and four record dimensions. In input and output singular-vector coordinates of \(A\), use the usual one-step rotation on the three source and three record pairs, plus an idle fourth record. Permute the output records by swapping the first with the idle fourth and interchanging the second and third. The resulting unitary preserves the first-step matrix \(A\). Its return couples the second and third defect directions with entries of magnitude \(\sqrt{q_2q_3}\), while the first defect is stored in the fourth record. It has return norm exactly \(\sqrt{q_2q_3}\).

When \(A=K\) is the tuned common-carrier evolution, \(H\) commutes with \(G\). As \(y=kD\to0^+\) at fixed dimensionless interval \(s>0\), the odd and lower even rates give \(q_2\sim(22/21)sy^2\) and \(q_3\sim(20/1323)sy^4\). The sharp second-step return bound is therefore asymptotic to

\[
s\sqrt{\frac{22}{21}\frac{20}{1323}}\,y^3.
\]

For the untuned generator, diagonalize the real even-sector exchange matrix \(H_e\) with eigenvalue difference \(\Delta\), whose magnitude grows in proportion to \(y^{-5}\). In that basis write \(G_e=D_e+G_{\rm off}\), with \(D_e\) diagonal and \(G_{\rm off}\) off-diagonal. In the interaction picture with respect to \(H_e\), the latter entries acquire oscillatory factors \(e^{\pm i\Delta t}\). The interaction-picture evolution \(X(t)\) has \(\|X(t)\|\le1\) and \(\|X'(t)\|\le\|G_e\|/2\) because its generator is a unitary conjugate of \(-G_e/2\). Duhamel's formula for \(X(s)-e^{-sD_e/2}\) is an integral of these oscillating off-diagonal entries multiplied by \(e^{-(s-t)D_e/2}\) and \(X(t)\). Their derivatives are bounded uniformly for fixed \(s\). Integrating by parts gives \(X(s)=e^{-sD_e/2}+O(1/|\Delta|)\). The limiting diagonal entries of \(D_e\) are the previous untuned values \(g_\pm=(3\pm257/\sqrt{8193})/2\). Hence the two even defect eigenvalues tend to \(1-e^{-s g_\pm}\). The exact odd eigenmode yields \(q_3\sim(22/21)sy^2\), with \(q_2\to1-e^{-s g_-}\). The sharp return bound in this case is asymptotically linear in \(y\):

\[
\sqrt{(1-e^{-s g_-})(22/21)s}\,y.
\]

Both the linear and cubic scales are conditional on exact first-interval calibration. The earlier uniform error bound permits errors in both intervals. For measured \(A_1\) the sharp bound instead uses its measured defect eigenvalues.

## Independent replay

The standard-library script constructs sixteen exact rational dilations covering defect ranks zero through three and four grid lengths \(m=0,1,2,4\). It checks unitarity, every prescribed compressed power, the Gram congruence and its rank using fraction arithmetic. A strict nonnormal contraction has norm \(3/5\), giving the general norm-based lower bound \(1/8\). A separate explicit seven-dimensional rational unitary has two norm-preserving normalized return directions and attains the sharp fixed-first-step return \(12/17\).

For the physical model set \(s=1\). The replay uses the prior decimal angular overlaps and retarded exchange evaluations. It computes the exponential of the full nonnormal generator by scaling and squaring and independently by the reflection-block expression, requiring the two results to agree within \(5\times10^{-9}\) in the maximum absolute row-sum norm. It evaluates both Hermitian spectra by realification and Jacobi diagonalization and checks positive defect and the Gram congruence and bounds. The numerical entries below are evaluated spectral bounds, with precision limited by floating-point arithmetic.

| \(y\) | Setting | \(\lambda_{\min}(Q)\) | \(\lambda_8(T)/2\) | Uniform norm bound | Sharp fixed-first-step return |
| --- | --- | ---: | ---: | ---: | ---: |
| 0.1 | Untuned | 0.01039745 | 0.00519872 | 0.00130648 | 0.02809666 |
| 0.1 | Tuned | \(1.51449\times10^{-6}\) | \(7.57245\times10^{-7}\) | \(1.89311\times10^{-7}\) | 0.00012549 |
| 0.2 | Untuned | 0.04066692 | 0.01243101 | 0.00518943 | 0.05417633 |
| 0.2 | Tuned | \(2.43647\times10^{-5}\) | \(1.21824\times10^{-5}\) | \(3.04563\times10^{-6}\) | 0.00099541 |
| 0.4 | Untuned | 0.05861564 | 0.02665257 | 0.00754990 | 0.09349357 |
| 0.4 | Tuned | 0.00039828 | 0.00019914 | \(4.97950\times10^{-5}\) | 0.00770672 |

Run **python3 ch39-finite-radiation-dilation.py** from this directory.

The obstruction concerns a fixed closed unitary, a stable vacuum, one excitation, and the same finite record retained throughout the grid. Independent record resets, a larger hidden Hilbert space or dynamical laws outside these conditions change the dimension test. The application to gravity also requires the point-source, common-carrier and Markov regimes of the calibrated exchange model. Its small-spacing limit must remain compatible with weak coupling through \(\Gamma_0/\omega=o(y^5)\), and model and tomography errors enter the actual observable comparison. The result supplies evidence requirements for a finite-dimensional world-operator dynamical proposal. Deriving the gravitational generator itself from the world operator remains open.
