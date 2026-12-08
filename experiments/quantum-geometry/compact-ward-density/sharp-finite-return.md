# Sharp two-time return bounds for finite radiation records

Consider the fixed closed evolution and calibrated stable vacuum of the [finite radiation dilation experiment](finite-radiation-dilation.md). Let the source excitation space have dimension \(d\), the record excitation space have dimension \(r\), and the total dimension including the vacuum be \(d+r+1\). The two complex survival amplitude matrices measured with the same time step are \(A=P U i\) and \(A_2=P U^2 i\), where \(i\) includes the source in the excitation space and \(P=i^\dagger\). The Markov survival model predicts \(A_2=A^2\). With a fixed strict first-step contraction \(A\), the formula below gives the least unavoidable second-step discrepancy in operator norm for every record dimension.

## A realizability test from the two measured amplitudes

Define the positive definite defect matrices and the return by

\[
Q_{\rm out}=I-AA^\dagger,\qquad Q_{\rm in}=I-A^\dagger A,
\qquad R=A_2-A^2,\qquad
F=Q_{\rm out}^{-1/2}R Q_{\rm in}^{-1/2}.
\]

The eigenvalues of both defects are the same since \(A\) is square. The source and record row and column blocks \(U=\begin{pmatrix}A&B\\ C&D\end{pmatrix}\) give \(BB^\dagger=Q_{\rm out}\), \(C^\dagger C=Q_{\rm in}\), and \(R=BC\). Since the defect matrices have full rank, \(r\ge d\) is necessary even for one step.

The matrix \(F\) is then the product of a coisometry and an isometry through the record space. These maps are \(X=Q_{\rm out}^{-1/2}B:\mathbb C^r\to\mathbb C^d\) and \(Y=C Q_{\rm in}^{-1/2}:\mathbb C^d\to\mathbb C^r\). They satisfy \(XX^\dagger=I\), \(Y^\dagger Y=I\), and \(F=XY\). Because \(I-X^\dagger X\) projects onto a space of dimension \(r-d\),

\[
I-F^\dagger F=Y^\dagger(I-X^\dagger X)Y\ge0,\qquad
\operatorname{rank}(I-F^\dagger F)\le r-d.
\]

These two conditions are also sufficient. This can be seen independently from the three-time Gram

\[
T=\begin{pmatrix}I&A&A_2\\ A^\dagger&I&A\\ A_2^\dagger&A^\dagger&I\end{pmatrix}.
\]

Put the middle time first and eliminate its off-diagonal blocks by subtracting \(V_1 A^\dagger\) from \(V_0\) and \(V_1 A\) from \(V_2\), where \(V_j=U^ji\) in the realization. The remaining Gram block is \(\begin{pmatrix}Q_{\rm out}&R\\R^\dagger&Q_{\rm in}\end{pmatrix}\). Invertible defect square roots reduce this block to \(\begin{pmatrix}I&F\\F^\dagger&I\end{pmatrix}\), which by another invertible triangular congruence reduces to \(\operatorname{diag}(I,I-F^\dagger F)\). Thus

\[
T\ge0\ \Longleftrightarrow\ I-F^\dagger F\ge0,
\qquad
\operatorname{rank}T=2d+\operatorname{rank}(I-F^\dagger F).
\]

Any positive semidefinite \(T\) of rank at most \(d+r\) is the Gram of three \(d\)-column matrices \(V_0,V_1,V_2\) in \(\mathbb C^{d+r}\). The Toeplitz form says the first two matrices have the same joint Gram as the last two. Therefore sending \(V_0x+V_1z\) to \(V_1x+V_2z\) gives a well-defined isometry of their spans, and it extends to a unitary because the complements have the same dimension. The columns of each \(V_j\) are orthonormal. A basis with \(i=V_0\) then realizes the measured amplitudes. The Toeplitz positivity and common power-compression equivalence also holds for general finite tuples of operators. [Farenick, Theorem 3.1](https://doi.org/10.1007/s44146-024-00170-6)

In particular a strict \(A\) and proposed \(A_2\) admit such a fixed closed realization of excitation dimension \(d+r\) exactly when \(F\) is a contraction and \(\operatorname{rank}(I-F^\dagger F)\le r-d\). The minimum record dimension is \(d+\operatorname{rank}(I-F^\dagger F)\).

## The sharp norm for every record budget

Write the common positive defect eigenvalues in increasing order,

\[
0<q_1\le q_2\le\cdots\le q_d\le1,
\qquad
k=\max(0,2d-r).
\]

The squared singular values of \(A\) are \(1-q_i\). The realizability test requires at least \(k\) unit singular values of \(F\). For \(r\ge d\), the sharp return norm is

\[
L_r(A):=\min_U\|A_2-A^2\|
=\begin{cases}
\displaystyle\max_{1\le i\le k}\sqrt{q_iq_{k+1-i}},& k>0,\\
0,&k=0.
\end{cases}
\]

To prove the lower bound, take a \(k\)-dimensional isometric subspace \(M\) for \(F\). Fix \(i\) between one and \(k\). Impose the \(i-1\) homogeneous orthogonality constraints on \(v\in M\) from the first \(i-1\) input defect eigenvectors. Impose another \(k-i\) constraints on \(Fv\) from the first \(k-i\) output defect eigenvectors. The number of linear constraints is \(k-1\), so there exists a unit vector \(v\in M\) satisfying both sets. Then

\[
\|Q_{\rm in}^{-1/2}v\|\le q_i^{-1/2},\qquad
\|Q_{\rm out}^{1/2}Fv\|\ge\sqrt{q_{k+1-i}}.
\]

Applying \(R=Q_{\rm out}^{1/2}FQ_{\rm in}^{1/2}\) to \(Q_{\rm in}^{-1/2}v\) proves the lower bound \(\|R\|\ge\sqrt{q_iq_{k+1-i}}\) for each \(i\).

For equality, let \(F\) map the input eigenvector \(i\) to output eigenvector \(k+1-i\) for \(1\le i\le k\), and annihilate the remaining input eigenvectors. It is a contraction with \(k\) unit singular values and \(d-k\) zero singular values. Its rank defect is \(d-k\le r-d\), so it has the fixed-unitary realization just proved. The nonzero singular values of \(R\) are exactly \(\sqrt{q_iq_{k+1-i}}\), giving the claimed norm. For \(k=0\) the zero map is feasible. Repeated defect eigenvalues cause no change, since any ordered orthonormal eigenbases can be used.

The realization can be built directly. If \(A=L\,\operatorname{diag}(c_i)\,V^\dagger\) is a singular-value decomposition with \(c_i=\sqrt{1-q_i}\), use one source–record rotation with cosine \(c_i\) and sine \(\sqrt{q_i}\) per source direction. Add idle record coordinates to reach dimension \(r\). In the modal coordinates, reverse the first \(k\) outgoing record coordinates and swap each remaining outgoing coordinate with a distinct idle coordinate. The first step is preserved, and the only record amplitudes returning at step two are the reversed \(k\) with products of defect square roots. Arbitrary prescribed \(F\) satisfying the realizability test also admits a direct completion. In its singular-value coordinates, use a record rotation for each singular value below one, with an idle coordinate for the complementary sine, and use the unit singular values directly. Independent source and record basis changes preserve unitarity.

The same geometry gives a sharp floor for each individual singular value, ordered decreasingly. For \(1\le h\le k\),

\[
\min_U\sigma_h(R)=\max_{1\le i\le k-h+1}\sqrt{q_iq_{k-h+2-i}}.
\]

In the isometric subspace impose \(i-1\) input and \(k-h+1-i\) output low-eigenvalue exclusions. The remaining subspace has dimension at least \(h\), and \(R\) is bounded below by the displayed product on its image under \(Q_{\rm in}^{-1/2}\). The singular-value variational characterization yields the inequality. For attainment, reverse the smallest \(k-h+1\) defect directions, match the remaining \(h-1\) of the first \(k\) directions individually, and annihilate the other directions. Those \(h-1\) matched directions have return singular values at least the largest of the reversed products. For \(h>k\) the minimum is zero, attained by a rank-\(k\) partial reversal. These are individual minima, which may be attained by different unitaries.

## Hierarchy of three-emitter slot budgets

A strict three-source contraction needs \(r\ge3\) even for the exact first step. With the stable vacuum, the total dimension is \(N=4+r\). Denote \(s=\Gamma_0\tau>0\) and \(y=\omega D/c\) as in the preceding radiative model. Its common-carrier prediction is \(A=\exp[s(-iH-G/2)]\). The tuned generator commutes with its damping matrix. From the odd and even radiation rates derived in the earlier work, its increasingly ordered defects obey, for sufficiently small \(y>0\),

\[
q_1\sim s\,\frac{20}{1323}\,y^4,\qquad
q_2\sim s\,\frac{22}{21}\,y^2,\qquad
q_3\longrightarrow 1-e^{-3s}.
\]

For \(k=3\) the sharp bound is the larger of \(q_2\) and \(\sqrt{q_1q_3}\). Its leading term is \(q_2\) because \(1-e^{-3s}\le3s\) and \((22/21)^2>3(20/1323)\).

In the untuned case the source propagator is generally nonnormal. Its odd mode has defect \(q_1\sim s(22/21)y^2\). The two positive even defect limits are \(q_2\to 1-e^{-sg_-}\) and \(q_3\to1-e^{-sg_+}\), with \(g_\pm=(3\pm257/\sqrt{8193})/2\). These singular-defect limits follow from the large even exchange gap and the Duhamel estimate established in the [preceding return calculation](finite-radiation-dilation.md#sharp-return-bound-when-the-first-interval-is-calibrated-exactly). When \(k=3\), the nonzero limit of \(q_2\) dominates \(\sqrt{q_1q_3}\). The complete leading hierarchy is

| \(N\) | \(r\) | Required unit singulars \(k\) | Tuned \(L_r(A)\) | Untuned \(L_r(A)\) |
| ---: | ---: | ---: | --- | --- |
| 7 | 3 | 3 | \(s(22/21)y^2\) | \(1-e^{-sg_-}\) |
| 8 | 4 | 2 | \(s\sqrt{(20/1323)(22/21)}\,y^3\) | \(\sqrt{s(22/21)(1-e^{-sg_-})}\,y\) |
| 9 | 5 | 1 | \(s(20/1323)y^4\) | \(s(22/21)y^2\) |
| 10 or more | 6 or more | 0 | \(0\), exactly | \(0\), exactly |

The nonzero entries in the last two columns are asymptotic equivalents at fixed \(s>0\), with \(y\to0^+\). Every entry describes a lower bound attained by a finite closed unitary with the prescribed first-step matrix. For example, a tuned model with \(N=8,s=1,y=0.025\) predicts a least possible second-time return norm close to \(1.966\times10^{-6}\). A tomographic upper bound below this number, after accounting for errors in the first-step calibration and in both complex amplitude measurements, excludes that eight-slot realization. At \(N\ge10\) the exact Markov second step is attainable for the stipulated first-step contraction. More intervals can still impose a larger dimension requirement.

## Independent replay

The standard-library script reuses the rational matrix and radiation routines in the previous experiment. It verifies 39 exact rational norm-attaining reversal constructions with \(1\le d\le6\), all budgets from \(d\) through \(2d+1\), and a repeated-defect case. A further 41 constructions attain the individual singular-value floors. The measured second-step residual is obtained from the squared unitary and independently from the normalized return. Its squared singular values are checked by the exact diagonal Gram of the residual.

For a nonnormal three-source first step, the script verifies 180 prescribed-return cases across five record budgets, including 81 exact unitary realizations and 99 infeasible cases. The prescribed \(F\) matrices include unit, partially contracted, zero and greater-than-unit singular values. Exact fraction arithmetic verifies the three-time Gram congruence, rank and explicit realizations in feasible cases. The table below gives a subset of ten numerical radiation calculations at \(s=1\). The tuned defect spectrum uses the damping eigenvalues evaluated in decimal arithmetic. The untuned spectrum uses the reflection-block complex propagator and Hermitian singular-defect calculation.

| \(y\) | Setting | \(N=7\) | \(N=8\) | \(N=9\) | \(N=10\) |
| ---: | --- | ---: | ---: | ---: | ---: |
| 0.1 | Untuned | 0.0991533 | 0.0280967 | 0.0103974 | 0 |
| 0.1 | Tuned | 0.0103974 | 0.000125486 | \(1.51449\times10^{-6}\) | 0 |
| 0.025 | Untuned | 0.0771251 | 0.00710456 | 0.000654453 | 0 |
| 0.025 | Tuned | 0.000654453 | \(1.96598\times10^{-6}\) | \(5.90582\times10^{-9}\) | 0 |

These numerical values illustrate the independently derived sharp bounds and small-spacing equivalents. Run **python3 ch39-sharp-finite-return.py** from this directory.

The dimension and realizability tests assume a closed fixed unitary step and the same source inclusion, stable vacuum, calibrated reference phase and retained record at each step. The amplitudes are obtained through coherence tomography with the vacuum reference as described in the earlier experiment. The physical scaling also requires the point-source, common-carrier and Markov approximations and the weak-coupling condition \(\Gamma_0/\omega=o(y^5)\) in the small-spacing family. The sharp norm assumes the first-step amplitude is fixed exactly. An experimental tolerance can use the measured defect spectrum and its uncertainties, while the previous experiment's uniform bound allows errors in both measured time steps. The finite-dimensional unitary constraints concern the calibrated generator's possible realization. Deriving its gravitational matrix elements from the world operator remains open.
