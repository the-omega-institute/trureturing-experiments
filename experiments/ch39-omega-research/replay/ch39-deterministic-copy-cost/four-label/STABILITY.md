# Local stability of the exact copy threshold

Suppose \(m\) promised inputs
\[
\rho_i=\frac1{1+t_i^2}
\begin{pmatrix}1&r t_i\\r t_i&t_i^2\end{pmatrix}
\]
have distinct positive \(t_i\) and \(0<r<1\). Let their targets be the normalized squares. Assume a strictly positive Choi certificate at \(k\ge m-1\) and a strict separating certificate at \(k-1\). Then the exact deterministic copy threshold is \(k\) throughout an open neighborhood of the retention and the labeled slopes. In particular both the three-label threshold \(15\) and the four-label threshold \(76\) persist under small real perturbations of their promises. In this statement the channel may depend on the promise.

Use the same Schur basis and multiplicity spaces for all parameters. At \(k-1\), keep each dual output test and witness matrix fixed. All slacks are positive definite at the original parameters and depend continuously on the inputs. The separation gap depends continuously on the targets. All the finitely many strict inequalities therefore persist on a neighborhood. A channel with fewer copies would extend to \(k-1\) by discarding copies.

At \(k\), keep all candidate sector channels fixed initially and compute the target errors \(E_i\), required output minus its actual output. Each \(E_i\) is Hermitian with trace zero and tends to zero at the certified parameters. Correct the channel on the fully symmetric sector. In its orthonormal Dicke basis, the input matrix \(A_i\) satisfies
\[
(A_i)_{j0}=\sqrt{\binom{k}{j}}\,
\frac{(r t_i)^j}{(1+t_i^2)^k},\qquad 0\le j\le m-1.
\]
The first column comes from the tensor power of the first column of \(\rho_i\); its equal amplitudes within Hamming weight \(j\) produce the square-root factor. The block has multiplicity one. The matrix with columns indexed by \(i\) is a Vandermonde in \(r t_i\) times invertible row and column scalings. Thus the \(A_i\) are linearly independent. Choose real symmetric dual matrices \(B_i\) supported on column and row zero with \(\operatorname{Tr}(B_iA_j)=\delta_{ij}\). Their entries are continuous by the same Vandermonde inverse. For off-diagonal entries the symmetric coefficient is half the corresponding coefficient of the first-column functional.

With the output factor first, add \(\sum_i E_i\otimes B_i^{\mathsf T}\) to the fully symmetric Choi block. Its output partial trace is zero, and its output on label \(j\) is \(E_j\). The correction tends to zero. The original Choi block is positive definite, so the corrected block remains positive definite locally. The other blocks keep their original trace-preserving channels. This realizes the exact targets at \(k\) on a common neighborhood with the lower certificate.

The strict hypotheses are checked by the rational certificates. Positivity of just the reduced interpolation system would not establish the neighborhood result. Here the verified Choi matrices include the unused complement and all measured sectors.

## An explicit radius for the fourth slope

Fix \(r=4118/4165\) and the first three slopes. The exact minimum is \(76\) for
\[
\bigl|t_4-\tfrac12\bigr|\le 2^{-180}.
\]
This radius is a sufficient bound from the preserved certificate margins.

The rational verifier still succeeds when \(10^{-20}I\) is subtracted from every scaled dual slack and from every reduced primal matrix. In the dual diagonal scaling, each factor \(\sqrt{D_{jj}}/f_j\) lies in \([1,2)\), so every unscaled orthonormal slack has margin at least \(10^{-20}/4\). For the primal, write \(J=I/2+VCV^*\), where \(\|V\|^2\le1+g\), and the checked reduced matrix is \(C+[2(1+g)]^{-1}I\). If its margin is \(\mu=10^{-20}\), then
\[
J\succeq I/2-\bigl([2(1+g)]^{-1}-\mu\bigr)VV^*\succeq \mu I .
\]
The constant-output sectors also have this margin.

Let \(\delta=|t_4-1/2|\). On \([49/100,51/100]\), the single-state trace-norm change is bounded by \(8\delta\) from the rational entry derivatives, and the normalized-square change by \(64\delta\) from the product rule and \(\operatorname{Tr}\rho^2\ge1/2\). The tensor input change in trace norm is at most \(8k\delta\) by telescoping tensors of trace-one density matrices. The weighted Schur blocks are outputs of the trace-preserving block measurement with the multiplicity space discarded. Each block operator norm change is thus at most \(8k\delta\). The original certificate's fourth output test has row-sum norm bound \(M\), determined by the exact integer entries. Keeping the dual fixed at 75 gives slack change at most \(600M\delta\) and gap change at most \(64M\delta\).

At 76 copies only the fourth label requires correction. The first-column functional with polynomial \(\prod_{i<4}(z-r t_i)\) annihilates the other three inputs. Normalize its value on the fourth input to one as in the proof above. Its denominator before the state normalization has absolute value at least \(3/1024\). The absolute coefficient sum is below 16, and \((1+t_4^2)^{76}\le2^{76}\). Dividing by the first-column Dicke scalings can only reduce the coefficient bound. The resulting symmetric \(B_4\) has operator norm at most \(16\cdot2^{76}/(3/1024)\). The correction target error has operator norm at most \((64+8\cdot76)\delta=672\delta\).

For \(\delta=2^{-180}\), exact rational arithmetic verifies that the primal correction is below \(\mu\), the dual slack change below \(\mu/4\), and the dual pairing change below \(10^{-7}\). The certified dual gap is greater than \(10^{-7}\). Thus the same lower obstruction and the corrected upper channel hold throughout the displayed interval.
