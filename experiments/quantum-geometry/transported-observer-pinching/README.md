# Pinching with a transported observer metric

Run `python3 ch39-transported-observer-pinching.py` from this directory. The replay uses exact rational matrices on a spinor factor with a four-dimensional spectator, matching the boost used in the fixed-detector experiment. A timelike velocity supplying a spinor inner product is prior work. Palmer, Takahashi and Westman give the positive inner product in §5.3.1, Eq. (5.14), and model a spin measurement with a specified Stern–Gerlach orientation. [Fixed detector #985](https://github.com/the-omega-institute/trureturing-experiments/pull/985) · [Localized qubits in curved spacetimes](https://arxiv.org/abs/1108.3896)

## Covariance when the metric and detector move together

Let \(H\) be positive Hermitian and \(P_i\) an \(H\)-orthogonal rank-one resolution of identity. Thus \(\sum_iP_i=I\), \(P_iP_j=\delta_{ij}P_i\), and \(P_i^\dagger H=HP_i\). A contravariant density \(R\succeq0\) has weight \(\operatorname{tr}(HR)=1\). For \(0\le\eta\le1\) set
\[
\mathcal D_{\eta,H,P}(R)=(1-\eta)R+\eta\sum_iP_iRP_i^\dagger.
\]
The terms preserve positivity. Each detector probability is
\[
\operatorname{tr}(HP_iRP_i^\dagger)=\operatorname{tr}(HP_iR),
\]
by orthogonality, idempotence, and cyclicity, so the probabilities sum to one and pinching preserves weight. Identifying ordinary densities by \(R\mapsto H^{1/2}RH^{1/2}\) sends this map to ordinary orthogonal pinching in the corresponding detector.

For any invertible \(M\), take \(H'=M^{-\dagger}HM^{-1}\), \(P_i'=MP_iM^{-1}\), and \(R'=MRM^\dagger\). The transported projectors stay orthogonal in \(H'\), and \(M^\dagger H'M=H\) preserves all weights. Direct multiplication gives \(P_i'R'P_i'^\dagger=M(P_iRP_i^\dagger)M^\dagger\). Thus each probability and the full pinching map are covariant even though the matrices of the detector in the new coordinates can be non-Hermitian in the Euclidean inner product. Transforming successively by \(M,N\) gives the same metric, detector and density as transforming once by \(NM\).

## What Euclidean detectors can reproduce

Keep the source Euclidean basis projectors and use the normalized congruence \(F_M(R)=MRM^\dagger/\operatorname{tr}(MRM^\dagger)\) on Euclidean densities. For positive \(\eta\), a destination Euclidean orthonormal rank-one detector gives covariance on all input densities exactly when \(M^\dagger M\) is diagonal in the source basis. Indeed, every source basis projector is fixed by pinching. Its normalized image is pure and must be fixed by the destination pinching, hence its line is one of the destination lines. The image columns are independent, so they are mutually orthogonal. Conversely, for orthogonal columns write \(M=UD\) with \(U\) unitary and \(D\) diagonal in the source basis. The diagonal congruence commutes with source pinching and gives matching trace denominators. Using the image basis \(U\) for the destination gives the required covariance.

For \(M=\begin{pmatrix}5/3&4/3\\4/3&5/3\end{pmatrix}\otimes I_4\), paired columns have inner product \(40/9\). With fixed Euclidean detectors the basis input has trace-distance defect \(10/41\) at \(\eta=1/2\). With an arbitrary Euclidean orthonormal destination detector the column criterion still fails. Transporting the metric as above gives zero discrepancy and equal detector probabilities. The replay also uses a product of a rotation matrix and unequal diagonal column scales to check the positive Euclidean criterion, and compares a noncommuting boost and rotation applied successively and as one composition.

## What a timelike mark supplies

In the two-component convention \(T=t^0I+\mathbf t\cdot\boldsymbol{\sigma}\), a future unit timelike vector corresponds to a positive determinant-one matrix. Its spinor form \(H=T^{-1}\) transforms by the inverse congruence because \(T\mapsto MTM^\dagger\) under \(SL(2,\mathbb C)\). In the rest frame the stabilizer is \(SU(2)\). A finite detector invariant under that stabilizer would have a continuous permutation action on its lines, hence each line would be invariant. The spinor representation has no invariant one-dimensional subspace. With the four-dimensional spectator every invariant subspace still has even dimension because the commuting projectors are of the form \(I_2\otimes Q\). A rank-one spin detector therefore requires extra data, such as a spatial axis. The covariance calculation transports the supplied observer and detector and leaves their dynamical origin open.
