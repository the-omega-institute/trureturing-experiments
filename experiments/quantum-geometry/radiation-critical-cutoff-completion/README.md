# Real occupation sections represent the critical record completion

The actual two-standing radiation Hamiltonian has a canonical physical record isometry from its first critical reading. Its possible complementary output space is the remaining critical defect. We show that the unitary completion including that complementary space is recovered by the real unitary hard occupation sections under moving high-occupation embeddings. In particular the reversed hard-section residual has separate incoming-record and critical-complement components.

## Construct the critical outgoing embedding

Fix the critical reading \(c\) and a later strict reading \(b\) within the established forward interval. Write \(U_M(t,s)\) for the real unitary hard total-occupation propagators, with identity extension outside the retained total occupation \(P_M\). Their joint weak limit is \(V(t,s)\) on ordered times. The forward norm and chronological record identities hold also for the critical source. Embed outgoing records of any subinterval in \(\mathcal R_o(c,b)\) by zero extension.

For \(c\le s\le t\le b\), define transported residuals
\[
 F_M(t,s)x=U_M(b,s)x-U_M(b,t)V(t,s)x.
\]
The same weak-zero and Gram calculation as on strict intervals applies because it uses only joint weak convergence, finite unitarity, actual forward composition and record balance. The physical record span remains dense at the critical source. Indeed smooth compact-time records on \((c,b)\) have support away from \(c\) and the strict prescribed outgoing reference and distributed forcing generate them as integrals of homogeneous records. They are dense in the record Hilbert space.

For each fixed record a finite linear combination of interval residuals reproduces its physical Hilbert Gram in the limit. Diagonal finite-prefix approximation, projection onto \((P_M-P_k)H\) and inverse Gram square root normalization therefore give contractions \(J_M^o:\mathcal R_o(c,b)\to H\) with high retained occupation support, asymptotically isometric on fixed input vectors and weak-zero images. They satisfy
\[
 \|U_M(b,t)x-V(b,t)x-J_M^oO_{b,t}x\|\to0
 \quad(c\le t\le b).
\]
This is the critical-source extension of the outgoing construction in the strict residual result. [Forward trace saturation](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md) · [Physical strict records](https://github.com/the-omega-institute/trureturing-experiments/blob/754546441569f08469a7bac75fff01ad9ffc24a7/experiments/quantum-geometry/radiation-coupled-physical-records/README.md)

## Pull back the completed input coordinates

Let \(\mathcal U_c(b):H\oplus\mathcal R_i(c,b)\to H\oplus\mathcal R_o(c,b)\) be the actual critical forward isometry, and \(\mathcal K_b\) its range's orthogonal complement. The completed unitary is
\[
 \widehat{\mathcal U}_c(b)(x,h,k)=\mathcal U_c(b)(x,h)+k.
\]
Its first column is \((V(b,c)x,O_{b,c}x)\). On a terminal bulk vector, its adjoint is
\[
 \widehat{\mathcal U}_c(b)^*(\eta,0)
   =(V(b,c)^*\eta,I_{c,b}\eta,P_{\mathcal K_b}(\eta,0)).
\]
The critical atom is \(Q_c(b)=e_H^*P_{\mathcal K_b}e_H\). [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/blob/8c704f727f5c92f6f9563812ebd4233de602cd87/experiments/quantum-geometry/radiation-coupled-critical-record-defect/README.md)

Write \(\mathcal E=\mathcal R_i(c,b)\oplus\mathcal K_b\), a separable Hilbert space. Put \(K_M^o(v,z)=v+J_M^o z\). These bounded maps have operator norms at most \(\sqrt2\). On fixed output pairs they are asymptotically isometric because \(J_M^o\) is asymptotically isometric and its images are weakly null.

Use the inverse finite-section evolution to define
\[
 T_M f=U_M(c,b)K_M^o\widehat{\mathcal U}_c(b)(0,f),\qquad f\in\mathcal E.
\]
For arbitrary fixed \(f,g\), unitarity and the output Gram limit show
\(\langle T_M f,T_M g\rangle\to\langle f,g\rangle\).
For any fixed \(x\in H\), the outgoing approximation at the critical source gives
\[
 \|U_M(b,c)x-K_M^o\widehat{\mathcal U}_c(b)(x,0)\|\to0.
\]
The output Gram limit and the orthogonal completed input coordinates then yield \(\langle x,T_M f\rangle\to0\). Thus every \(T_M f\) is weakly null. Also its part above retained occupation \(P_M\) is exactly
\[
 (1-P_M)\pi_H\widehat{\mathcal U}_c(b)(0,f),
\]
which tends to zero, since the outgoing representation is inside \(P_M\) and \(U_M(c,b)\) acts as the identity outside \(P_M\).

Choose an orthonormal basis of \(\mathcal E\), using any finite basis if the space is finite-dimensional. For each fixed finite prefix, projecting the \(T_M\) images onto \((P_M-P_L)H\) changes their Gram and norm by a vanishing amount at fixed \(L\). As in the outgoing construction, choose thresholds so the prefix length and \(L\) increase sufficiently slowly, and orthonormalize by the inverse square root of the positive Gram matrix. Extend by zero on the omitted input basis. This produces contractions \(J_M^c:\mathcal E\to H\) whose ranges are in retained high occupations and
\[
 \|J_M^c f-T_M f\|\to0,\qquad \|J_M^c f\|\to\|f\|,\qquad J_M^c f\rightharpoonup0 .
\]
For an infinite basis the convergence follows first on each fixed finite prefix and then by the uniform norm bounds. For a finite basis one fixes its full length and still lets \(L\) increase. If \(\mathcal E=0\) take the zero map.

## Approximation of the complete critical input-output map

Define \(K_M^c(x,f)=x+J_M^c f\). The two approximations for the bulk input and the completed record input combine to give
\[
 \boxed{\lim_{M\to\infty}
   \|U_M(b,c)K_M^c(x,f)-K_M^o\widehat{\mathcal U}_c(b)(x,f)\|=0 .}
\]
This holds for every fixed input of the full completed Hilbert sum, with a common sequence of maps. Both endpoint representations are asymptotically isometric.

Take the completed input \(\widehat{\mathcal U}_c(b)^*(\eta,0)\) and apply the inverse finite unitary. The reversed hard-section residual satisfies
\[
 \left\|U_M(c,b)\eta-V(b,c)^*\eta
       -J_M^c\big(I_{c,b}\eta,P_{\mathcal K_b}(\eta,0)\big)\right\|\to0.
\]
The two embedded incoming components become orthogonal in the limit. Their limiting squared norm contributions are \(\|I_{c,b}\eta\|^2\) and \(\langle\eta,Q_c(b)\eta\rangle\), respectively. In particular their sum is exactly \( \|\eta\|^2-\|V(b,c)^*\eta\|^2\). This representation identifies the Hilbert input coordinates of any missing critical record as a part of the weakly escaping occupation residual. Whether \(\mathcal K_b\) vanishes for the actual generator is open.

## Replay

The finite fixture uses a dense completed unitary with three bulk dimensions, two incoming dimensions, three outgoing dimensions and one missing input dimension. It verifies the positive bulk compression of the complementary projection, moves record coordinates to high occupations and changes their incoming basis by an independent unitary. It checks the pulled-back representation, normalized Gram matrix, completed input-output identity and the reverse residual's two orthogonal contributions for varied terminal vectors at three cutoffs. The actual infinite-dimensional approximation follows from the established forward physical norm law and the written argument.
