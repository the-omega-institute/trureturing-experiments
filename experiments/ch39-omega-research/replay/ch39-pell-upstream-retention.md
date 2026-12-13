# Sharp retention curve for one upstream classical record

For Book #8453, the exact pooled score envelope for the two-region Pell panel is
\[
S_{\max}(h)=\frac{g(4h)}{4h},\qquad 0<h\le 1,\qquad
g=\text{linear between }(0,0),(1,1),(2,1+r),(4,(1+r)^2),
\qquad r=\frac1{\sqrt2}.
\]
Here \(h\) is the matched yield and \(S\) is the fraction of matched accepted attempts with both signs correct. Every point is attained with the same scalar success effect \(hI\) in all four contexts. The largest yield at perfect score is \(1/4\). At \(h=1/2\) the maximum score is \(q=(1+r)/2=(2+\sqrt2)/4\).

## Model and statistic

Use the normalized complex four-slot code in the signed encoder \(U\) coordinates of #3756 and Appendix J.5.12. Write \(a_Z=-Z,\ a_X=X,\ b_Z=Z,\ b_X=-X\). For context \(c=(x,y)\) and signs \(s,t\in\{-1,1\}\), let
\[
P_x^s=(I_2+s a_x)/2,\qquad Q_y^t=(I_2+t b_y)/2,\qquad
\Pi_c^{st}=P_x^s\otimes Q_y^t .
\]
These sixteen rank-one states are the trusted preparations. The referee draws their axes and signs uniformly and keeps the preparation labels private. Both terminal settings are fresh independent uniform draws, independent of the preparations and upstream record. The matched cells are the sixteen cases where the prepared axes equal the terminal settings. Write \(D\) for the sum of the sixteen matched acceptance probabilities and \(W\) for the sum of their joint probabilities of acceptance and a correct pair. Then \(h=D/16\), \(S=W/D\) for \(D>0\), and the probability of a matched accepted attempt per trial is \(h/4\). An accepted erasure counts toward \(D\) and contributes zero to \(W\). [Two-region panel and denominator](ch39-pell-two-region-compatibility.md)

The only preparation-dependent input to the later response is a classical record from a single upstream POVM, which can measure the full code jointly. Postprocessing may use both settings and all routed records together to decide retention and signs. This allows a larger class than separate terminal responses. A common success effect gives the same acceptance probability for a given input in every context. A common accepted operation is a single accepted CP map committed before either setting. The bound allows the accepted record map to depend on the settings, including when its success effects coincide.

## Upper bound

For each outcome of the upstream POVM, refine its effect by randomly sampling a potential response in each of the four contexts from the postprocessing law for that outcome. The product of these four conditional laws gives the required marginal law in each context. Integrate the refined effects over upstream outcomes to obtain a finite POVM \(T_\omega\succeq0\), \(\sum_\omega T_\omega=I\), indexed by deterministic policies. In the upper bound, assign an arbitrary sign pair to each accepted erasure, preserving \(D\) and weakly increasing \(W\). Each policy now assigns either rejection or one of four sign pairs to each context.

Let \(K_\omega\) be the retained contexts, \(k_\omega=|K_\omega|\), and \(L_\omega=\sum_{c\in K_\omega}\Pi_c^{\omega(c)}\). Because the four probe effects at each context sum to \(I\),
\[
D=\sum_\omega k_\omega\operatorname{tr}(T_\omega),
\qquad
W\le\sum_\omega\operatorname{tr}(T_\omega L_\omega).
\]
This calculation also applies to unequal context success effects.

For a policy with \(k\) retained contexts the nonzero eigenvalues of \(L_\omega\) coincide with those of the Gram matrix of its retained unit probe vectors. Neighboring contexts differ by one setting and have absolute overlap at most \(r\). Opposite contexts differ by both settings and have absolute overlap \(1/2\).

- For \(k=0,1,2\), the top eigenvalue is bounded by \(0,1,1+r\), respectively.
- For \(k=3\), order the vertices so the opposite pair comes last. Bound the Gram quadratic form on a vector \(z\) by the form on \(|z|\) with diagonal entries 1 and upper triangular entries \(r,r,1/2\). This comparison matrix has eigenvalue \(1/2\) on the antisymmetric vector of the last two coordinates. On the symmetric plane its matrix is \(\begin{pmatrix}1&1\\1&3/2\end{pmatrix}\), so its top eigenvalue is \((5+\sqrt{17})/4\). This is less than \(g(3)=(5+3\sqrt2)/4\), since \(17<18\).
- For \(k=4\), the maximum absolute row sum is at most \(1+2r+1/2=(1+r)^2\).

Thus \(L_\omega\preceq g(k_\omega)I\). The consecutive slopes of \(g\) are \(1,r,r/2+1/4\), so \(g\) is concave. The trace weights \(\operatorname{tr}(T_\omega)/4\) sum to one. Jensen's inequality gives \(W\le 4g(D/4)\). The strict decrease in slope after \(k=1\) bounds the yield of every perfect-score classical record by \(1/4\).

## Attaining the curve

On a wing with axes \(A_Z,A_X\), use the four parent effects
\[
J_u=\bigl(I_2+r(u_ZA_Z+u_XA_X)\bigr)/4,\qquad u\in\{-1,1\}^2.
\]
The signed sum of axes has square \(2I_2\), so these effects are positive and sum to \(I_2\). The reported bit \(u_x\) has marginal \((I_2+r u_x A_x)/2\) and scores \(q\) against the matching sharp probe.

| Matched yield \(h\) | Upstream operation and later response | Pooled score |
| --- | --- | --- |
| \(0\) | Reject every attempt. | Undefined |
| \(1/4\) | Choose a uniform upstream context and measure both sharp axes. Keep only if both axes match the settings. | \(1\) |
| \(1/2\) | Choose a uniform sharp Alice axis and measure Bob's parent \(J\). Keep only if Alice's axis matches and report Bob's requested bit. | \(q\) |
| \(1\) | Measure each wing's parent \(J\). Always keep and report the requested bits. | \(q^2\) |

At the positive vertices, the accepted pair effects are respectively \(\Pi_c^{st}/4\), \(P_x^s\otimes (I_2+r t b_y)/4\), and \((I_2+r s a_x)\otimes(I_2+r t b_y)/4\). Summing the four accepted pairs in any context gives \(H_c=hI\). Mixing adjacent controls with a preset coin interpolates \(D\) and \(W\) linearly and preserves the scalar success effect. The positive vertices have total win weights \(4,\,4+2\sqrt2,\,6+4\sqrt2\), respectively.

## Four-probe consequence

Use the completed binary laws for this calibration claim. Each accepted trial must supply a pair of signs for those laws, with a predeclared binary assignment for any accepted erasures. Suppose all contexts share a nonzero success effect \(H_c=H\). Average each context-specific plus effect over the other wing's two settings. The common denominator on each preparation means the averaged effect \(G_i\) gives the average conditional plus probability. The #3758 effect-level certificate forces \(H=hI\) and \(G_i=hP_i\) upon exact agreement with its 16 plus targets. Here \(P_i\) is the corresponding one-wing projection on the four-slot code. Both contextual effects being averaged lie in \([0,hI]\). On the kernel of \(P_i\) their nonnegative expectations sum to zero. On the range of \(P_i\) the same holds for their complements in \(hI\). Positivity forces each contextual effect to be \(hP_i\). Every accepted pair effect is dominated by both signed marginals, so it is supported on their one-dimensional intersection. The four effects sum to \(hI\), forcing each to equal \(h\Pi_c^{st}\). This gives perfect score for the completed law and requires \(h\le1/4\) for an upstream classical record. The quarter-yield control attains these laws. Its 64 accepted calibration weights are half those of the ideal R499 common-operation model, with failure probability \(3/4\) in each preparation and context. [Four-probe effect certificate and trace defect](ch39-pell-four-probe-certificate.md)

For the quantitative comparison suppose \(H_c=hI\) and let \(\epsilon\) be the maximum conditional plus error over the sixteen averaged readout/preparation cells in the completed binary laws. Put \(\kappa=1-r\) and let \(\ell_i\) be the wrong-block trace of the averaged plus and minus effects on axis \(i\), as in #3758. The four-probe trace defects sum to at most \(64\epsilon\sum_j\operatorname{tr}(H\rho_j)=256h\epsilon\), and each is at least \(2\kappa\ell_i\). Each averaged wrong-block trace is counted twice when summing wrong marginal weights over matched contexts. The union bound on the completed pair score gives
\[
1-S_{\rm binary}\le \frac{2\sum_i\ell_i}{16h}\le\frac{16\epsilon}{\kappa}.
\]
The upstream classical ceiling also bounds \(S_{\rm binary}\), so at \(h=1/2\) one needs \(\epsilon\ge\kappa^2/32=(3-2\sqrt2)/64\). The displayed half-yield attainer has worst plus error \(3\kappa/32\). The error floor is a necessary bound. The score envelope is sharp.

## Ideal common-operation controls

The accepted Book #8449 model context uses the complex tensor product under the composition assumptions of §39.3. An ideal coherent-carrier model instantiates two spinor factors with \(U\) at a common source. A fair source flag commits acceptance before the independent settings and the source releases the accepted pair onto separate ideal coherent routes. With fixed local frames the delivered branch is \(\rho\mapsto U\rho U^\dagger/2\). On the Pell panel its effect is \(I/2\), its sixteen matched cells all have score one, and its matched accepted probability is \(1/8\) per trial. The classical-record ceiling at that matched yield requires a miss fraction of at least \((2-\sqrt2)/4\). The quarter-yield scalar-effect control reaches perfect score with a later retention decision. [Accepted Book model and open folded-cell scope](https://github.com/the-omega-institute/trureturing-books/issues/8449) · [Pinned Book §39.13](https://github.com/the-omega-institute/trureturing-books/blob/719dd3eb22d671cc519ee57d769e3bee50bddaeb/books/quantum-geometry/en/ch39-s43-world-operator-complementarity-and-quantum-gravity-closure.md#L887)

The same ideal carrier model also transports a separate singlet preparation on the same coherent branch. For Alice's \(Z,X\) and Bob's \((3Z+4X)/5,(3Z-4X)/5\), the accepted correlators are \((-3/5,-3/5,-4/5,4/5)\) and oriented CHSH is \(-14/5\) under the convention \(E_{00}+E_{01}+E_{10}-E_{11}\). Under preset local \(Z\)-dephasing with \(X\) attenuations \(\lambda_A,\lambda_B\), the model gives a Pell score \((3+\lambda_A)(3+\lambda_B)/16\) and oriented CHSH \(-(6+8\lambda_A\lambda_B)/5\) for those additional settings. At \(\lambda_A=\lambda_B=2/3\) these are \(121/144\) and \(-86/45\) at the same source flag rate. These comparison numbers are ideal finite-model probabilities. Actual folded-cell geometry, independent settings, supported local analyzers and calibrated phase-preserving transport still need physical evidence. The octonion herald in §39.13 uses a separate preparation and resource assumption.

## Exact replay

Run from the Experiments repository root.

```sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-pell-upstream-retention.py
```

The replay uses the two-region compatibility script and a compact table of weights from the coherent branch. It checks 625 deterministic policies and 1,875 positive semidefinite affine slacks over `Q(sqrt(2))`, all positive vertices in all matched cells, the 64 thinned coherent-branch joint weights, the 32 contextual calibration marginals and the half-yield attainer's maximum plus error.
