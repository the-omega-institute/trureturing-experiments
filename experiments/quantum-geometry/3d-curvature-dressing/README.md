# A lower covariance threshold after balancing the material source

A canonical change of preparation removes the leading material transient in the three-dimensional horizontal-curvature Wick square. In pure product states of the new mode pairs, momentum variance of order \(K^{-s}\) suffices for \(s>3/2\), where \(K=|k|\). Suppose the variance is also bounded below at that order on an oblique cone. For a nonzero nonnegative time test uniform in space and supported where the shear is bounded away from zero, the material pair contribution diverges for \(s\le3/2\) for any choice of reference displacement linear in conserved momentum in this class. [Research issue #1952](https://github.com/the-omega-institute/trureturing-experiments/issues/1952) · [Reference preparation with zero sourced initial data](https://github.com/the-omega-institute/trureturing-experiments/pull/1951)

## A canonical preparation matched to the source

Use the linear odd channel of the marked LRS background on the three-torus and a compact proper-time slab. For \(k_h\ne0\), work in the fixed odd frame of each conjugate pair. The metric curl \(F\) satisfies \(L_k F=S_k p\), where
\[
 L_k=\partial_t^2+b_k\partial_t+r_k,\qquad
 r_k=I_h|k_h|^2+I_z k_z^2,\quad
 \mu=M/r_k,\quad b_k=(\log\mu)',\quad S_k=2\sigma k_n k_z/(\kappa r_k).
\]
The horizontal wave number \(k_n\) is signed in this frame. The source is even under \(k\mapsto-k\), and the local three-dimensional observable is \(F_3=-|k_h|^2F\). Write \((F,\Pi)\), \((Q,p)\) for the canonical data at the reference epoch, with \(\Pi=\mu F'\). Define
\[
 J_0=S_k/r_k,\qquad J_{j+1}=-r_k^{-1}(\partial_t^2+b_k\partial_t)J_j,\qquad
 J=J_0+J_1+J_2 .
\]
All fixed-order time derivatives of \(J_j\) are \(O(K^{-2-2j})\) since \(r_k\asymp K^2\) and the background coefficients are smooth. Consequently \(L_kJ-S_k=(\partial_t^2+b_k\partial_t)J_2=O(K^{-6})\).

At \(t_0\) put \(u=J(t_0)\), \(w=\mu(t_0)J'(t_0)\) and change the reference variables to
\[
 F_* =F-u p,\qquad \Pi_*=\Pi-w p,\qquad
 Q_*=Q-u\Pi+wF,\qquad p_*=p .
\]
This is symplectic. The old one-form \(\Pi\,\delta F+p\,\delta Q\) equals the new one plus the exact differential of \(u\Pi_*p+(uw/2)p^2\). The coefficients are real, even in \(k\), and polynomially bounded along with the inverse map. In the new variables choose independent radiative and pure material covariances, with \(\operatorname{Var}p=K^{-s}/2\), \(\operatorname{Var}Q_*=K^s/2\) and zero cross covariance. The radiative mode uses the three-frequency-correction state of the undressed calculation. This defines a regular pure product state of the new pairs. The unused degrees of freedom may be given decoupled regular pure states.

The coefficient of \(p\) in \(F\) now has initial value \(J(t_0)\) and velocity \(J'(t_0)\). Subtract \(J\); the remainder solves a zero-data oscillator with forcing \(O(K^{-6})\). The energy estimate gives a uniform \(O(K^{-7})\) displacement remainder. Thus the material coefficient in \(F_3\) has a slowly varying \(O(1)\) part with uniformly bounded time derivatives and an \(O(K^{-5})\) remainder. This cancels the \(O(1)\) oscillatory material transient of the zero-data preparation at the level of \(F_3\).

## Norm convergence for \(s>3/2\)

The two radiative legs have the same estimates as in the zero-data preparation. Their pair amplitude at comparable momenta is \(O(K^{-2})\) after time smearing and after separating the exact wave remainder. For a mixed pair, five integrations by parts in the single radiative phase give a comparable-mode amplitude \(O(K^{-5/2-s/2})\) for the slowly varying material coefficient. The material remainder costs the same power with no integration by parts. The exact radiative remainder times a leading material coefficient costs \(O(K^{-9/2-s/2})\). For the two material legs the squared amplitude is \(O(K^{-2s})\). Together with rapid spatial decay in the sum of the two momenta, these are all summable in three dimensions when \(s>3/2\). As in the undressed calculation, number-preserving columns are square summable for each fixed input, due to spatial decay in the difference of the momenta. The cutoff Wick operators converge strongly on finite-particle, finite-mode vectors, yielding symmetric closable quadratics for real smooth compactly supported tests.

## The residual material threshold

Let a closed solid angular cone have horizontal and vertical components bounded away from zero as fractions of \(K\), and suppose \(\operatorname{Var}p\ge cK^{-s}\) there. Choose a smooth nonnegative time test \(h\), nonzero and supported where \(\sigma\) is bounded away from zero, constant in space. In that cone let \(G_{\mathrm{slow}}=-|k_h|^2J\). Its leading term \(-|k_h|^2S_k/r_k\) is uniformly bounded away from zero in absolute value on the time support, and the derivatives of \(G_{\mathrm{slow}}\) are uniformly bounded. The \(O(K^{-5})\) remainder in the matched material solution is uniformly small in \(L^2(h\,dt)\).

Any other initial material displacement linear in \(p\) changes this normalized material response by a homogeneous solution. The real homogeneous space is spanned by the normalized cosine and sine profiles at phase \(\varphi=\int_{t_0}^t W_3\), with a smooth uniformly positive amplitude and uniformly small remainders from the radiative estimates. The two-by-two Gram matrix in \(L^2(h\,dt)\) stays uniformly positive. Its leading diagonal is half the integral of \(h\) times the squared slow amplitude. Oscillating terms at \(2\varphi\) and cross terms with \(G_{\mathrm{slow}}\) are \(O(K^{-1})\) by integration by parts. Thus the \(L^2(h\,dt)\) distance of the matched material solution from the homogeneous space is bounded below independently of \(k\) in the cone. This statement permits arbitrary coefficients of the two homogeneous profiles.

For any such independent product preparation the pair of material creation operators at opposite momenta therefore has a coefficient of absolute value at least a constant times \(\operatorname{Var}p\). The position quadrature \(Q_*\) is absent from \(F_3\), and the curvature response on the conjugate momentum is a complex conjugate, so the coefficient's absolute value uses the positive \(L^2\) integral. Distinct unordered momentum pairs yield orthogonal two-particle states. Counting order \(K^3\) modes per dyadic shell in the cone gives squared vacuum contributions bounded below by order \(K^{3-2s}\). These diverge for \(s\le3/2\), logarithmically in squared norm at the threshold. The conclusion concerns displacement preparations by conserved momentum with independent radiation and material pairs. Correlations beyond this class, self-adjoint three-dimensional quadratics, and nonlinear observables remain open.

## Replay

The standard-library replay checks the canonical shear with rational data, the three-term residual and homogeneous-wave orthogonality in a frozen oscillator control, and the exact three-dimensional shell bounds on both sides of the threshold.

~~~sh
python3 -B ch39-3d-curvature-dressing.py
~~~
