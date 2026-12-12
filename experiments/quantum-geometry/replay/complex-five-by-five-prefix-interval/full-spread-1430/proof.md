# Closed 14.30 certificate

For a Gram operator with top-five sum τ ≥ 143/10, truncate to its five leading spectral modes in positive semidefinite order. The truncation preserves the unit complex product cap. Its factor gives a trilinear contraction with three coefficient slots. Fix one slot minimizing the squared centered marginal norm hᵢ before choosing any marked spectrum or witness. In the notation of the [14.31 proof](../full-spread-1431/proof.md), let a = 3 − τ/5, A = 7/50, y² = 4hᵢ/5, and Δ = hⱼ + hₖ − 2hᵢ ≥ 0. The latitude estimate gives 0 ≤ y ≤ 4a ≤ 14/25. Use the common budget B(y) = 25((4A)² − y²)/24 in the same pencil throughout.

For each closed spread panel, retune the squared reference mark u. The two count reserves 1 − A − A/u and 1 + A − A/u are strictly positive. The Chern argument supplies a crossing at u in that fixed pencil. The marked-spectrum parametrization has R = 1 − A − y − u + z and a fifth square f. Recomputing the coarse f bound and the two closed branch roots gives the intervals for R ≥ u and R ≤ u, with lower f boundary zero. An empty branch requires a reversed interval by the same calculation. The subdivision checks propagate both closed faces to the children.

## Witness comparisons

The finite latitude rules and marked cofactor bounds are inherited from the [14.31 west development](../full-spread-1431/west-proof.md). The low panels use a bare mark or the corresponding marked, pair, cofactor and mixed-completion tests. The lower panel restarts retain the side budget and recompute their directed trace and deficit floors.

The middle and east panels use the local perpendicular trace guard before selecting two Chern rank-drop witnesses in the complement of the marked coefficient. The first-order restart can supply the forbidden band where the direct scalar guard falls short. The four-high cube bound then forces exactly three high squares. The two witnesses are orthogonal, so the same latitude budget accounts for both contributions. [Two coupled directions](../two-coupled-directions.md)

In a witness's singular coordinates with positive top-three block H, the marked top-right block has rank at most one. Removing the zero extension of the marked top-left block E leaves rank at most three. Singular-value min-max gives σ₁(E)² at least the fourth marked square and σ₂(E)² at least the fifth marked square. The cell rounds down the fourth-square floor to ρ and uses the lower f endpoint. For d = 3 − tr(H²) and λ = σ₁(E)², the shared two-input cap gives ‖HE‖²_F ≤ 2(1 − f)d, and the two floors give ‖HE‖²_F ≥ λ + f − λd. Thus d ≥ (λ + f)/(2(1 − f) + λ). The two-harmonic determinant checker supplies a separate directed lower bound on the same d. Each cell uses the larger certified floor.

For a completion N with blocks H and V, removing E leaves rank at most four. Min-max supplies the fifth-square floor on ‖E‖², so the same cap gives d ≥ f/(2 − f). The fourth-square floor enters through the off-diagonal Schur product. Write the marked blocks as E, B, C and X in the completion's singular coordinates, Q = H⁻¹E and θ = tr Q. Let K₂ and K₃ denote the degree-two and degree-three coefficient vectors of the four minors using all three top rows and columns. Then

$$
(K_2-\theta K_3)/\det H = (e_2(Q)-\theta^2)V - CH^{-1}B .
$$

For p = det(H)², weighted Cauchy–Schwarz gives a lower bound on α‖K₂‖² + γ‖K₃‖² by p times the squared residual on the right, divided by 1/α + |θ|²/γ. The fixed latitude weights are α = 5/2, γ = 125/16, and Ω = 2125/64 in common reciprocal units. The directed triangle estimate bounds the Schur residual on the closed near-deficit range. The pure fourth-minor weight and a common admissible trace slope give the far bound. The east far calculation uses the finite pure bound where the slope is below the bottom-mass coefficient.

Fifth-root phase averaging makes the relevant monomials orthogonal. The mixed comparison spends the degree-two, degree-three, and degree-four coefficients on the completion directions. It sets the separate quadratic cofactor debit to zero in those comparisons. The two witness directions contribute their own guaranteed charges. The four trace transfers sum using the same lower bound 12 − 4A + y − z. The replay evaluates the two endpoints after clipping z by the marked affine comparison. At f = 0 the guaranteed witness cubic charge is zero, and the marked, pair and mixed terms cover that closed face. A signed pair test checks the affine sign before its squared gap.

## Global conclusion

The upper tail finishes with two analytic marked comparisons. Both check their derivative and reserve at the lower endpoint of the respective intervals through 14/25. Their strict reserve above 1/2,000,000 is the common bound for the full cover. The tighter middle and lower comparisons have strict excess above 1/100,000. Exact rational equality at each neighboring endpoint joins the cover.

The product-cap feasible set is compact. Positivity and the coordinate product inequalities bound the trace by 25. The top-five eigenvalue sum is continuous, so the excluded closed trial threshold gives a strict upper bound on the attained maximum. The existing feasible lower example gives 12. [Model and lower example](../README.md)
