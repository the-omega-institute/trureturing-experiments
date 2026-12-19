# Chapter 39 central Gram replay at trial 14.29

The exact replay checks the central exchange and its Haar, incidence, and fourth-exterior-power comparisons at the trial value 14.29. Five source files already in the experiments repository supply the inherited interval and moment calculations.

Run from the experiment repository with Python 3 and assertions enabled.

    python3 -IBS experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/central-gram-1429/replay.py .

The SHA-256 digest of the exact stdout is "017d0a37753c439e811549ca52f4c89b58c21706b6005af9419284ace3cab3da". The input paths below are relative to the parent directory.

| Ordinary input | Use |
| --- | --- |
| `lower-panel-1429/canonical.py` | Fixed trial, directed root conventions, spectral rank dispatch, completion coefficient and supporting arithmetic |
| `verify_full_spread.py` | Root enclosures, reciprocal comparison and Haar budget |
| `full-spread-1432/replay_1432.py` | Grid and signed-comparison helpers loaded by the lower donor |
| `full-spread-1431/west.py` | Finite witness moment law |
| `full-spread-1430/low_comparisons.py` | Perpendicular rank restart, atom moments and mixed weights |

The program verifies the existing source hashes and derives the central-only exchange, directed completion, and witness prices. Its output gives the values per closed tile and the exact boundary comparisons.

## Exact hypotheses

Let G be Hermitian positive semidefinite on ℂ⁵ ⊗ ℂ⁵ with ⟨u ⊗ v, G(u ⊗ v)⟩ ≤ 1 for all complex unit u, v. Suppose its five largest eigenvalues, counted with multiplicity, sum to τ ≥ 1429/100. The PSD top-five truncation preserves the product cap. Factor that single truncation, with zero padding to five coefficient modes, into a complex trilinear contraction. Its three marginal matrices Hₛ have common trace τ. Set m = τ/5, a = 3 − m, A = 71/500 and hₛ = ‖Hₛ − mI‖²_F. Fix a slot i of minimum hₛ, including a fixed tie choice, before choosing any direction. Define y² = 4hᵢ/5 and Δ = hⱼ + hₖ − 2hᵢ ≥ 0. Its pencil P obeys ‖P(w)‖ₒₚ ≤ ‖w‖₂ for every complex w.

For unit w, let 1 ≥ x₁ ≥ ⋯ ≥ x₅ = f ≥ 0 be the squared singular values. Set T = ∑ᵣ xᵣ = w*Hᵢw and z = T − (3 − A − y). Then 0 ≤ a ≤ A, 0 ≤ y ≤ 4a, |T − m| ≤ y and z ≥ 0. The exact common Haar budget is

25 E[F] = (50/3)a² − (25/24)y² − (5/6)Δ, with F = 2e₂ − 4T + 6.

It is bounded above by B(y) = (25/24)((4A)² − y²).
The exchange uses same-pencil matching singular frames and two orthogonal rank-drop directions in the common four-dimensional perpendicular coefficient space whenever the guards require them. Delete one occurrence of the marked square u even at a tie.

## Exact comparisons

- At y = 3/10 and z = 59671/10⁶, hence T* = 2617671/10⁶, the exchange excludes the closed panel u = x₄ ∈ [14499/50000, 73/250] and f ∈ [799/200000, 9/1000]. The cap and T* − 2 − u − f > u > f identify the fourth index. The replay checks 62 closed rectangles, the seams and their common refinement, all 62 variable-endpoint rank checks, and maximum depth 21. After the 1/100000 debit its minimum directed reserve is 238268/10¹². Its largest determinant ceiling is −7271527/10¹².
- When the exact trace level occurs, the perpendicular variational estimate gives λ₂(Hᵢ) > 13721/5000, with squared gap 8188341/10¹². In the unique lowest-eigenline chart the trace level is a point or an ellipsoid homeomorphic to S⁷. The squared overlap bound with that eigenline is 126529/186200. The component argument uses continuity of x₄ on the projective common level.
- Complex Haar latitude moments 1, 1/5, 1/15 give 25 E[F] = F(w) + 24q_F(1/6). Multi-affine interpolation gives F ≥ (6/5)e₄. Phase Parseval on the fourth exterior power supplies the constant term e₄/45. For c = 811/2500, d = 799/200000, x₄ ≥ c and f ≥ d, the spectrum p(T) = (1, T − 1 − 2c − d, c, c, d) majorizes x when T ∈ [395439/200000, 530559/200000]. The packed score F(p(T)) + e₄(p(T))/45 is affine with slope −38925252835921/56250000000000. Its margin at (T*, 3/10) is 275526147240767/4687500000000000000. The worst corner on closed y ∈ [299971/10⁶, 71/125], z ∈ [0, 597/10000] has margin 911472804673/1757812500000000000. Thus x₄ < 811/2500 there for every f ≥ 799/200000. At y = 3/10 the uniform-budget threshold is T < 20379362366005009839/7785050567184200000, equivalently z < 465203015147826239/7785050567184200000, within the trace branch and 0 ≤ z ≤ A. Equality is attained by the ordered scalar majorizer for that comparison. Realization by a trial pencil is open.
- Retaining the first derivative of the fourth exterior power adds ∑ₐ ‖d(Λ⁴)_D[Aₐ]‖²_F/36, with D = P(w) diagonal in matching frames and Aₐ = P(vₐ) for an orthonormal basis of w⊥. The matrix-leg transport uses x₁ ≥ 2x₃ and y > 0. The box proof verifies those guards with a packed-spectrum comparison and uses C ≤ 4. For closed y ∈ [1499/5000, 1501/5000] and T ∈ [2617471, 2617871]/10⁶, it gives x₄ < 319/1000 on f ∈ [799/200000, 9/1000] and x₄ < 161/500 on f ∈ [0, 9/1000]. Their exact positive margins are 928172386131323341/1800000000000000000000 and 16420592221/11250000000000. The replay checks 100 minor derivatives, 50 on the f = 0 face. At the exact central (y,z), each nonempty common-level component in the original fifth-square band lies in x₄ < 14499/50000 or 73/250 < x₄ < 319/1000.
- The incidence calculation covers f ∈ [799/200000, 3/100] at the exact trace and spread and on the same fourth-square mark interval. With δ = 2 − x₁ − x₂, the packed defect forces δ < 41/1000. The incidence test excludes δ ≤ 3/1000. The deficit and mass comparisons each use 96 closed intervals, at s = 128/125 and s = 111/100 respectively. The strict bounds include N < 31/4, L > 98/25 and L_V > 19/5 for cross mass, total within-block mass and the three-dimensional block mass. The full-cap controls and the skew tensor are below trial. The latter has trace 77/8 at y = 3/10 and x₅ = 0 along its exhibited mark path.

## Scope

The common-level comparison constrains directions sharing the stated trace and fifth squared singular value. The fourth-square ceilings hold at the listed parameters. The existence of a compatible marked direction and the full trial exclusion remain open. [Published strict upper bound below 14.30](../full-spread-1430/README.md) · [Earlier lower panel](../lower-panel-1429/README.md)
