# Frozen Lean signatures for §13.2

Upstream `origin/dev` resolved to [3c35631b30f7c893a4fd38e99e200d71579d6b22](https://github.com/the-omega-institute/trureturing/tree/3c35631b30f7c893a4fd38e99e200d71579d6b22). The frozen JSON records identify each declaration as a theorem. The signatures below come directly from the Lean source at that commit.

## `D5/S3/Quantum/Entanglement/BellPureStateMixedMarginal.lean.bell_pure_state_has_maximally_mixed_marginal`

[Lean source](https://github.com/the-omega-institute/trureturing/blob/3c35631b30f7c893a4fd38e99e200d71579d6b22/D5/S3/Quantum/Entanglement/BellPureStateMixedMarginal.lean) · [Frozen record](https://github.com/the-omega-institute/trureturing/blob/3c35631b30f7c893a4fd38e99e200d71579d6b22/Golden/Frozen/state/D5/S3/Quantum/Entanglement/BellPureStateMixedMarginal.lean.json)

```json
{
  "statement_id": "sha256:9ef86e623a3b8a4bfc44f4e69b1ec7aa2509d172ceba176d20ab2ba40581a844",
  "declaration": {
    "declaration_name_key": "ns(ns(ns(ns(ns(ns(n0,2:D5),2:S3),7:Quantum),12:Entanglement),26:BellPureStateMixedMarginal),44:bell_pure_state_has_maximally_mixed_marginal)",
    "kind": "theorem"
  }
}
```

```lean
theorem bell_pure_state_has_maximally_mixed_marginal :
    star bellVector ⬝ᵥ bellVector = 1 /\
      bellDensity.PosSemidef /\
      Matrix.trace bellDensity = 1 /\
      Matrix.rank bellDensity = 1 /\
      bellDensity * bellDensity = bellDensity /\
      traceEnvironment bellDensity = (1 / 2 : Complex) • (1 : QubitMatrix) /\
      Not (traceEnvironment bellDensity * traceEnvironment bellDensity =
        traceEnvironment bellDensity)
```

## `D5/S3/Quantum/Entanglement/PartialTransposeSaturation/Classification.lean.result`

[Lean source](https://github.com/the-omega-institute/trureturing/blob/3c35631b30f7c893a4fd38e99e200d71579d6b22/D5/S3/Quantum/Entanglement/PartialTransposeSaturation/Classification.lean) · [Frozen record](https://github.com/the-omega-institute/trureturing/blob/3c35631b30f7c893a4fd38e99e200d71579d6b22/Golden/Frozen/state/D5/S3/Quantum/Entanglement/PartialTransposeSaturation/Classification.lean.json)

```json
{
  "statement_id": "sha256:f1c84f5114a4fbf5bb0f96821cf9a0c6a41b526618660d5e0c8158897fe58e93",
  "declaration": {
    "declaration_name_key": "ns(ns(ns(ns(ns(ns(n0,2:D5),2:S3),7:Quantum),12:Entanglement),26:PartialTransposeSaturation),6:result)",
    "kind": "theorem"
  }
}
```

```lean
variable {m₁ n₁ m₂ n₂ : ℕ}

theorem result (A₁ A₂ : Matrix (Fin m₁) (Fin n₁) ℂ)
    (B₁ B₂ : Matrix (Fin m₂) (Fin n₂) ℂ)
    (hA : LinearIndependent ℂ ![A₁, A₂])
    (hB : LinearIndependent ℂ ![B₁, B₂]) :
    (partialTranspose A₁ A₂ B₁ B₂).rank = 2 * (tensorSum A₁ A₂ B₁ B₂).rank ↔
      (vRank A₁ A₂ = 2 * hRank A₁ A₂ ∧ vRank B₁ B₂ = 2 * hRank B₁ B₂) ∨
      (hRank A₁ A₂ = 2 * vRank A₁ A₂ ∧ hRank B₁ B₂ = 2 * vRank B₁ B₂)
```

## `D5/S3/Quantum/Entanglement/LocalMarginalCorrelationBlindSpot.lean.local_marginal_correlation_blind_spot`

[Lean source](https://github.com/the-omega-institute/trureturing/blob/3c35631b30f7c893a4fd38e99e200d71579d6b22/D5/S3/Quantum/Entanglement/LocalMarginalCorrelationBlindSpot.lean) · [Frozen record](https://github.com/the-omega-institute/trureturing/blob/3c35631b30f7c893a4fd38e99e200d71579d6b22/Golden/Frozen/state/D5/S3/Quantum/Entanglement/LocalMarginalCorrelationBlindSpot.lean.json)

```json
{
  "statement_id": "sha256:45ff48fb17ad6bb45927222521fe070e00df96f13247b0a00de51e12049a5bee",
  "declaration": {
    "declaration_name_key": "ns(ns(ns(ns(ns(ns(n0,2:D5),2:S3),7:Quantum),12:Entanglement),33:LocalMarginalCorrelationBlindSpot),37:local_marginal_correlation_blind_spot)",
    "kind": "theorem"
  }
}
```

```lean
theorem local_marginal_correlation_blind_spot
    (m n : Nat) (hm : 1 ≤ m) (hn : 1 ≤ n) (_hproduct : 1 < m * n) :
    localASector m n ⊔ localBSector m n ⊔ correlationSector m n =
        bipartiteTraceZero m n ∧
      Module.finrank ℝ ↥(localASector m n ⊔ localBSector m n) =
        (m ^ 2 - 1) + (n ^ 2 - 1) ∧
      Module.finrank ℝ (correlationSector m n) =
        (m ^ 2 - 1) * (n ^ 2 - 1) ∧
      (Module.finrank ℝ (correlationSector m n) : ℝ) /
          Module.finrank ℝ (bipartiteTraceZero m n) =
        (((m ^ 2 - 1) * (n ^ 2 - 1) : Nat) : ℝ) /
          (((m ^ 2) * (n ^ 2) - 1 : Nat) : ℝ) ∧
      Submodule.IsOrtho (𝕜 := ℝ)
        (localASector m n ⊔ localBSector m n) (correlationSector m n) ∧
      bellDensity.PosSemidef ∧
      Matrix.trace bellDensity = 1 ∧
      Matrix.rank bellDensity = 1 ∧
      classicalCorrelatedDensity.PosSemidef ∧
      Matrix.trace classicalCorrelatedDensity = 1 ∧
      Not (classicalCorrelatedDensity * classicalCorrelatedDensity =
        classicalCorrelatedDensity) ∧
      traceEnvironment bellDensity =
        traceEnvironment classicalCorrelatedDensity ∧
      traceFirstFactor bellDensity =
        traceFirstFactor classicalCorrelatedDensity ∧
      bellDensity ≠ classicalCorrelatedDensity
```

## Hypothesis boundaries

- `BellPureStateMixedMarginal` fixes the vector `bellVector` ($\Phi^+$) and its rank-one projector. The seventh conjunct concerns non-idempotence of the first marginal, obtained by tracing out the second factor. The equality for the other marginal occurs separately in the blind-spot development. The statement quantifies over no arbitrary pure states.
- `Classification.result` has implicit natural rectangular dimensions and requires two linearly independent pairs over $\mathbb C$. Its rank is natural-valued and its first-factor operation is ordinary transpose. It characterizes precisely when the rank equals twice the original rank. The right-to-left implication uses `Sufficiency.sufficient`, which only requires the two block-rank equalities for the same branch.
- `LocalMarginalCorrelationBlindSpot` retains $1\le m$, $1\le n$, and $1<mn$ for the real traceless Hermitian sector statements. Its two density-matrix witnesses are fixed two-qubit matrices. Both traces of the Bell projector and the diagonal classical mixture coincide. The two global matrices differ. The source defines the classical mixture by giving weight $1/2$ to each of $00$ and $11$. The theorem specifies positivity and trace one for both, rank one for the Bell projector, and non-idempotence for the classical mixture.

## Rank formulas read in the proof

- `Sufficiency.lean` defines `tensorSum`, `partialTranspose`, `hRank` and `vRank`. If the second pair satisfies $v_B=2h_B$, the one-sided lemmas give $\operatorname{rank}S=h_Ah_B$ and $\operatorname{rank}S^{T_1}=v_Ah_B$. The dual formulas for $h_B=2v_B$ are $v_Av_B$ and $h_Av_B$.
- `ChainSplitting.lean` and `Decomposition.lean` split shortest chains, account for common zero directions, and reduce both orientations. `Classification.lean` forms additive expansions for $h$, $v$, and every tensor rank, including the dualized rank.
- `Singular.lean` and `Classification.lean` give the block-pair formulas. At positive singular degree $r$, a right block has $(h,v)=(r,r+1)$, and a left block has $(h,v)=(r+1,r)$. Degree zero contributes no rank. Two singular degrees $r,s$ contribute $rs$ to the original rank and $rs+\min(r,s)$ to the transposed rank for matching orientations. Opposite orientations reverse those two ranks. The defect $2\operatorname{rank}S-\operatorname{rank}S^{T_1}$ is additive, is nonnegative blockwise, and vanishes for positive singular degrees exactly at matching degree-one blocks.
- `Regularity.lean` proves equality of the two ranks if one pencil is right-reduced and square. A positive-dimensional regular block has positive tensor rank against an independent second pair, which precludes saturation. Thus the proof obtains saturation by analyzing the decomposition. Concatenation ranks alone are the test for saturation in the terminal signature.
