import Mathlib.Analysis.InnerProductSpace.l2Space
import Mathlib.Tactic

open scoped InnerProductSpace
open ENNReal

variable {ι : Type*} {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]

private theorem diagonal_inner_energy (basis : HilbertBasis ι ℂ H) (operator : H →L[ℂ] H)
    (weight : ι → ℝ) (diagonal : ∀ i, operator (basis i) = (weight i : ℂ) • basis i)
    (u : H) : HasSum (fun i => weight i * Complex.normSq (basis.repr u i))
      (inner ℂ u (operator u)).re := by
  have h := (innerSL ℂ u).hasSum (operator.hasSum (basis.hasSum_repr u))
  have hr := Complex.reCLM.hasSum h
  apply hr.congr
  intro indices
  apply Finset.sum_congr rfl
  intro i hi
  simp only [Complex.reCLM_apply, innerSL_apply_apply, map_smul, diagonal]
  rw [← @inner_conj_symm ℂ H _ _ _ u (basis i), ← basis.repr_apply_apply]
  generalize basis.repr u i = z
  change (z * ((weight i : ℂ) * (starRingEnd ℂ) z)).re = _
  rw [show z * ((weight i : ℂ) * (starRingEnd ℂ) z) =
    (weight i : ℂ) * ((starRingEnd ℂ) z * z) by ring, ← Complex.normSq_eq_conj_mul_self,
    ← Complex.ofReal_mul, Complex.ofReal_re]

/-- A family of bounded operators diagonal in one Hilbert basis with nonnegative
eigenvalues has an extended total form obtained by summing each eigenvalue down
its column. The extended sum retains vectors of infinite total energy. -/
theorem diagonal_operator_extended_energy {J : Type*} (basis : HilbertBasis ι ℂ H)
    (operator : J → H →L[ℂ] H) (weight : J → ι → ℝ)
    (nonnegative : ∀ j i, 0 ≤ weight j i)
    (diagonal : ∀ j i, operator j (basis i) = (weight j i : ℂ) • basis i)
    (u : H) :
    (∑' j, ENNReal.ofReal (inner ℂ u (operator j u)).re) =
      ∑' i, (∑' j, ENNReal.ofReal (weight j i)) *
        ENNReal.ofReal (Complex.normSq (basis.repr u i)) := by
  have h (j : J) := diagonal_inner_energy basis (operator j) (weight j) (diagonal j) u
  calc
    _ = ∑' j, ∑' i, ENNReal.ofReal (weight j i * Complex.normSq (basis.repr u i)) := by
      apply tsum_congr
      intro j
      rw [← (h j).tsum_eq, ENNReal.ofReal_tsum_of_nonneg
        (fun i => mul_nonneg (nonnegative j i) (Complex.normSq_nonneg _)) (h j).summable]
    _ = ∑' i, ∑' j, ENNReal.ofReal (weight j i * Complex.normSq (basis.repr u i)) :=
      ENNReal.tsum_comm
    _ = _ := by
      apply tsum_congr
      intro i
      simp only [ENNReal.ofReal_mul (nonnegative _ _), ENNReal.tsum_mul_right]

#print axioms diagonal_operator_extended_energy
