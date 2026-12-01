import Mathlib.Algebra.Quaternion
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

open scoped Quaternion
noncomputable section

namespace ClockAxisExchange

theorem forward (c s : ℝ) :
    (⟨c, s, 0, 0⟩ : ℍ[ℝ]) * (⟨s, 0, c, 0⟩ : ℍ[ℝ]) =
      ⟨s*c, s^2, c^2, s*c⟩ := by
  rw [QuaternionAlgebra.mk_mul_mk]
  congr 1 <;> ring

theorem reversed (c s : ℝ) :
    (⟨s, 0, c, 0⟩ : ℍ[ℝ]) * (⟨c, s, 0, 0⟩ : ℍ[ℝ]) =
      ⟨s*c, s^2, c^2, -(s*c)⟩ := by
  rw [QuaternionAlgebra.mk_mul_mk]
  congr 1 <;> ring

theorem angleCoordinates (x : ℝ) :
    Real.sin x * Real.cos x = Real.sin (2*x)/2 ∧
      (Real.sin x)^2 = (1 - Real.cos (2*x))/2 ∧
      (Real.cos x)^2 = (1 + Real.cos (2*x))/2 := by
  rw [Real.sin_two_mul, Real.cos_two_mul]
  have h := Real.sin_sq_add_cos_sq x
  constructor
  · ring
  constructor <;> nlinarith

#print axioms forward
#print axioms reversed
#print axioms angleCoordinates
end ClockAxisExchange
