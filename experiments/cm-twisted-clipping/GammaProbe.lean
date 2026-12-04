import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.MeasureTheory.Function.LocallyIntegrable
import Mathlib.Tactic

open Complex

noncomputable def windingCoefficientProbe (q : ℝ) (twist : ℂ) : ℂ :=
  ((q : ℂ) * twist) / (1 - (q : ℂ) * twist)

private theorem windingCoefficientProbe_re (q : ℝ) {twist : ℂ}
    (unit_twist : ‖twist‖ = 1) :
    (windingCoefficientProbe q twist).re =
      q * (twist.re - q) / Complex.normSq (1 - (q : ℂ) * twist) := by
  have norms : twist.re * twist.re + twist.im * twist.im = 1 := by
    rw [← Complex.normSq_apply, Complex.normSq_eq_norm_sq, unit_twist]
    norm_num
  unfold windingCoefficientProbe
  rw [Complex.div_re]
  simp only [mul_re, mul_im, ofReal_re, ofReal_im, sub_re, sub_im, one_re, one_im]
  rw [← add_div]
  apply congrArg (fun numerator : ℝ => numerator / Complex.normSq (1 - (q : ℂ) * twist))
  linear_combination -q^2 * norms

theorem windingCoefficientProbe_nonneg_iff {q : ℝ} {twist : ℂ}
    (q_pos : 0 < q) (q_lt_one : q < 1) (unit_twist : ‖twist‖ = 1) :
    0 ≤ (windingCoefficientProbe q twist).re ↔ q ≤ twist.re := by
  have denom_ne : 1 - (q : ℂ) * twist ≠ 0 := by
    intro h
    have eq := sub_eq_zero.mp h
    have norm_eq := congrArg norm eq
    simp [unit_twist, abs_of_pos q_pos] at norm_eq
    linarith
  have denom_pos := Complex.normSq_pos.mpr denom_ne
  rw [windingCoefficientProbe_re q unit_twist,
    le_div_iff₀ denom_pos, zero_mul, mul_nonneg_iff_of_pos_left q_pos, sub_nonneg]

theorem windingImagePairProbe {a length difference : ℝ}
    (a_pos : 0 < a) (length_pos : 0 < length) (hlo : -length ≤ difference)
    (hhi : difference ≤ length) (twist : ℂ) (unit_twist : ‖twist‖ = 1) :
    let q := Real.exp (-a * length)
    HasSum (fun n : ℕ =>
       twist ^ (n + 1) *
         (↑(Real.exp (-a * |difference + ((n : ℝ) + 1) * length|)) : ℂ) +
       (star twist) ^ (n + 1) *
         (↑(Real.exp (-a * |difference - ((n : ℝ) + 1) * length|)) : ℂ))
      ((↑(Real.exp (-a * difference)) : ℂ) * windingCoefficientProbe q twist +
        (↑(Real.exp (a * difference)) : ℂ) * star (windingCoefficientProbe q twist)) := by
  dsimp
  set q := Real.exp (-a * length)
  have q_pos : 0 < q := Real.exp_pos _
  have q_lt_one : q < 1 :=
    (Real.exp_lt_one_iff).mpr (mul_neg_of_neg_of_pos (neg_neg_of_pos a_pos) length_pos)
  have geom_pos : ‖(q : ℂ) * twist‖ < 1 := by
    simpa [norm_mul, unit_twist, abs_of_pos q_pos] using q_lt_one
  have geom_neg : ‖(q : ℂ) * star twist‖ < 1 := by
    simpa [norm_mul, unit_twist, abs_of_pos q_pos] using q_lt_one
  have hpos := (hasSum_geometric_of_norm_lt_one geom_pos).mul_left
    ((↑(Real.exp (-a * difference)) : ℂ) * ((q : ℂ) * twist))
  have hneg := (hasSum_geometric_of_norm_lt_one geom_neg).mul_left
    ((↑(Real.exp (a * difference)) : ℂ) * ((q : ℂ) * star twist))
  have limit_pos :
      (↑(Real.exp (-a * difference)) : ℂ) * ((q : ℂ) * twist) *
          (1 - (q : ℂ) * twist)⁻¹ =
        (↑(Real.exp (-a * difference)) : ℂ) * windingCoefficientProbe q twist := by
    rw [windingCoefficientProbe, div_eq_mul_inv, mul_assoc]
  have limit_neg :
      (↑(Real.exp (a * difference)) : ℂ) * ((q : ℂ) * star twist) *
          (1 - (q : ℂ) * star twist)⁻¹ =
        (↑(Real.exp (a * difference)) : ℂ) * star (windingCoefficientProbe q twist) := by
    simp [windingCoefficientProbe, div_eq_mul_inv, mul_assoc]
  rw [limit_pos] at hpos
  rw [limit_neg] at hneg
  apply (hpos.add hneg).congr
  intro indexes
  apply Finset.sum_congr rfl
  intro n hn
  have nonnegative_index : 0 ≤ (n : ℝ) := Nat.cast_nonneg _
  have indexed_length : length ≤ ((n : ℝ) + 1) * length := by nlinarith
  have forward_sign : 0 ≤ difference + ((n : ℝ) + 1) * length := by linarith
  have backward_sign : difference - ((n : ℝ) + 1) * length ≤ 0 := by linarith
  have forward_factor :
      -a * (difference + ((n : ℝ) + 1) * length) =
        -a * difference + ((n : ℝ) + 1) * (-a * length) := by ring
  have backward_factor :
      -a * -(difference - ((n : ℝ) + 1) * length) =
        a * difference + ((n : ℝ) + 1) * (-a * length) := by ring
  dsimp
  rw [abs_of_nonneg forward_sign, abs_of_nonpos backward_sign, forward_factor, backward_factor]
  have exponential_power :
      Real.exp (((n : ℝ) + 1) * (-a * length)) = q ^ (n + 1) := by
    rw [← Nat.cast_succ, Real.exp_nat_mul]
  simp only [Real.exp_add, exponential_power, Complex.ofReal_mul, Complex.ofReal_pow, mul_pow,
    pow_succ]
  ring

#print axioms windingCoefficientProbe_nonneg_iff
#print axioms windingImagePairProbe

theorem windingMomentPairProbe {coefficient moment reflectedMoment : ℂ}
    {parity : ℝ} (reflected : reflectedMoment = (parity : ℂ) * moment) :
    (coefficient * star moment * reflectedMoment +
      star coefficient * star reflectedMoment * moment).re =
      2 * parity * coefficient.re * Complex.normSq moment := by
  rw [reflected]
  simp only [Complex.star_def, map_mul, Complex.conj_ofReal, Complex.conj_re, Complex.conj_im,
    Complex.add_re, Complex.mul_re, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im,
    Complex.normSq_apply]
  ring

theorem windingMomentPairNonnegativeProbe {q : ℝ} {twist moment reflectedMoment : ℂ}
    (q_pos : 0 < q) (q_lt_one : q < 1) (unit_twist : ‖twist‖ = 1)
    {parity : ℝ} (reflected : reflectedMoment = (parity : ℂ) * moment)
    (allowed : 0 ≤ parity * (twist.re - q)) :
    0 ≤ (windingCoefficientProbe q twist * star moment * reflectedMoment +
      star (windingCoefficientProbe q twist) * star reflectedMoment * moment).re := by
  have denom_ne : 1 - (q : ℂ) * twist ≠ 0 := by
    intro zero
    have eq := sub_eq_zero.mp zero
    have norm_eq := congrArg norm eq
    simp [unit_twist, abs_of_pos q_pos] at norm_eq
    linarith
  have denom_pos : 0 < Complex.normSq (1 - (q : ℂ) * twist) := Complex.normSq_pos.mpr denom_ne
  rw [windingMomentPairProbe reflected, windingCoefficientProbe_re q unit_twist]
  have scaled :
      2 * parity * (q * (twist.re - q) / Complex.normSq (1 - (q : ℂ) * twist)) =
        (2 * q) * (parity * (twist.re - q)) / Complex.normSq (1 - (q : ℂ) * twist) := by ring
  rw [scaled]
  exact mul_nonneg (div_nonneg (mul_nonneg (by positivity) allowed) denom_pos.le)
    (Complex.normSq_nonneg _)

#print axioms windingMomentPairNonnegativeProbe

noncomputable def exponentialMomentProbe (radius exponent : ℝ) (f : ℝ → ℂ) : ℂ :=
  ∫ x : ℝ in -radius..radius, (↑(Real.exp (exponent * x)) : ℂ) * f x

theorem exponentialMomentProbe_reflect {radius exponent parity : ℝ} {f : ℝ → ℂ}
    (pointwiseReflection : ∀ x, f (-x) = (parity : ℂ) * f x) :
    exponentialMomentProbe radius (-exponent) f =
      (parity : ℂ) * exponentialMomentProbe radius exponent f := by
  unfold exponentialMomentProbe
  have change_variables := intervalIntegral.integral_comp_neg
    (f := fun x : ℝ => (↑(Real.exp ((-exponent) * x)) : ℂ) * f x)
    (a := -radius) (b := radius)
  rw [neg_neg] at change_variables
  rw [← change_variables]
  have integrand (x : ℝ) :
      (↑(Real.exp ((-exponent) * (-x))) : ℂ) * f (-x) =
      (parity : ℂ) * ((↑(Real.exp (exponent * x)) : ℂ) * f x) := by
    rw [neg_mul_neg, pointwiseReflection]
    ring
  simp_rw [integrand, intervalIntegral.integral_const_mul]

theorem windingMomentReflectionProbe {radius exponent q parity : ℝ}
    {f : ℝ → ℂ} {twist : ℂ}
    (q_pos : 0 < q) (q_lt_one : q < 1) (unit_twist : ‖twist‖ = 1)
    (pointwiseReflection : ∀ x, f (-x) = (parity : ℂ) * f x)
    (allowed : 0 ≤ parity * (twist.re - q)) :
    0 ≤ (windingCoefficientProbe q twist * star (exponentialMomentProbe radius exponent f) *
        exponentialMomentProbe radius (-exponent) f +
      star (windingCoefficientProbe q twist) *
        star (exponentialMomentProbe radius (-exponent) f) *
        exponentialMomentProbe radius exponent f).re :=
  windingMomentPairNonnegativeProbe q_pos q_lt_one unit_twist
    (exponentialMomentProbe_reflect pointwiseReflection) allowed

#print axioms windingMomentReflectionProbe

open MeasureTheory

private theorem exponentialMomentProbe_star {radius exponent : ℝ} (nonnegative_radius : 0 ≤ radius)
    (f : ℝ → ℂ) :
    (∫ x : ℝ in -radius..radius, (↑(Real.exp (exponent * x)) : ℂ) * star (f x)) =
      star (exponentialMomentProbe radius exponent f) := by
  have ordered : -radius ≤ radius := by linarith
  unfold exponentialMomentProbe
  simp_rw [intervalIntegral.integral_of_le ordered]
  calc
    _ = ∫ x in Set.Ioc (-radius) radius,
      star ((↑(Real.exp (exponent * x)) : ℂ) * f x) := by
      simp only [Complex.star_def, map_mul, Complex.conj_ofReal]
    _ = _ := by simpa only [Complex.star_def] using
      (integral_conj (f := fun x : ℝ => (↑(Real.exp (exponent * x)) : ℂ) * f x)
        (μ := volume.restrict (Set.Ioc (-radius) radius)))

theorem windingIntegralPairL1Probe {radius exponent : ℝ} (nonnegative_radius : 0 ≤ radius)
    (coefficient : ℂ) {f : ℝ → ℂ} (integrable_test : IntervalIntegrable f volume (-radius) radius) :
    (∫ x : ℝ in -radius..radius, star (f x) *
      (∫ y : ℝ in -radius..radius,
        (coefficient * (↑(Real.exp (exponent * (x - y))) : ℂ) +
          star coefficient * (↑(Real.exp ((-exponent) * (x - y))) : ℂ)) * f y)) =
      coefficient * star (exponentialMomentProbe radius exponent f) *
          exponentialMomentProbe radius (-exponent) f +
        star coefficient * star (exponentialMomentProbe radius (-exponent) f) *
          exponentialMomentProbe radius exponent f := by
  let up : ℝ → ℂ := fun x => (↑(Real.exp (exponent * x)) : ℂ)
  let down : ℝ → ℂ := fun x => (↑(Real.exp ((-exponent) * x)) : ℂ)
  have upContinuous : Continuous up := by dsimp [up]; fun_prop
  have downContinuous : Continuous down := by dsimp [down]; fun_prop
  have ordered : -radius ≤ radius := by linarith
  have integrate_weight {w g : ℝ → ℂ} (hw : Continuous w)
      (hg : IntervalIntegrable g volume (-radius) radius) :
      IntervalIntegrable (fun x => w x * g x) volume (-radius) radius := by
    rw [intervalIntegrable_iff_integrableOn_Ioc_of_le ordered] at hg ⊢
    exact hg.continuousOn_mul_of_subset hw.continuousOn isCompact_Icc
      measurableSet_Ioc Set.Ioc_subset_Icc_self
  have inner_integral (x : ℝ) :
      (∫ y : ℝ in -radius..radius,
        (coefficient * (↑(Real.exp (exponent * (x - y))) : ℂ) +
          star coefficient * (↑(Real.exp ((-exponent) * (x - y))) : ℂ)) * f y) =
        coefficient * up x * exponentialMomentProbe radius (-exponent) f +
          star coefficient * down x * exponentialMomentProbe radius exponent f := by
    have pointwise (y : ℝ) :
        (coefficient * (↑(Real.exp (exponent * (x - y))) : ℂ) +
          star coefficient * (↑(Real.exp ((-exponent) * (x - y))) : ℂ)) * f y =
        coefficient * up x * (down y * f y) +
          star coefficient * down x * (up y * f y) := by
      have h₁ : exponent * (x - y) = exponent * x + (-exponent) * y := by ring
      have h₂ : (-exponent) * (x - y) = (-exponent) * x + exponent * y := by ring
      rw [h₁, h₂]
      simp only [Real.exp_add, Complex.ofReal_mul, up, down]
      ring
    simp_rw [pointwise]
    rw [intervalIntegral.integral_add, intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const_mul]
    · rfl
    · exact (integrate_weight downContinuous integrable_test).const_mul _
    · exact (integrate_weight upContinuous integrable_test).const_mul _
  simp_rw [inner_integral]
  have outer (x : ℝ) :
      star (f x) * (coefficient * up x * exponentialMomentProbe radius (-exponent) f +
        star coefficient * down x * exponentialMomentProbe radius exponent f) =
      coefficient * (up x * star (f x)) * exponentialMomentProbe radius (-exponent) f +
        star coefficient * (down x * star (f x)) * exponentialMomentProbe radius exponent f := by ring
  simp_rw [outer]
  have starIntegrable : IntervalIntegrable (fun x => star (f x)) volume (-radius) radius := by
    rw [intervalIntegrable_iff_integrableOn_Ioc_of_le ordered] at integrable_test ⊢
    exact (Complex.conjCLE.toContinuousLinearMap.integrable_comp integrable_test : _)
  rw [intervalIntegral.integral_add, intervalIntegral.integral_mul_const,
    intervalIntegral.integral_mul_const, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul,
    exponentialMomentProbe_star nonnegative_radius,
    exponentialMomentProbe_star nonnegative_radius]
  · exact (((integrate_weight upContinuous starIntegrable).const_mul _).mul_const _)
  · exact (((integrate_weight downContinuous starIntegrable).const_mul _).mul_const _)

#print axioms windingIntegralPairL1Probe

theorem windingIntegralPairProbe {radius exponent : ℝ} (nonnegative_radius : 0 ≤ radius)
    (coefficient : ℂ) {f : ℝ → ℂ} (continuous_test : Continuous f) :
    (∫ x : ℝ in -radius..radius, star (f x) *
      (∫ y : ℝ in -radius..radius,
        (coefficient * (↑(Real.exp (exponent * (x - y))) : ℂ) +
          star coefficient * (↑(Real.exp ((-exponent) * (x - y))) : ℂ)) * f y)) =
      coefficient * star (exponentialMomentProbe radius exponent f) *
          exponentialMomentProbe radius (-exponent) f +
        star coefficient * star (exponentialMomentProbe radius (-exponent) f) *
          exponentialMomentProbe radius exponent f :=
  windingIntegralPairL1Probe nonnegative_radius coefficient
    (continuous_test.intervalIntegrable _ _)

#print axioms windingIntegralPairProbe

theorem windingKernelIntegralNonnegativeL1Probe {radius exponent q parity : ℝ}
    (nonnegative_radius : 0 ≤ radius) {f : ℝ → ℂ} (integrable_test : IntervalIntegrable f volume (-radius) radius)
    {twist : ℂ} (q_pos : 0 < q) (q_lt_one : q < 1) (unit_twist : ‖twist‖ = 1)
    (pointwiseReflection : ∀ x, f (-x) = (parity : ℂ) * f x)
    (allowed : 0 ≤ parity * (twist.re - q)) :
    0 ≤ (∫ x : ℝ in -radius..radius, star (f x) *
      (∫ y : ℝ in -radius..radius,
        (windingCoefficientProbe q twist * (↑(Real.exp (exponent * (x - y))) : ℂ) +
          star (windingCoefficientProbe q twist) *
            (↑(Real.exp ((-exponent) * (x - y))) : ℂ)) * f y)).re := by
  rw [windingIntegralPairL1Probe nonnegative_radius _ integrable_test]
  exact windingMomentReflectionProbe q_pos q_lt_one unit_twist pointwiseReflection allowed

#print axioms windingKernelIntegralNonnegativeL1Probe

theorem windingKernelIntegralNonnegativeProbe {radius exponent q parity : ℝ}
    (nonnegative_radius : 0 ≤ radius) {f : ℝ → ℂ} (continuous_test : Continuous f)
    {twist : ℂ} (q_pos : 0 < q) (q_lt_one : q < 1) (unit_twist : ‖twist‖ = 1)
    (pointwiseReflection : ∀ x, f (-x) = (parity : ℂ) * f x)
    (allowed : 0 ≤ parity * (twist.re - q)) :
    0 ≤ (∫ x : ℝ in -radius..radius, star (f x) *
      (∫ y : ℝ in -radius..radius,
        (windingCoefficientProbe q twist * (↑(Real.exp (exponent * (x - y))) : ℂ) +
          star (windingCoefficientProbe q twist) *
            (↑(Real.exp ((-exponent) * (x - y))) : ℂ)) * f y)).re :=
  windingKernelIntegralNonnegativeL1Probe nonnegative_radius
    (continuous_test.intervalIntegrable _ _) q_pos q_lt_one unit_twist pointwiseReflection allowed

#print axioms windingKernelIntegralNonnegativeProbe
