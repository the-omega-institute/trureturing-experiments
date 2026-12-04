import GammaProbe
import EndpointHankelProbe
import WeightedHankelProbe

/-!
# Integrated Gamma correction on square-integrable interval tests

Reflection is imposed almost everywhere on the zero extension. Each regular
image term is integrated directly on the interval. Its sum is bounded by the
positive half-line Hankel form after passing to endpoint coordinates.
-/

open MeasureTheory Set
open D5.S3.Weil.ZetaGamma.FormCore.PositiveHankelL2

private theorem intervalMoment_reflection_ae {radius exponent parity : ℝ} (hr : 0 ≤ radius)
    {f : ℝ → ℂ} (reflection : ∀ᵐ x ∂volume, f (-x) = (parity : ℂ) * f x) :
    exponentialMomentProbe radius (-exponent) f =
      (parity : ℂ) * exponentialMomentProbe radius exponent f := by
  unfold exponentialMomentProbe
  have change_variables := intervalIntegral.integral_comp_neg
    (f := fun x : ℝ => (↑(Real.exp ((-exponent) * x)) : ℂ) * f x)
    (a := -radius) (b := radius)
  rw [neg_neg] at change_variables
  rw [← change_variables, ← intervalIntegral.integral_const_mul]
  have ordered : -radius ≤ radius := by linarith
  simp only [intervalIntegral.integral_of_le ordered]
  apply integral_congr_ae
  filter_upwards [ae_restrict_of_ae reflection (s := Ioc (-radius) radius)] with x h
  rw [neg_mul_neg, h]
  ring

private theorem imageTerm_re_eq {radius : ℝ} (hr : 0 < radius) (sign : ℝ)
    (f : ℝ → ℂ) (hf : MemLp f 2 volume)
    (reflection : ∀ᵐ x ∂volume, f (-x) = (sign : ℂ) * f x) (n : ℕ) :
    let a : ℝ := 1 / 2 + n
    let q := Real.exp (-a * (2 * radius))
    let c := windingCoefficientProbe q (sign : ℂ)
    (∫ x : ℝ in -radius..radius, star (f x) * (∫ y : ℝ in -radius..radius,
      (c * (Real.exp (a * (x - y)) : ℂ) +
        star c * (Real.exp ((-a) * (x - y)) : ℂ)) * f y)).re =
      intervalImageMoment radius sign f n := by
  dsimp only
  have ordered : -radius ≤ radius := by linarith
  have hfInterval : IntervalIntegrable f volume (-radius) radius := by
    rw [intervalIntegrable_iff_integrableOn_Ioc_of_le ordered]
    exact MemLp.integrable (by norm_num : (1 : ENNReal) ≤ 2) (hf.restrict _)
  rw [windingIntegralPairL1Probe hr.le _ hfInterval,
    windingMomentPairProbe (intervalMoment_reflection_ae hr.le reflection)]
  simp only [intervalImageMoment, exponentialMomentProbe, windingCoefficientProbe,
    ← Complex.ofReal_mul, ← Complex.ofReal_one, ← Complex.ofReal_sub, ← Complex.ofReal_div,
    Complex.ofReal_re]

theorem intervalImageIntegrals_hankel_bounds {radius : ℝ} (hr : 0 < radius)
    (sign : ℝ) (hsign : sign = 1 ∨ sign = -1) (f : ℝ → ℂ)
    (hf : MemLp f 2 volume) (support : ∀ x ∉ Ioo (-radius) radius, f x = 0)
    (reflection : ∀ᵐ x ∂volume, f (-x) = (sign : ℂ) * f x) :
    let H := (actualHankel (1 / 2) (fun u : ℝ => f (radius - u))).re
    let terms (n : ℕ) :=
      let a : ℝ := 1 / 2 + n
      let q := Real.exp (-a * (2 * radius))
      let c := windingCoefficientProbe q (sign : ℂ)
      (∫ x : ℝ in -radius..radius, star (f x) * (∫ y : ℝ in -radius..radius,
        (c * (Real.exp (a * (x - y)) : ℂ) +
          star c * (Real.exp ((-a) * (x - y)) : ℂ)) * f y)).re
    Summable terms ∧
      (2 / (1 + Real.exp (-radius))) * H ≤ ∑' n, terms n ∧
      (∑' n, terms n) ≤ (2 / (1 - Real.exp (-radius))) * H := by
  dsimp only
  simp_rw [imageTerm_re_eq hr sign f hf reflection]
  obtain ⟨hps, hms, hp₁, hp₂, hm₁, hm₂⟩ :=
    intervalImageMoments_hankel_bounds hr f hf support
  let H := (actualHankel (1 / 2) (fun u : ℝ => f (radius - u))).re
  have Hnonnegative : 0 ≤ H := by
    have h := (measurePreserving_add_left (volume : Measure ℝ) radius).comp
      (Measure.measurePreserving_neg (volume : Measure ℝ))
    have hw : MemLp (fun u : ℝ => f (radius - u)) 2 halfline := by
      simpa only [Function.comp_def, sub_eq_add_neg] using
        (hf.comp_measurePreserving h).restrict (Ioi (0 : ℝ))
    exact (positive_hankel_actual_l2_domain (k := 1 / 2) le_rfl _ hw).2.2.2.2.2.2.1
  have expPos := Real.exp_pos (-radius)
  have expLtOne := Real.exp_lt_one_iff.mpr (show -radius < 0 by linarith)
  have lowerScalar : 2 / (1 + Real.exp (-radius)) ≤ 2 := by
    exact (div_le_iff₀ (by linarith)).mpr (by linarith)
  have upperScalar : 2 ≤ 2 / (1 - Real.exp (-radius)) := by
    exact (le_div_iff₀ (by linarith)).mpr (by linarith)
  rcases hsign with rfl | rfl
  · exact ⟨hps, (mul_le_mul_of_nonneg_right lowerScalar Hnonnegative).trans hp₁, hp₂⟩
  · exact ⟨hms, hm₁, hm₂.trans (mul_le_mul_of_nonneg_right upperScalar Hnonnegative)⟩

#print axioms intervalImageIntegrals_hankel_bounds

theorem matchedIntervalImageSum_eq_weightedHankel {radius : ℝ} (hr : 0 < radius)
    (sign : ℝ) (hsign : sign = 1 ∨ sign = -1) (f : ℝ → ℂ)
    (hf : MemLp f 2 volume) (supported : ∀ x ∉ Ioo (-radius) radius, f x = 0)
    (reflection : ∀ᵐ x ∂volume, f (-x) = (sign : ℂ) * f x) :
    let u (s : ℝ) := f (radius - s)
    let w (n : ℕ) := 2 / (1 - sign * Real.exp (-((1 / 2 : ℝ) + n) * (2 * radius)))
    let K (t : ℝ) := ∑' n : ℕ, w n * Real.exp (-((1 / 2 : ℝ) + n) * t)
    let F (z : ℝ × ℝ) : ℂ := (K (z.1 + z.2) : ℂ) * (star (u z.1) * u z.2)
    Integrable F (halfline.prod halfline) ∧
      (∫ z : ℝ × ℝ, F z ∂halfline.prod halfline).re =
      ∑' n : ℕ,
        let a : ℝ := 1 / 2 + n
        let q := Real.exp (-a * (2 * radius))
        let c := windingCoefficientProbe q (sign : ℂ)
        (∫ x : ℝ in -radius..radius, star (f x) * (∫ y : ℝ in -radius..radius,
          (c * (Real.exp (a * (x - y)) : ℂ) +
            star c * (Real.exp ((-a) * (x - y)) : ℂ)) * f y)).re := by
  dsimp only
  let u (s : ℝ) := f (radius - s)
  let w (n : ℕ) := 2 / (1 - sign * Real.exp (-((1 / 2 : ℝ) + n) * (2 * radius)))
  have hu : MemLp u 2 halfline := by
    have h := (measurePreserving_add_left (volume : Measure ℝ) radius).comp
      (Measure.measurePreserving_neg (volume : Measure ℝ))
    simpa only [u, Function.comp_def, sub_eq_add_neg] using
      (hf.comp_measurePreserving h).restrict (Ioi (0 : ℝ))
  have hsignAbs : |sign| = 1 := by rcases hsign with rfl | rfl <;> norm_num
  have hsignSq : sign ^ 2 = 1 := by rcases hsign with rfl | rfl <;> norm_num
  have hw (n : ℕ) : |w n| ≤ 2 / (1 - Real.exp (-radius)) := by
    have hexp : Real.exp (-((1 / 2 : ℝ) + n) * (2 * radius)) ≤ Real.exp (-radius) := by
      apply Real.exp_le_exp.mpr
      nlinarith [mul_nonneg (Nat.cast_nonneg n : (0 : ℝ) ≤ n) hr.le]
    have hq : Real.exp (-radius) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
    have he : sign * Real.exp (-((1 / 2 : ℝ) + n) * (2 * radius)) ≤ Real.exp (-radius) := by
      calc
        _ ≤ |sign| * Real.exp (-((1 / 2 : ℝ) + n) * (2 * radius)) :=
          mul_le_mul_of_nonneg_right (le_abs_self _) (Real.exp_pos _).le
        _ ≤ _ := by simpa only [hsignAbs, one_mul] using hexp
    have hd : 0 < 1 - sign * Real.exp (-((1 / 2 : ℝ) + n) * (2 * radius)) := by linarith
    dsimp [w]
    rw [abs_of_pos (div_pos (by norm_num) hd)]
    exact div_le_div_of_nonneg_left (by norm_num) (by linarith) (by linarith)
  obtain ⟨hi, hsum⟩ := weightedHankel_integral_hasSum w hw u hu
  refine ⟨hi, ?_⟩
  have hm := Complex.reCLM.hasSum hsum
  simp only [Complex.reCLM_apply, Complex.ofReal_re] at hm
  rw [← hm.tsum_eq]
  apply tsum_congr
  intro n
  rw [imageTerm_re_eq hr sign f hf reflection n]
  exact weightedImageMoment_eq hr.le sign hsignSq f supported n

#print axioms matchedIntervalImageSum_eq_weightedHankel
