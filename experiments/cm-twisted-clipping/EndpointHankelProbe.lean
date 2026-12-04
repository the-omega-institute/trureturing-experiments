import D5.S3.Weil.ZetaGamma.FormCore.PositiveHankelL2
import Mathlib.Tactic

/-!
# Matched Gamma images on the actual interval

The positive Hankel form controls the complete periodic and antiperiodic
image series of the Gamma kernel. The theorem uses the endpoint coordinates
of a zero-extended, square-integrable interval test.
-/

open MeasureTheory Set
open D5.S3.Weil.ZetaGamma.FormCore.PositiveHankelL2

private theorem reflectedEndpointL2 (R : ℝ) (f : ℝ → ℂ) (hf : MemLp f 2 volume) :
    MemLp (fun u : ℝ => f (R - u)) 2 halfline := by
  have h := (measurePreserving_add_left (volume : Measure ℝ) R).comp
    (Measure.measurePreserving_neg (volume : Measure ℝ))
  have hm := (hf.comp_measurePreserving h).restrict (Ioi (0 : ℝ))
  simpa only [Function.comp_def, sub_eq_add_neg] using hm

private noncomputable def correctionMoment (length : ℝ) (sign : ℝ) (f : ℝ → ℂ) (n : ℕ) : ℝ :=
  let a : ℝ := 1 / 2 + n
  2 / (1 - sign * Real.exp (-a * length)) * Complex.normSq (literalLaplace a f)

private theorem imageRatioBounds {L a : ℝ} (hL : 0 < L) (ha : 1 / 2 ≤ a) :
    let q := Real.exp (-(1 / 2 : ℝ) * L)
    2 ≤ 2 / (1 - Real.exp (-a * L)) ∧
      2 / (1 - Real.exp (-a * L)) ≤ 2 / (1 - q) ∧
      2 / (1 + q) ≤ 2 / (1 + Real.exp (-a * L)) ∧
      2 / (1 + Real.exp (-a * L)) ≤ 2 := by
  dsimp
  have hq : Real.exp (-(1 / 2 : ℝ) * L) < 1 :=
    Real.exp_lt_one_iff.mpr (by linarith)
  have he : Real.exp (-a * L) ≤ Real.exp (-(1 / 2 : ℝ) * L) := by
    apply Real.exp_le_exp.mpr
    linarith [mul_le_mul_of_nonneg_right ha hL.le]
  have h := Real.exp_pos (-a * L)
  have hqpos := Real.exp_pos (-(1 / 2 : ℝ) * L)
  refine ⟨(le_div_iff₀ (by linarith)).mpr (by linarith), ?_, ?_, ?_⟩
  · exact div_le_div_of_nonneg_left (by norm_num) (by linarith) (by linarith)
  · exact div_le_div_of_nonneg_left (by norm_num) (by linarith) (by linarith)
  · exact (div_le_iff₀ (by linarith)).mpr (by linarith)

private theorem matchedImageHankelBounds {L : ℝ} (hL : 0 < L) (f : ℝ → ℂ)
    (hf : MemLp f 2 halfline) :
    let q := Real.exp (-(1 / 2 : ℝ) * L)
    let H := (actualHankel (1 / 2) f).re
    Summable (correctionMoment L 1 f) ∧ Summable (correctionMoment L (-1) f) ∧
      2 * H ≤ ∑' n : ℕ, correctionMoment L 1 f n ∧
      (∑' n : ℕ, correctionMoment L 1 f n) ≤ (2 / (1 - q)) * H ∧
      (2 / (1 + q)) * H ≤ (∑' n : ℕ, correctionMoment L (-1) f n) ∧
      (∑' n : ℕ, correctionMoment L (-1) f n) ≤ 2 * H := by
  obtain ⟨_, _, _, _, hsum, hvalue, _, _, _⟩ :=
    positive_hankel_actual_l2_domain (k := 1 / 2) le_rfl f hf
  rw [hvalue]
  simp only [← Complex.ofReal_tsum, Complex.ofReal_re]
  let m : ℕ → ℝ := fun n => Complex.normSq (literalLaplace (1 / 2 + n) f)
  let q := Real.exp (-(1 / 2 : ℝ) * L)
  change Summable (correctionMoment L 1 f) ∧ Summable (correctionMoment L (-1) f) ∧
    2 * (∑' n, m n) ≤ ∑' n : ℕ, correctionMoment L 1 f n ∧
    (∑' n : ℕ, correctionMoment L 1 f n) ≤ (2 / (1 - q)) * (∑' n, m n) ∧
    (2 / (1 + q)) * (∑' n, m n) ≤ (∑' n : ℕ, correctionMoment L (-1) f n) ∧
    (∑' n : ℕ, correctionMoment L (-1) f n) ≤ 2 * (∑' n, m n)
  have hb (n : ℕ) :=
    imageRatioBounds hL (show (1 / 2 : ℝ) ≤ 1 / 2 + n by exact le_add_of_nonneg_right (Nat.cast_nonneg n))
  have hp0 (n : ℕ) : 0 ≤ correctionMoment L 1 f n := by
    have h := (hb n).1
    simp only [correctionMoment, one_mul]
    exact mul_nonneg (by linarith) (Complex.normSq_nonneg _)
  have hm0 (n : ℕ) : 0 ≤ correctionMoment L (-1) f n := by
    simp only [correctionMoment, neg_one_mul, sub_neg_eq_add]
    exact mul_nonneg (by positivity) (Complex.normSq_nonneg _)
  have hp_lo (n : ℕ) : 2 * m n ≤ correctionMoment L 1 f n := by
    simpa only [correctionMoment, one_mul, m] using
      mul_le_mul_of_nonneg_right (hb n).1 (Complex.normSq_nonneg (literalLaplace (1 / 2 + n) f))
  have hp_hi (n : ℕ) : correctionMoment L 1 f n ≤ 2 / (1 - q) * m n := by
    simpa only [correctionMoment, one_mul, m, q] using
      mul_le_mul_of_nonneg_right (hb n).2.1 (Complex.normSq_nonneg (literalLaplace (1 / 2 + n) f))
  have hm_lo (n : ℕ) : 2 / (1 + q) * m n ≤ correctionMoment L (-1) f n := by
    simpa only [correctionMoment, neg_one_mul, sub_neg_eq_add, m, q] using
      mul_le_mul_of_nonneg_right (hb n).2.2.1 (Complex.normSq_nonneg (literalLaplace (1 / 2 + n) f))
  have hm_hi (n : ℕ) : correctionMoment L (-1) f n ≤ 2 * m n := by
    simpa only [correctionMoment, neg_one_mul, sub_neg_eq_add, m] using
      mul_le_mul_of_nonneg_right (hb n).2.2.2 (Complex.normSq_nonneg (literalLaplace (1 / 2 + n) f))
  have hp := Summable.of_nonneg_of_le hp0 hp_hi (hsum.mul_left _)
  have hm := Summable.of_nonneg_of_le hm0 hm_hi (hsum.mul_left _)
  have hp₁ := (hsum.mul_left (2 : ℝ)).tsum_le_tsum hp_lo hp
  have hp₂ := hp.tsum_le_tsum hp_hi (hsum.mul_left (2 / (1 - q)))
  have hm₁ := (hsum.mul_left (2 / (1 + q))).tsum_le_tsum hm_lo hm
  have hm₂ := hm.tsum_le_tsum hm_hi (hsum.mul_left (2 : ℝ))
  exact ⟨hp, hm, by simpa only [tsum_mul_left] using hp₁,
    by simpa only [tsum_mul_left] using hp₂,
    by simpa only [tsum_mul_left] using hm₁,
    by simpa only [tsum_mul_left] using hm₂⟩

private theorem literalLaplace_reflectedEndpoint {R : ℝ} (hR : 0 ≤ R) (a : ℝ) (f : ℝ → ℂ)
    (supported : ∀ x ∉ Ioo (-R) R, f x = 0) :
    literalLaplace a (fun u : ℝ => f (R - u)) =
      (Real.exp (-a * R) : ℂ) *
        (∫ x : ℝ in -R..R, (Real.exp (a * x) : ℂ) * f x) := by
  let F : ℝ → ℂ := fun x => (Real.exp (-a * (R - x)) : ℂ) * f x
  have h2R : 0 ≤ 2 * R := by linarith
  have sup : Ioc 0 (2 * R) ⊆ Ioi 0 := fun _ hx => hx.1
  have hc : ∀ u ∈ Ioi (0 : ℝ) \ Ioc 0 (2 * R), F (R - u) = 0 := by
    intro u hu
    unfold F
    have hz : f (R - u) = 0 := supported _ (by
      intro hin
      apply hu.2
      exact ⟨hu.1, by linarith [hin.1]⟩)
    rw [hz, mul_zero]
  calc
    literalLaplace a (fun u : ℝ => f (R - u)) =
        ∫ u in Ioi (0 : ℝ), F (R - u) := by
          unfold literalLaplace
          apply integral_congr_ae
          apply Filter.Eventually.of_forall
          intro u
          show (Real.exp (-a * u) : ℂ) * f (R - u) = F (R - u)
          dsimp [F]
          rw [sub_sub_cancel]
    _ = ∫ u : ℝ in 0..2 * R, F (R - u) := by
          rw [intervalIntegral.integral_of_le h2R]
          exact setIntegral_eq_of_subset_of_forall_sdiff_eq_zero measurableSet_Ioi sup hc
    _ = ∫ x : ℝ in -R..R, F x := by
          rw [intervalIntegral.integral_comp_sub_left F R]
          congr 1 <;> ring
    _ = _ := by
          have hp (x : ℝ) :
              F x = (Real.exp (-a * R) : ℂ) * ((Real.exp (a * x) : ℂ) * f x) := by
            dsimp [F]
            have ha : -a * (R - x) = -a * R + a * x := by ring
            rw [ha, Real.exp_add, Complex.ofReal_mul, mul_assoc]
          simp_rw [hp, intervalIntegral.integral_const_mul]

private theorem weightedImageMoment_eq {R : ℝ} (hR : 0 ≤ R) (sign : ℝ)
    (hsign : sign ^ 2 = 1) (f : ℝ → ℂ)
    (supported : ∀ x ∉ Ioo (-R) R, f x = 0) (n : ℕ) :
    correctionMoment (2 * R) sign (fun u : ℝ => f (R - u)) n =
      let a : ℝ := 1 / 2 + n
      let q := Real.exp (-a * (2 * R))
      2 * sign * (q * sign / (1 - q * sign)) *
        Complex.normSq (∫ x : ℝ in -R..R, (Real.exp (a * x) : ℂ) * f x) := by
  dsimp [correctionMoment]
  rw [literalLaplace_reflectedEndpoint hR _ f supported, map_mul,
    Complex.normSq_ofReal]
  have hexp : Real.exp (-(1 / 2 + (n : ℝ)) * R) ^ 2 =
      Real.exp (-(1 / 2 + (n : ℝ)) * (2 * R)) := by
    rw [pow_two, ← Real.exp_add]
    congr 1
    ring
  rw [← pow_two (Real.exp (-(1 / 2 + (n : ℝ)) * R)), hexp]
  generalize Real.exp (-(1 / 2 + (n : ℝ)) * (2 * R)) = q
  rw [mul_comm q sign]
  linear_combination
    -(2 * (q * (1 - sign * q)⁻¹) *
      Complex.normSq (∫ x : ℝ in -R..R,
        (Real.exp ((1 / 2 + (n : ℝ)) * x) : ℂ) * f x)) * hsign

/-- The reflected image contribution for one Gamma exponential on a centered interval.
The real sign is the common reflection character and boundary multiplier. -/
noncomputable def intervalImageMoment (radius sign : ℝ) (f : ℝ → ℂ) (n : ℕ) : ℝ :=
  let a : ℝ := 1 / 2 + n
  let q := Real.exp (-a * (2 * radius))
  2 * sign * (q * sign / (1 - q * sign)) *
    Complex.normSq (∫ x : ℝ in -radius..radius, (Real.exp (a * x) : ℂ) * f x)

/-- The complete matched even and odd image sums are bounded on the actual interval L²
domain by the positive Hankel form in endpoint coordinates. -/
theorem intervalImageMoments_hankel_bounds {radius : ℝ} (positiveRadius : 0 < radius)
    (f : ℝ → ℂ) (squareIntegrable : MemLp f 2 volume)
    (supported : ∀ x ∉ Ioo (-radius) radius, f x = 0) :
    let q := Real.exp (-radius)
    let H := (actualHankel (1 / 2) (fun u : ℝ => f (radius - u))).re
    Summable (intervalImageMoment radius 1 f) ∧
      Summable (intervalImageMoment radius (-1) f) ∧
      2 * H ≤ ∑' n : ℕ, intervalImageMoment radius 1 f n ∧
      (∑' n : ℕ, intervalImageMoment radius 1 f n) ≤ (2 / (1 - q)) * H ∧
      (2 / (1 + q)) * H ≤ (∑' n : ℕ, intervalImageMoment radius (-1) f n) ∧
      (∑' n : ℕ, intervalImageMoment radius (-1) f n) ≤ 2 * H := by
  dsimp only
  let u : ℝ → ℂ := fun t => f (radius - t)
  have hu : MemLp u 2 halfline := reflectedEndpointL2 radius f squareIntegrable
  have evenMoments : correctionMoment (2 * radius) 1 u = intervalImageMoment radius 1 f := by
    funext n
    exact weightedImageMoment_eq positiveRadius.le 1 (by norm_num) f supported n
  have oddMoments : correctionMoment (2 * radius) (-1) u = intervalImageMoment radius (-1) f := by
    funext n
    exact weightedImageMoment_eq positiveRadius.le (-1) (by norm_num) f supported n
  have h := matchedImageHankelBounds (show 0 < 2 * radius by positivity) u hu
  have exponent : -(1 / 2 : ℝ) * (2 * radius) = -radius := by ring
  simpa only [evenMoments, oddMoments, exponent, u] using h

#print axioms intervalImageMoments_hankel_bounds
