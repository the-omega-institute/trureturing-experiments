import D5.S3.Weil.ZetaGamma.FormCore.PositiveHankelL2
import Mathlib.Tactic

open Filter MeasureTheory Set
open D5.S3.Weil.ZetaGamma.FormCore.PositiveHankelL2

private theorem baseHankelSeries {x : ℝ} (positive : 0 < x) :
    HasSum (fun n : ℕ => Real.exp (-((1 / 2 : ℝ) + n) * x))
      (positiveHankelKernel (1 / 2) x) := by
  have h := (hasSum_geometric_of_lt_one (Real.exp_pos (-x)).le
    (Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr positive))).mul_left
      (Real.exp (-(1 / 2 : ℝ) * x))
  have hterm (n : ℕ) : Real.exp (-((1 / 2 : ℝ) + n) * x) =
      Real.exp (-(1 / 2 : ℝ) * x) * Real.exp (-x) ^ n := by
    rw [← Real.exp_nat_mul, ← Real.exp_add]
    congr 1
    ring
  simp_rw [hterm]
  simpa only [positiveHankelKernel, div_eq_mul_inv] using h

private theorem oneWeightedTerm (a w : ℝ) (u : ℝ → ℂ) :
    (∫ z : ℝ × ℝ, (w * Real.exp (-a * (z.1 + z.2)) : ℝ) *
      (star (u z.1) * u z.2) ∂halfline.prod halfline) =
      (w * Complex.normSq (literalLaplace a u) : ℝ) := by
  have he (x y : ℝ) : Real.exp (-a * (x + y)) =
      Real.exp (-a * x) * Real.exp (-a * y) := by
    rw [← Real.exp_add]
    congr 1
    ring
  let g (t : ℝ) : ℂ := (Real.exp (-a * t) : ℂ) * u t
  have hpoint (z : ℝ × ℝ) :
      (w * Real.exp (-a * (z.1 + z.2)) : ℝ) * (star (u z.1) * u z.2) =
      (w : ℂ) * (star (g z.1) * g z.2) := by
    simp only [he, g, Complex.ofReal_mul, Complex.star_def, map_mul, Complex.conj_ofReal]
    ring
  simp_rw [hpoint]
  rw [integral_const_mul]
  change (w : ℂ) * (∫ z : ℝ × ℝ, (starRingEnd ℂ) (g z.1) * g z.2 ∂halfline.prod halfline) = _
  rw [integral_prod_mul (fun x : ℝ => (starRingEnd ℂ) (g x)) g, integral_conj]
  change (w : ℂ) * ((starRingEnd ℂ) (literalLaplace a u) * literalLaplace a u) = _
  rw [Complex.ofReal_mul, Complex.normSq_eq_conj_mul_self]

/-- A bounded real weighting of the half-integer Laplace terms gives an integrable
kernel and permits termwise integration on the full square-integrable domain. -/
theorem weightedHankel_integral_hasSum {B : ℝ} (w : ℕ → ℝ)
    (hw : ∀ n, |w n| ≤ B) (u : ℝ → ℂ) (hu : MemLp u 2 halfline) :
    let K (t : ℝ) := ∑' n : ℕ, w n * Real.exp (-((1 / 2 : ℝ) + n) * t)
    let F (z : ℝ × ℝ) : ℂ := (K (z.1 + z.2) : ℂ) * (star (u z.1) * u z.2)
    Integrable F (halfline.prod halfline) ∧
    HasSum (fun n : ℕ => (↑(w n * Complex.normSq (literalLaplace (1 / 2 + n) u)) : ℂ))
      (∫ z : ℝ × ℝ, F z ∂halfline.prod halfline) := by
  dsimp only
  let K (t : ℝ) := ∑' n : ℕ, w n * Real.exp (-((1 / 2 : ℝ) + n) * t)
  let F (z : ℝ × ℝ) : ℂ := (K (z.1 + z.2) : ℂ) * (star (u z.1) * u z.2)
  let bound (n : ℕ) (z : ℝ × ℝ) :=
    (B * Real.exp (-((1 / 2 : ℝ) + n) * (z.1 + z.2))) * (‖u z.1‖ * ‖u z.2‖)
  let term (n : ℕ) (z : ℝ × ℝ) : ℂ :=
    (w n * Real.exp (-((1 / 2 : ℝ) + n) * (z.1 + z.2)) : ℝ) *
      (star (u z.1) * u z.2)
  have positivePair : ∀ᵐ z : ℝ × ℝ ∂halfline.prod halfline, 0 < z.1 ∧ 0 < z.2 := by
    rw [halfline, Measure.prod_restrict]
    exact ae_restrict_mem (measurableSet_Ioi.prod measurableSet_Ioi)
  have pointwiseBound : ∀ᵐ z : ℝ × ℝ ∂halfline.prod halfline,
      HasSum (fun n => bound n z) (B * hankelAbsolute (1 / 2) u z) := by
    filter_upwards [positivePair] with z hz
    simpa only [bound, hankelAbsolute, mul_assoc] using
      ((baseHankelSeries (add_pos hz.1 hz.2)).mul_left B).mul_right (‖u z.1‖ * ‖u z.2‖)
  have boundIntegrable : Integrable (fun z => ∑' n : ℕ, bound n z) (halfline.prod halfline) :=
    ((positive_hankel_actual_l2_domain (k := 1 / 2) le_rfl u hu).1.const_mul B).congr
      (pointwiseBound.mono fun _ h => h.tsum_eq.symm)
  have termMeasurable (n : ℕ) : AEStronglyMeasurable (term n) (halfline.prod halfline) := by
    have hm : Measurable (fun z : ℝ × ℝ =>
      (w n * Real.exp (-((1 / 2 : ℝ) + n) * (z.1 + z.2)) : ℝ) : ℝ × ℝ → ℂ) := by
      fun_prop
    exact hm.aestronglyMeasurable.mul
      ((Complex.continuous_conj.comp_aestronglyMeasurable
        hu.aestronglyMeasurable.comp_fst).mul hu.aestronglyMeasurable.comp_snd)
  have termBound (n : ℕ) : ∀ᵐ z : ℝ × ℝ ∂halfline.prod halfline,
      ‖term n z‖ ≤ bound n z := by
    exact Eventually.of_forall fun z => by
      simp only [term, bound, norm_mul, Complex.norm_real, Real.norm_eq_abs,
        abs_of_pos (Real.exp_pos _), norm_star]
      gcongr
      exact hw n
  have series : ∀ᵐ z : ℝ × ℝ ∂halfline.prod halfline, HasSum (fun n => term n z) (F z) := by
    filter_upwards [positivePair] with z hz
    have absSum : Summable (fun n : ℕ => |w n * Real.exp (-((1 / 2 : ℝ) + n) * (z.1 + z.2))|) := by
      refine Summable.of_nonneg_of_le (fun _ => abs_nonneg _) (fun n => ?_)
        ((baseHankelSeries (add_pos hz.1 hz.2)).summable.mul_left B)
      rw [abs_mul, abs_of_pos (Real.exp_pos _)]
      exact mul_le_mul_of_nonneg_right (hw n) (Real.exp_pos _).le
    have hsum : Summable (fun n : ℕ => w n * Real.exp (-((1 / 2 : ℝ) + n) * (z.1 + z.2))) :=
      absSum.of_abs
    simpa only [term, F, K, Complex.ofRealCLM_apply] using
      (Complex.ofRealCLM.hasSum hsum.hasSum).mul_right (star (u z.1) * u z.2)
  have hs := hasSum_integral_of_dominated_convergence bound termMeasurable termBound
    (pointwiseBound.mono fun _ h => h.summable) boundIntegrable series
  have factor (n : ℕ) :
      (∫ z : ℝ × ℝ, term n z ∂halfline.prod halfline) =
        (w n * Complex.normSq (literalLaplace (1 / 2 + n) u) : ℝ) :=
    oneWeightedTerm _ _ _
  simp_rw [factor] at hs
  have integrableF : Integrable F (halfline.prod halfline) := by
    have hFa : AEStronglyMeasurable F (halfline.prod halfline) :=
      aestronglyMeasurable_of_tendsto_ae atTop
        (f := fun N : ℕ => fun z => ∑ n ∈ Finset.range N, term n z)
        (fun N => by
          apply (Finset.aestronglyMeasurable_sum (Finset.range N) fun n _ => termMeasurable n).congr
          exact Eventually.of_forall fun z => Finset.sum_apply z _ _)

        (series.mono fun _ h => h.tendsto_sum_nat)
    apply boundIntegrable.mono' hFa
    filter_upwards [series, pointwiseBound, ae_all_iff.mpr termBound] with z hz hbound hzbound
    rw [← hz.tsum_eq]
    have absSum := hbound.summable.of_nonneg_of_le (fun _ => norm_nonneg _) hzbound
    exact (norm_tsum_le_tsum_norm absSum).trans
      (absSum.tsum_le_tsum hzbound hbound.summable)
  exact ⟨integrableF, hs⟩

#print axioms weightedHankel_integral_hasSum
