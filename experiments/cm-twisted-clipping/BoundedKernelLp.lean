import Mathlib.Analysis.Fourier.AddCircle
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Tactic

open Filter MeasureTheory

variable {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ]

private theorem integral_norm_le_normLp (f : Lp ℂ 2 μ) :
    (∫ y, ‖f y‖ ∂μ) ≤ ‖f‖ := by
  have hf : Integrable (fun y => f y) μ := (Lp.memLp f).integrable (by norm_num)
  rw [integral_norm_eq_lintegral_enorm hf.aestronglyMeasurable,
    ← eLpNorm_one_eq_lintegral_enorm hf.aestronglyMeasurable, Lp.norm_def]
  exact ENNReal.toReal_mono (Lp.memLp f).eLpNorm_ne_top
    (eLpNorm_le_eLpNorm_of_exponent_le (by norm_num : (1 : ENNReal) ≤ 2))

private theorem kernelRow_integrable (K : Ω × Ω → ℂ) (hK : Measurable K)
    {C : ℝ} (bounded : ∀ z, ‖K z‖ ≤ C) (f : Lp ℂ 2 μ) (x : Ω) :
    Integrable (fun y => K (x, y) * f y) μ := by
  have hk : Measurable (fun y => K (x,y)) := hK.comp (measurable_const.prodMk measurable_id)
  exact ((Lp.memLp f).integrable (by norm_num)).bdd_mul hk.aestronglyMeasurable
    (Eventually.of_forall fun y => bounded (x,y))

private theorem kernelResponse_norm (K : Ω × Ω → ℂ) (hK : Measurable K)
    {C : ℝ} (hC : 0 ≤ C) (bounded : ∀ z, ‖K z‖ ≤ C) (f : Lp ℂ 2 μ) (x : Ω) :
    ‖∫ y, K (x,y) * f y ∂μ‖ ≤ C * ‖f‖ := by
  calc
    _ ≤ ∫ y, ‖K (x,y) * f y‖ ∂μ := norm_integral_le_integral_norm _
    _ ≤ ∫ y, C * ‖f y‖ ∂μ := by
      apply integral_mono_ae (kernelRow_integrable K hK bounded f x).norm
        (((Lp.memLp f).integrable (by norm_num)).norm.const_mul C)
      exact Eventually.of_forall fun y => by
        change ‖K (x, y) * f y‖ ≤ C * ‖f y‖
        rw [norm_mul]
        exact mul_le_mul_of_nonneg_right (bounded _) (norm_nonneg _)
    _ = C * (∫ y, ‖f y‖ ∂μ) := by rw [integral_const_mul]
    _ ≤ _ := mul_le_mul_of_nonneg_left (integral_norm_le_normLp f) hC

private theorem kernelResponse_memLp (K : Ω × Ω → ℂ) (hK : Measurable K)
    {C : ℝ} (hC : 0 ≤ C) (bounded : ∀ z, ‖K z‖ ≤ C) (f : Lp ℂ 2 μ) :
    MemLp (fun x => ∫ y, K (x,y) * f y ∂μ) 2 μ := by
  have hmeas : AEStronglyMeasurable
      (fun z : Ω × Ω => K z * f z.2) (μ.prod μ) :=
    hK.aestronglyMeasurable.mul (Lp.memLp f).aestronglyMeasurable.comp_snd
  exact MemLp.of_bound hmeas.integral_prod_right' (C * ‖f‖)
    (Eventually.of_forall (kernelResponse_norm K hK hC bounded f))

private noncomputable def kernelResponse (K : Ω × Ω → ℂ) (hK : Measurable K)
    {C : ℝ} (hC : 0 ≤ C) (bounded : ∀ z, ‖K z‖ ≤ C)
    (f : Lp ℂ 2 μ) : Lp ℂ 2 μ :=
  (kernelResponse_memLp K hK hC bounded f).toLp _

private theorem kernelResponse_ae (K : Ω × Ω → ℂ) (hK : Measurable K)
    {C : ℝ} (hC : 0 ≤ C) (bounded : ∀ z, ‖K z‖ ≤ C) (f : Lp ℂ 2 μ) :
    kernelResponse K hK hC bounded f =ᵐ[μ] fun x => ∫ y, K (x,y) * f y ∂μ :=
  (kernelResponse_memLp K hK hC bounded f).coeFn_toLp

/-- A uniformly bounded measurable kernel on a probability space realizes a
bounded complex-linear operator on the actual L² space. -/
noncomputable def boundedKernelOperator (K : Ω × Ω → ℂ) (hK : Measurable K)
    {C : ℝ} (hC : 0 ≤ C) (bounded : ∀ z, ‖K z‖ ≤ C) :
    Lp ℂ 2 μ →L[ℂ] Lp ℂ 2 μ := by
  let response : Lp ℂ 2 μ → Lp ℂ 2 μ := kernelResponse K hK hC bounded
  let L : Lp ℂ 2 μ →ₗ[ℂ] Lp ℂ 2 μ :=
    { toFun := response
      map_add' := by
        intro f g
        apply Lp.ext
        filter_upwards [kernelResponse_ae K hK hC bounded (f+g),
          kernelResponse_ae K hK hC bounded f, kernelResponse_ae K hK hC bounded g,
          Lp.coeFn_add (response f) (response g)] with x hfg hf hg hadd
        change response (f+g) x = (response f + response g) x
        rw [hfg, hadd, Pi.add_apply, hf, hg]
        rw [← integral_add (kernelRow_integrable K hK bounded f x)
          (kernelRow_integrable K hK bounded g x)]
        apply integral_congr_ae
        filter_upwards [Lp.coeFn_add f g] with y hy
        rw [hy, Pi.add_apply, mul_add]
      map_smul' := by
        intro c f
        apply Lp.ext
        filter_upwards [kernelResponse_ae K hK hC bounded (c • f),
          kernelResponse_ae K hK hC bounded f,
          Lp.coeFn_smul c (response f)] with x hcf hf hsmul
        change response (c • f) x = (c • response f) x
        rw [hcf, hsmul, Pi.smul_apply, hf, ← integral_smul]
        apply integral_congr_ae
        filter_upwards [Lp.coeFn_smul c f] with y hy
        rw [hy, Pi.smul_apply]
        change K (x,y) * (c * f y) = c * (K (x,y) * f y)
        ring }
  refine L.mkContinuous C (fun f => ?_)
  change ‖(kernelResponse_memLp K hK hC bounded f).toLp _‖ ≤ C * ‖f‖
  rw [Lp.norm_toLp]
  have hnorm : eLpNorm (fun x => ∫ y, K (x,y) * f y ∂μ) 2 μ ≤ ENNReal.ofReal (C * ‖f‖) := by
    simpa using eLpNorm_le_of_ae_bound (kernelResponse_memLp K hK hC bounded f).aestronglyMeasurable
      (Eventually.of_forall (kernelResponse_norm K hK hC bounded f))
  exact (ENNReal.toReal_mono ENNReal.ofReal_ne_top hnorm).trans_eq
    (ENNReal.toReal_ofReal (by positivity))

theorem boundedKernelOperator_ae (K : Ω × Ω → ℂ) (hK : Measurable K)
    {C : ℝ} (hC : 0 ≤ C) (bounded : ∀ z, ‖K z‖ ≤ C) (f : Lp ℂ 2 μ) :
    boundedKernelOperator K hK hC bounded f =ᵐ[μ] fun x => ∫ y, K (x,y) * f y ∂μ :=
  kernelResponse_ae K hK hC bounded f

#print axioms boundedKernelOperator_ae
