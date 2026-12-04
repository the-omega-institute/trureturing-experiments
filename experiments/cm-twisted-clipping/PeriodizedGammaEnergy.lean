import GammaBasisEnergy
import GammaFourierMode
import UnitPhaseLp
import BoundedKernelLp

open Complex MeasureTheory Set

private noncomputable def exponentialImageKernel
    (rate period : ℝ) (boundary : ℂ) (x y : ℝ) : ℂ :=
  let q := Complex.exp (-(rate : ℂ) * period)
  let c := boundary * q / (1 - boundary * q)
  Complex.exp (-(rate : ℂ) * |x-y|) +
    c * (Complex.exp ((rate : ℂ) * (x-y)) + Complex.exp (-(rate : ℂ) * (x-y)))

private theorem continuous_exponentialImageKernel (a period : ℝ) (boundary : ℂ) :
    Continuous (fun z : ℝ × ℝ => exponentialImageKernel a period boundary z.1 z.2) := by
  unfold exponentialImageKernel
  fun_prop

private noncomputable def representative (period : ℝ) [Fact (0 < period)]
    (x : AddCircle period) : ℝ := AddCircle.equivIoc period 0 x

private theorem representative_mem (period : ℝ) [Fact (0 < period)] (x : AddCircle period) :
    representative period x ∈ Ioc (0 : ℝ) period := by
  simpa only [representative, zero_add] using (AddCircle.equivIoc period 0 x).property

private theorem measurable_representative (period : ℝ) [Fact (0 < period)] :
    Measurable (representative period) :=
  measurable_subtype_coe.comp (AddCircle.measurableEquivIoc period 0).measurable

private noncomputable def normalizedKernel (rate period : ℝ) [Fact (0 < period)]
    (boundary : ℂ) (z : AddCircle period × AddCircle period) : ℂ :=
  (period : ℂ) * exponentialImageKernel rate period boundary
    (representative period z.1) (representative period z.2)

private theorem measurable_normalizedKernel (rate period : ℝ) [Fact (0 < period)] (boundary : ℂ) :
    Measurable (normalizedKernel rate period boundary) := by
  have h := (continuous_exponentialImageKernel rate period boundary).measurable.comp
    (((measurable_representative period).comp measurable_fst).prodMk
      ((measurable_representative period).comp measurable_snd))
  exact measurable_const.mul h

private theorem normalizedKernel_bounded (rate period : ℝ) [Fact (0 < period)] (boundary : ℂ) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ z : AddCircle period × AddCircle period,
      ‖normalizedKernel rate period boundary z‖ ≤ C := by
  have hcompact : IsCompact (Icc (0 : ℝ) period ×ˢ Icc (0 : ℝ) period) :=
    isCompact_Icc.prod isCompact_Icc
  have hc : Continuous (fun z : ℝ × ℝ =>
      (period : ℂ) * exponentialImageKernel rate period boundary z.1 z.2) :=
    continuous_const.mul (continuous_exponentialImageKernel rate period boundary)
  obtain ⟨C, hC⟩ := hcompact.exists_bound_of_continuousOn hc.continuousOn
  refine ⟨max C 0, le_max_right _ _, fun z => ?_⟩
  let p : ℝ × ℝ := (representative period z.1, representative period z.2)
  have hp : p ∈ Icc (0 : ℝ) period ×ˢ Icc (0 : ℝ) period :=
    ⟨Ioc_subset_Icc_self (representative_mem period z.1),
      Ioc_subset_Icc_self (representative_mem period z.2)⟩
  change ‖(period : ℂ) * exponentialImageKernel rate period boundary p.1 p.2‖ ≤ max C 0
  exact (hC p hp).trans (le_max_left C 0)

private noncomputable def imageOperator (rate period : ℝ) [Fact (0 < period)]
    (boundary : ℂ) : Lp ℂ 2 (AddCircle.haarAddCircle : Measure (AddCircle period)) →L[ℂ]
      Lp ℂ 2 (AddCircle.haarAddCircle : Measure (AddCircle period)) :=
  let h := normalizedKernel_bounded rate period boundary
  boundedKernelOperator (μ := (AddCircle.haarAddCircle : Measure (AddCircle period)))
    (normalizedKernel rate period boundary)
    (measurable_normalizedKernel rate period boundary) h.choose_spec.1 h.choose_spec.2

private theorem imageOperator_ae (rate period : ℝ) [Fact (0 < period)] (boundary : ℂ)
    (f : Lp ℂ 2 (AddCircle.haarAddCircle : Measure (AddCircle period))) :
    imageOperator rate period boundary f =ᵐ[(AddCircle.haarAddCircle : Measure (AddCircle period))]
      fun x => ∫ y, normalizedKernel rate period boundary (x,y) * f y ∂AddCircle.haarAddCircle :=
  boundedKernelOperator_ae (normalizedKernel rate period boundary)
    (measurable_normalizedKernel rate period boundary)
    (normalizedKernel_bounded rate period boundary).choose_spec.1
    (normalizedKernel_bounded rate period boundary).choose_spec.2 f

private theorem representative_coe {period : ℝ} [Fact (0 < period)] {y : ℝ}
    (hy : y ∈ Ioc (0 : ℝ) period) : representative period (y : AddCircle period) = y := by
  unfold representative
  exact AddCircle.equivIoc_coe_of_mem (by simpa only [zero_add] using hy)

private theorem rawInterval_mode_response (rate period shift : ℝ) [positive : Fact (0 < period)]
    (boundary : ℂ) {k : ℤ} (ha : 0 < rate) (hb : boundary ^ 2 = 1)
    (compatible : Complex.exp (Complex.I * (2 * Real.pi * k / period + shift) * period) = boundary)
    (x : AddCircle period) :
    (∫ y, normalizedKernel rate period boundary (x,y) *
      Complex.exp (Complex.I * (2 * Real.pi * k / period + shift) *
        (representative period y : ℂ)) ∂AddCircle.haarAddCircle) =
      ((2 * rate / (rate ^ 2 + (2 * Real.pi * k / period + shift) ^ 2) : ℝ) : ℂ) *
        Complex.exp (Complex.I * (2 * Real.pi * k / period + shift) *
          (representative period x : ℂ)) := by
  let frequency : ℂ := 2 * (Real.pi : ℂ) * k / period + shift
  let integrand (y : AddCircle period) : ℂ :=
    normalizedKernel rate period boundary (x,y) * Complex.exp (Complex.I * (frequency : ℂ) *
      (representative period y : ℂ))
  change (∫ y, integrand y ∂AddCircle.haarAddCircle) = _
  rw [AddCircle.integral_haarAddCircle, ← AddCircle.intervalIntegral_preimage period 0, zero_add]
  have hEq (y : ℝ) (hy : y ∈ Ioc (0 : ℝ) period) :
      integrand (y : AddCircle period) = (period : ℂ) *
        (exponentialImageKernel rate period boundary (representative period x) y *
          Complex.exp (Complex.I * (frequency : ℂ) * y)) := by
    simp only [integrand, normalizedKernel, representative_coe hy, mul_assoc]
  have hInt :
      (∫ y : ℝ in 0..period, integrand (y : AddCircle period)) =
        ∫ y : ℝ in 0..period, (period : ℂ) *
          (exponentialImageKernel rate period boundary (representative period x) y *
            Complex.exp (Complex.I * (frequency : ℂ) * y)) := by
    apply intervalIntegral.integral_congr_ae
    apply Filter.Eventually.of_forall
    intro y hy
    exact hEq y (by simpa only [uIoc_of_le positive.out.le] using hy)
  rw [hInt, intervalIntegral.integral_const_mul, Complex.real_smul, ← mul_assoc,
    ← Complex.ofReal_mul, inv_mul_cancel₀ positive.out.ne',
    Complex.ofReal_one, one_mul]
  have h := periodized_exponential_fourierMode (frequency := 2 * Real.pi * k / period + shift)
    ha positive.out (Ioc_subset_Icc_self (representative_mem period x)) hb (by
      push_cast
      exact compatible)
  push_cast at h ⊢
  simpa only [frequency, exponentialImageKernel] using h

private theorem imageOperator_diagonal (rate period shift : ℝ) [positive : Fact (0 < period)]
    (boundary : ℂ) (k : ℤ) (ha : 0 < rate) (hb : boundary ^ 2 = 1)
    (compatible : Complex.exp (Complex.I * (2 * Real.pi * k / period + shift) * period) = boundary) :
    let b := shiftedCircleFourierBasis period shift k
    imageOperator rate period boundary b =
      (((2 * rate / (rate ^ 2 + (2 * Real.pi * k / period + shift) ^ 2) : ℝ) : ℂ)) • b := by
  dsimp only
  let b := shiftedCircleFourierBasis period shift k
  let freq : ℝ := 2 * Real.pi * k / period + shift
  let weight : ℂ := (2 * rate / (rate ^ 2 + freq ^ 2) : ℝ)
  apply Lp.ext
  have hmode := shiftedCircleFourierBasis_formula period shift k
  filter_upwards [imageOperator_ae rate period boundary b, Lp.coeFn_smul weight b, hmode]
    with x hleft hright hbx
  change (imageOperator rate period boundary b) x = (weight • b) x
  rw [hleft, hright, Pi.smul_apply, hbx]
  change _ = weight * _
  calc
    _ = ∫ y, normalizedKernel rate period boundary (x,y) *
      Complex.exp (Complex.I * (freq : ℂ) * (representative period y : ℂ)) ∂AddCircle.haarAddCircle := by
        apply integral_congr_ae
        filter_upwards [hmode] with y hy
        simpa [freq, representative] using congrArg (fun z => normalizedKernel rate period boundary (x,y) * z) hy
    _ = _ := by
      simpa [freq, representative, weight] using
        rawInterval_mode_response rate period shift boundary ha hb compatible x

noncomputable def periodizedGammaTerm (n : ℕ) (period : ℝ) [Fact (0 < period)]
    (boundary : ℂ) : Lp ℂ 2 (AddCircle.haarAddCircle : Measure (AddCircle period)) →L[ℂ]
      Lp ℂ 2 (AddCircle.haarAddCircle : Measure (AddCircle period)) :=
  let a : ℝ := n + 1 / 2
  ((2 / a : ℝ) : ℂ) • ContinuousLinearMap.id ℂ
    (Lp ℂ 2 (AddCircle.haarAddCircle : Measure (AddCircle period))) -
      imageOperator a period boundary

theorem periodizedGammaTerm_ae (n : ℕ) (period : ℝ) [Fact (0 < period)]
    (boundary : ℂ) (f : Lp ℂ 2 (AddCircle.haarAddCircle : Measure (AddCircle period))) :
    periodizedGammaTerm n period boundary f =ᵐ[(AddCircle.haarAddCircle : Measure (AddCircle period))]
      fun x =>
        ((2 / ((n : ℝ) + 1 / 2) : ℝ) : ℂ) * f x -
          ∫ y, normalizedKernel ((n : ℝ) + 1 / 2) period boundary (x,y) * f y
            ∂AddCircle.haarAddCircle := by
  let rate : ℝ := n + 1 / 2
  let scalar : ℂ := (2 / rate : ℝ)
  let g := imageOperator rate period boundary f
  change ↑↑(scalar • f - g) =ᵐ[_] _
  filter_upwards [Lp.coeFn_sub (scalar • f) g,
    Lp.coeFn_smul scalar f, imageOperator_ae rate period boundary f] with x hsub hscalar hg
  rw [hsub, Pi.sub_apply, hscalar, Pi.smul_apply, hg]
  rfl

private theorem periodizedGammaTerm_diagonal (n : ℕ) (period shift : ℝ)
    [positive : Fact (0 < period)] {sign : ℝ} (k : ℤ)
    (matched : (shift = 0 ∧ sign = 1) ∨ (shift = Real.pi / period ∧ sign = -1)) :
    let b := shiftedCircleFourierBasis period shift k
    let frequency : ℝ := 2 * Real.pi * k / period + shift
    let a : ℝ := n + 1 / 2
    periodizedGammaTerm n period (sign : ℂ) b =
      (((2 * frequency ^ 2 / (a * (a ^ 2 + frequency ^ 2)) : ℝ) : ℂ)) • b := by
  dsimp only
  let a : ℝ := n + 1 / 2
  let freq : ℝ := 2 * Real.pi * k / period + shift
  let b := shiftedCircleFourierBasis period shift k
  have ha : 0 < a := by dsimp [a]; positivity
  have hd : a ^ 2 + freq ^ 2 ≠ 0 := by positivity
  have hs : (sign : ℂ) ^ 2 = 1 := by
    rcases matched with ⟨_, h⟩ | ⟨_, h⟩ <;> rw [h] <;> norm_num
  dsimp only [periodizedGammaTerm]
  simp only [sub_apply, smul_apply, ContinuousLinearMap.id_apply]
  change ((2 / a : ℝ) : ℂ) • b - imageOperator a period (sign : ℂ) b =
    ((2 * freq ^ 2 / (a * (a ^ 2 + freq ^ 2)) : ℝ) : ℂ) • b
  rw [imageOperator_diagonal a period shift (sign : ℂ) k ha hs
    (circleFourierMode_boundary positive.out k matched), ← sub_smul, ← Complex.ofReal_sub]
  congr 2
  field_simp [ha.ne', hd]
  ring

/-- The literal periodized Gamma operators yield the weighted Fourier energy
for every L² vector, with the same equality on the infinite-energy boundary. -/
theorem periodized_gamma_extended_energy (period shift : ℝ) [Fact (0 < period)]
    {sign : ℝ} (matched : (shift = 0 ∧ sign = 1) ∨
      (shift = Real.pi / period ∧ sign = -1))
    (f : Lp ℂ 2 (AddCircle.haarAddCircle : Measure (AddCircle period))) :
    let frequency (k : ℤ) : ℝ := 2 * Real.pi * k / period + shift
    let a (n : ℕ) : ℝ := n + 1 / 2
    (∑' n : ℕ, ENNReal.ofReal (inner ℂ f (periodizedGammaTerm n period (sign : ℂ) f)).re) =
      ∑' k : ℤ,
        (∑' n : ℕ,
          ENNReal.ofReal (2 * (frequency k) ^ 2 / (a n * ((a n) ^ 2 + (frequency k) ^ 2)))) *
        ENNReal.ofReal (Complex.normSq ((shiftedCircleFourierBasis period shift).repr f k)) := by
  dsimp only
  let frequency (k : ℤ) : ℝ := 2 * Real.pi * k / period + shift
  let a (n : ℕ) : ℝ := n + 1 / 2
  exact diagonal_operator_extended_energy (shiftedCircleFourierBasis period shift)
    (fun n => periodizedGammaTerm n period (sign : ℂ))
    (fun n k => 2 * (frequency k) ^ 2 / (a n * ((a n) ^ 2 + (frequency k) ^ 2)))
    (fun n k => by dsimp [a]; positivity)
    (fun n k => periodizedGammaTerm_diagonal n period shift k matched) f

#print axioms periodizedGammaTerm_ae
#print axioms periodized_gamma_extended_energy
