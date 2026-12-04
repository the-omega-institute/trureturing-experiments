import Mathlib.Analysis.Fourier.AddCircle
import Mathlib.Tactic

open Filter MeasureTheory

variable {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}

private theorem unitPhase_memLp (φ : Ω → ℂ) (measurablePhase : Measurable φ)
    (unitNorm : ∀ᵐ x ∂μ, ‖φ x‖ = 1) (f : Lp ℂ 2 μ) :
    MemLp (fun x => φ x * f x) 2 μ :=
  (Lp.memLp f).congr_norm
    (measurablePhase.aestronglyMeasurable.mul (Lp.memLp f).aestronglyMeasurable)
    (unitNorm.mono fun x hx => by rw [norm_mul, hx, one_mul])

private noncomputable def unitPhase_mul (φ : Ω → ℂ) (measurablePhase : Measurable φ)
    (unitNorm : ∀ᵐ x ∂μ, ‖φ x‖ = 1) (f : Lp ℂ 2 μ) : Lp ℂ 2 μ :=
  (unitPhase_memLp φ measurablePhase unitNorm f).toLp _

private theorem unitPhase_mul_ae (φ : Ω → ℂ) (measurablePhase : Measurable φ)
    (unitNorm : ∀ᵐ x ∂μ, ‖φ x‖ = 1) (f : Lp ℂ 2 μ) :
    unitPhase_mul φ measurablePhase unitNorm f =ᵐ[μ] fun x => φ x * f x :=
  (unitPhase_memLp φ measurablePhase unitNorm f).coeFn_toLp

/-- Multiplication by a measurable unit phase on complex L² is a linear
isometric equivalence. It carries an ordinary Fourier basis to the basis with
the given boundary phase after transport to the interval. -/
noncomputable def unitPhaseLp (φ : Ω → ℂ) (measurablePhase : Measurable φ)
    (unitNorm : ∀ᵐ x ∂μ, ‖φ x‖ = 1) : Lp ℂ 2 μ ≃ₗᵢ[ℂ] Lp ℂ 2 μ := by
  let conjugatePhase : Ω → ℂ := fun x => star (φ x)
  have conjugateMeasurable : Measurable conjugatePhase :=
    Complex.continuous_conj.measurable.comp measurablePhase
  have conjugateNorm : ∀ᵐ x ∂μ, ‖conjugatePhase x‖ = 1 := by
    simpa only [conjugatePhase, norm_star] using unitNorm
  let forward := unitPhase_mul φ measurablePhase unitNorm
  let backward := unitPhase_mul conjugatePhase conjugateMeasurable conjugateNorm
  have unitProduct : ∀ᵐ x ∂μ, conjugatePhase x * φ x = 1 := by
    filter_upwards [unitNorm] with x hx
    change (starRingEnd ℂ) (φ x) * φ x = 1
    rw [← Complex.normSq_eq_conj_mul_self, Complex.normSq_eq_norm_sq, hx]
    norm_num
  refine
    { toFun := forward
      invFun := backward
      map_add' := ?_
      map_smul' := ?_
      left_inv := ?_
      right_inv := ?_
      norm_map' := ?_ }
  · intro f g
    apply Lp.ext
    filter_upwards [unitPhase_mul_ae φ measurablePhase unitNorm (f + g),
      unitPhase_mul_ae φ measurablePhase unitNorm f, unitPhase_mul_ae φ measurablePhase unitNorm g,
      Lp.coeFn_add f g, Lp.coeFn_add (forward f) (forward g)] with x hfg hf hg hadd hadd'
    change forward (f + g) x = (forward f + forward g) x
    rw [hfg, hadd', Pi.add_apply, hf, hg, hadd, Pi.add_apply, mul_add]
  · intro c f
    apply Lp.ext
    filter_upwards [unitPhase_mul_ae φ measurablePhase unitNorm (c • f),
      unitPhase_mul_ae φ measurablePhase unitNorm f, Lp.coeFn_smul c f,
      Lp.coeFn_smul c (forward f)] with x hcf hf hsmul hsmul'
    change forward (c • f) x = (c • forward f) x
    rw [hcf, hsmul', Pi.smul_apply, hf, hsmul, Pi.smul_apply]
    change φ x * (c * f x) = c * (φ x * f x)
    ring
  · intro f
    apply Lp.ext
    filter_upwards [unitPhase_mul_ae conjugatePhase conjugateMeasurable conjugateNorm (forward f),
      unitPhase_mul_ae φ measurablePhase unitNorm f, unitProduct] with x hback hfor hu
    change backward (forward f) x = f x
    rw [hback, hfor, ← mul_assoc, hu, one_mul]
  · intro f
    apply Lp.ext
    filter_upwards [unitPhase_mul_ae φ measurablePhase unitNorm (backward f),
      unitPhase_mul_ae conjugatePhase conjugateMeasurable conjugateNorm f,
      unitProduct] with x hfor hback hu
    change forward (backward f) x = f x
    rw [hfor, hback, ← mul_assoc, mul_comm (φ x), hu, one_mul]
  · intro f
    change ‖(unitPhase_memLp φ measurablePhase unitNorm f).toLp (fun x => φ x * f x)‖ = ‖f‖
    rw [Lp.norm_toLp, Lp.norm_def]
    congr 1
    apply eLpNorm_congr_norm_ae (unitPhase_memLp φ measurablePhase unitNorm f).aestronglyMeasurable
      (Lp.memLp f).aestronglyMeasurable
    filter_upwards [unitNorm] with x hx
    rw [norm_mul, hx, one_mul]

#print axioms unitPhaseLp

private noncomputable def circlePhase (period : ℝ) [Fact (0 < period)] (shift : ℝ) :
    AddCircle period → ℂ :=
  fun x => Complex.exp (Complex.I * shift * ((AddCircle.equivIoc period 0 x : ℝ) : ℂ))

private theorem circlePhase_measurable (period : ℝ) [Fact (0 < period)] (shift : ℝ) :
    Measurable (circlePhase period shift) := by
  have h : Measurable (fun x : AddCircle period => (AddCircle.equivIoc period 0 x : ℝ)) :=
    measurable_subtype_coe.comp (AddCircle.measurableEquivIoc period 0).measurable
  unfold circlePhase
  fun_prop

private theorem circlePhase_unit (period : ℝ) [Fact (0 < period)] (shift : ℝ) :
    ∀ᵐ x ∂(AddCircle.haarAddCircle : Measure (AddCircle period)),
      ‖circlePhase period shift x‖ = 1 := by
  refine Filter.Eventually.of_forall fun x => ?_
  simp [circlePhase, Complex.norm_exp, Complex.mul_re, Complex.mul_im]

/-- The frequency-shifted Fourier functions form a complete orthonormal basis
on one period with normalized Haar measure, using representatives in (0,L]. -/
noncomputable def shiftedCircleFourierBasis (period : ℝ) [Fact (0 < period)] (shift : ℝ) :
    HilbertBasis ℤ ℂ (Lp ℂ 2 (AddCircle.haarAddCircle : Measure (AddCircle period))) :=
  HilbertBasis.ofRepr <|
    (unitPhaseLp (circlePhase period shift) (circlePhase_measurable period shift)
      (circlePhase_unit period shift)).symm.trans
      (@fourierBasis period _).repr

theorem shiftedCircleFourierBasis_formula (period : ℝ) [Fact (0 < period)] (shift : ℝ) (k : ℤ) :
    shiftedCircleFourierBasis period shift k =ᵐ[(AddCircle.haarAddCircle :
      Measure (AddCircle period))]
      fun x => Complex.exp (Complex.I * (2 * Real.pi * k / period + shift) *
        ((AddCircle.equivIoc period 0 x : ℝ) : ℂ)) := by
  let U := unitPhaseLp (circlePhase period shift) (circlePhase_measurable period shift)
    (circlePhase_unit period shift)
  have convertBasis : shiftedCircleFourierBasis period shift k =
      U ((@fourierBasis period _) k) := by rfl
  rw [convertBasis]
  have hU : U ((@fourierBasis period _) k) =ᵐ[(AddCircle.haarAddCircle :
      Measure (AddCircle period))]
      (fun x => circlePhase period shift x * (@fourierBasis period _) k x) :=
    unitPhase_mul_ae (circlePhase period shift) (circlePhase_measurable period shift)
      (circlePhase_unit period shift) _
  have hb : (@fourierBasis period _) k =ᵐ[(AddCircle.haarAddCircle :
      Measure (AddCircle period))] fourier k := by
    simpa only [coe_fourierBasis] using
      (@coeFn_fourierLp period _ 2 _ k)
  filter_upwards [hU, hb] with x hu hfourier
  rw [hu, hfourier]
  have value : fourier k x =
      Complex.exp (2 * Real.pi * Complex.I * k * ((AddCircle.equivIoc period 0 x : ℝ) : ℂ) /
        period) := by
    calc
      fourier k x = fourier k (((AddCircle.equivIoc period 0 x : ℝ) : AddCircle period)) := by
        rw [AddCircle.coe_equivIoc]
      _ = _ := fourier_coe_apply
  rw [value, circlePhase, ← Complex.exp_add]
  congr 1
  ring

#print axioms shiftedCircleFourierBasis_formula

theorem circleFourierMode_boundary {period : ℝ} (positive : 0 < period) (k : ℤ)
    {shift sign : ℝ} (matched : (shift = 0 ∧ sign = 1) ∨
      (shift = Real.pi / period ∧ sign = -1)) :
    Complex.exp (Complex.I * (2 * Real.pi * k / period + shift) * period) = (sign : ℂ) := by
  have hperiod : (period : ℂ) ≠ 0 := by exact_mod_cast positive.ne'
  have split :
      Complex.I * (2 * (Real.pi : ℂ) * k / period + (shift : ℂ)) * period =
        (k : ℂ) * (2 * (Real.pi : ℂ) * Complex.I) + Complex.I * (shift : ℂ) * period := by
    field_simp [hperiod]
  rw [split, Complex.exp_add, Complex.exp_int_mul_two_pi_mul_I, one_mul]
  rcases matched with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
  · simp
  · rw [show Complex.I * ((Real.pi / period : ℝ) : ℂ) * period = (Real.pi : ℂ) * Complex.I by
      push_cast
      field_simp [hperiod]
    ]
    simp

#print axioms circleFourierMode_boundary
