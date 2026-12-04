import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.PSeries
import Mathlib.Tactic

open Complex intervalIntegral

private lemma boundaryFactors (q s : ℂ) (hq : q ≠ 0) (hs : s ^ 2 = 1)
    (hden : 1 - s * q ≠ 0) :
    let c := s * q / (1 - s * q)
    c * (s * q - 1) = -(s * q) ∧ c * (s * q⁻¹ - 1) = 1 := by
  dsimp
  constructor
  · field_simp
    ring
  · field_simp
    linear_combination hs

/-- At a compatible frequency, the original and image edge terms cancel exactly
when the periodized exponential kernel acts on a Fourier mode. -/
private theorem modeBoundaryCancellation (a frequency : ℝ) (ha : 0 < a)
    (s q U pos neg : ℂ) (hs : s ^ 2 = 1) (hq : q ≠ 0) (hden : 1 - s * q ≠ 0) :
    let p := (a : ℂ) + I * frequency
    let m := -(a : ℂ) + I * frequency
    let c := s * q / (1 - s * q)
    ((U - neg) / p + (s * q * pos - U) / m) +
      (c * neg * (s * q⁻¹ - 1) / p + c * pos * (s * q - 1) / m) =
      ((2 * a / (a ^ 2 + frequency ^ 2) : ℝ) : ℂ) * U := by
  dsimp
  obtain ⟨h₁, h₂⟩ := boundaryFactors q s hq hs hden
  have p_ne : (a : ℂ) + I * frequency ≠ 0 := by
    intro eq
    have e := congrArg Complex.re eq
    simp at e
    linarith
  have m_ne : -(a : ℂ) + I * frequency ≠ 0 := by
    intro eq
    have e := congrArg Complex.re eq
    simp at e
    linarith
  rw [show s * q / (1 - s * q) * neg * (s * q⁻¹ - 1) = neg by rw [mul_comm _ neg, mul_assoc, h₂, mul_one],
      show s * q / (1 - s * q) * pos * (s * q - 1) = -(s * q) * pos by rw [mul_comm _ pos, mul_assoc, h₁, mul_comm]]
  have hsq : (a ^ 2 + frequency ^ 2 : ℝ) ≠ 0 := by positivity
  have hsqC : (a : ℂ) ^ 2 + (frequency : ℂ) ^ 2 ≠ 0 := by exact_mod_cast hsq
  have hI : I ^ 2 = (-1 : ℂ) := Complex.I_sq
  push_cast
  field_simp [p_ne, m_ne, hsqC]
  linear_combination -(2 * (a : ℂ) * U * (frequency : ℂ) ^ 2) * hI

private theorem exponentialMultiply (a frequency x y : ℝ) :
    Complex.exp ((a : ℂ) * x) * Complex.exp (((-a : ℝ) + I * frequency) * y) =
      Complex.exp ((a : ℂ) * (x - y)) * Complex.exp (I * frequency * y) := by
  rw [← Complex.exp_add, ← Complex.exp_add]
  congr 1
  push_cast
  ring

private theorem integrateSeparableMode (a frequency x lower upper : ℝ) (ha : a ≠ 0) :
    (∫ y : ℝ in lower..upper,
      Complex.exp ((a : ℂ) * (x - y)) * Complex.exp (I * frequency * y)) =
      Complex.exp ((a : ℂ) * x) *
        ((Complex.exp (((-a : ℝ) + I * frequency) * upper) -
          Complex.exp (((-a : ℝ) + I * frequency) * lower)) /
        ((-a : ℝ) + I * frequency)) := by
  have hcoef : ((-a : ℝ) + I * frequency : ℂ) ≠ 0 := by
    intro hz
    have hreal := congrArg Complex.re hz
    simp at hreal
    exact ha hreal
  simp_rw [← exponentialMultiply]
  rw [intervalIntegral.integral_const_mul, integral_exp_mul_complex hcoef]

/-- The exact Fourier multiplier of the periodized exponential term on a literal
interval. Compatibility is stated as the boundary equation for the Fourier mode. -/
theorem periodized_exponential_fourierMode {a length frequency x : ℝ}
    (ha : 0 < a) (hl : 0 < length) (hx : x ∈ Set.Icc 0 length)
    {sign : ℂ} (hs : sign ^ 2 = 1) (boundary : Complex.exp (I * frequency * length) = sign) :
    let q := Complex.exp (-(a : ℂ) * length)
    let c := sign * q / (1 - sign * q)
    (∫ y : ℝ in 0..length,
      (Complex.exp (-(a : ℂ) * |x-y|) +
        c * (Complex.exp ((a : ℂ) * (x-y)) + Complex.exp (-(a : ℂ) * (x-y)))) *
          Complex.exp (I * frequency * y)) =
      ((2 * a / (a ^ 2 + frequency ^ 2) : ℝ) : ℂ) *
        Complex.exp (I * frequency * x) := by
  dsimp only
  let q := Complex.exp (-(a : ℂ) * length)
  let c := sign * q / (1 - sign * q)
  let E (y : ℝ) := Complex.exp (I * frequency * y)
  let K (y : ℝ) := Complex.exp (-(a : ℂ) * |x-y|) * E y
  let P (y : ℝ) := Complex.exp ((a : ℂ) * (x-y)) * E y
  let M (y : ℝ) := Complex.exp (-(a : ℂ) * (x-y)) * E y
  have hK : Continuous K := by unfold K E; fun_prop
  have hP : Continuous P := by unfold P E; fun_prop
  have hM : Continuous M := by unfold M E; fun_prop
  have split :
      (∫ y in (0 : ℝ)..length, (Complex.exp (-(a : ℂ) * |x-y|) +
        c * (Complex.exp ((a : ℂ) * (x-y)) + Complex.exp (-(a : ℂ) * (x-y)))) * E y) =
        (∫ y in (0 : ℝ)..x, M y) + (∫ y in x..length, P y) +
          c * ((∫ y in (0 : ℝ)..length, P y) + (∫ y in (0 : ℝ)..length, M y)) := by
    have expand (y : ℝ) :
        (Complex.exp (-(a : ℂ) * |x-y|) +
          c * (Complex.exp ((a : ℂ) * (x-y)) + Complex.exp (-(a : ℂ) * (x-y)))) * E y =
        K y + c * (P y + M y) := by dsimp [K, P, M]; ring
    simp_rw [expand]
    have hjoin := intervalIntegral.integral_add_adjacent_intervals
      (hK.intervalIntegrable (μ := MeasureTheory.volume) 0 x)
      (hK.intervalIntegrable x length)
    have hlow : (∫ y in (0 : ℝ)..x, K y) = ∫ y in (0 : ℝ)..x, M y := by
      apply intervalIntegral.integral_congr
      rw [Set.uIcc_of_le hx.1]
      intro y hy
      simp only [K, M, abs_of_nonneg (sub_nonneg.mpr hy.2), Complex.ofReal_sub]
    have hhigh : (∫ y in x..length, K y) = ∫ y in x..length, P y := by
      apply intervalIntegral.integral_congr
      rw [Set.uIcc_of_le hx.2]
      intro y hy
      simp only [K, P, abs_of_nonpos (sub_nonpos.mpr hy.1), Complex.ofReal_neg, Complex.ofReal_sub]
      rw [neg_mul_neg]
    have hA : IntervalIntegrable (fun y => c * (P y + M y)) MeasureTheory.volume 0 length :=
      ((hP.add hM).const_mul _).intervalIntegrable _ _
    rw [intervalIntegral.integral_add (hK.intervalIntegrable 0 length) hA,
      intervalIntegral.integral_const_mul,
      intervalIntegral.integral_add (hP.intervalIntegrable 0 length) (hM.intervalIntegrable 0 length),
      ← hjoin, hlow, hhigh]
  rw [split]
  simp only [M, P, E, ← Complex.ofReal_neg, integrateSeparableMode _ _ _ _ _ ha.ne',
    integrateSeparableMode _ _ _ _ _ (neg_ne_zero.mpr ha.ne')]
  have plusExp (y : ℝ) :
      Complex.exp (((a : ℂ) + I * frequency) * y) =
        Complex.exp ((a : ℂ) * y) * E y := by
    rw [add_mul, Complex.exp_add]
  have minusExp (y : ℝ) :
      Complex.exp ((-(a : ℂ) + I * frequency) * y) =
        Complex.exp (-(a : ℂ) * y) * E y := by
    rw [add_mul, Complex.exp_add]
  simp only [neg_neg, Complex.ofReal_neg, plusExp, minusExp, E, Complex.ofReal_zero, mul_zero,
    Complex.exp_zero, boundary]
  have hq : q ≠ 0 := Complex.exp_ne_zero _
  have hqinv : Complex.exp ((a : ℂ) * length) = q⁻¹ := by
    simp only [q, neg_mul, Complex.exp_neg, inv_inv]
  have hcancel := modeBoundaryCancellation a frequency ha sign q (E x)
    (Complex.exp ((a : ℂ) * x)) (Complex.exp (-(a : ℂ) * x)) hs hq
  have habs : ‖sign‖ = 1 := by
    have h := congrArg norm hs
    rw [norm_pow, norm_one] at h
    nlinarith [norm_nonneg sign]
  have hden : 1 - sign * q ≠ 0 := by
    intro hz
    have hn := congrArg norm (sub_eq_zero.mp hz)
    rw [norm_one, norm_mul, habs, one_mul] at hn
    have hqNorm : ‖q‖ < 1 := by
      dsimp [q]
      rw [Complex.norm_exp]
      apply Real.exp_lt_one_iff.mpr
      simp
      exact mul_pos ha hl
    linarith
  specialize hcancel hden
  dsimp only at hcancel
  rw [← hqinv] at hcancel
  have prod : Complex.exp (-(a : ℂ) * x) * Complex.exp ((a : ℂ) * x) = 1 := by
    rw [← Complex.exp_add]
    simp only [neg_mul, neg_add_cancel, Complex.exp_zero]
  change _ = ((2 * a / (a ^ 2 + frequency ^ 2) : ℝ) : ℂ) * E x
  rw [← hcancel]
  dsimp only [c, q, E]
  linear_combination
    (Complex.exp (I * frequency * x) *
      (((a : ℂ) + I * frequency)⁻¹ - (-(a : ℂ) + I * frequency)⁻¹)) * prod

#print axioms periodized_exponential_fourierMode

/-- The full nonnegative Gamma weights on a compatible circle mode are summable. -/
theorem gamma_weights_summable (frequency : ℝ) :
    Summable (fun n : ℕ =>
      let a : ℝ := n + 1 / 2
      2 * frequency ^ 2 / (a * (a ^ 2 + frequency ^ 2))) := by
  have majorant : Summable (fun n : ℕ => (16 * frequency ^ 2) * (1 / ((n : ℝ) + 1) ^ 2)) := by
    have hs := (summable_nat_add_iff (f := fun n : ℕ => 1 / (n : ℝ) ^ 2) 1).2
      (Real.summable_one_div_nat_pow.mpr (by norm_num : 1 < (2 : ℕ)))
    simpa only [Nat.cast_add, Nat.cast_one] using hs.mul_left (16 * frequency ^ 2)
  refine Summable.of_nonneg_of_le (fun n => by positivity) (fun n => ?_) majorant
  let a : ℝ := (n : ℝ) + 1 / 2
  have ha : 0 < a := by dsimp [a]; positivity
  have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  have hhalf : (1 / 2 : ℝ) ≤ a := by dsimp [a]; linarith
  have hb : (n : ℝ) + 1 ≤ 2 * a := by dsimp [a]; linarith
  have hbpos : 0 < (n : ℝ) + 1 := by positivity
  have hbq : ((n : ℝ) + 1) ^ 2 ≤ 4 * a ^ 2 := by
    nlinarith [mul_le_mul_of_nonneg_right hb hbpos.le, mul_le_mul_of_nonneg_left hb (by positivity : 0 ≤ 2 * a)]
  have hmajor : ((n : ℝ) + 1) ^ 2 ≤ 8 * (a * (a ^ 2 + frequency ^ 2)) := by
    nlinarith [hbq, mul_nonneg (sub_nonneg.mpr hhalf) (sq_nonneg a),
      mul_nonneg ha.le (sq_nonneg frequency)]
  change 2 * frequency ^ 2 / (a * (a ^ 2 + frequency ^ 2)) ≤
    (16 * frequency ^ 2) * (1 / ((n : ℝ) + 1) ^ 2)
  rw [mul_one_div]
  apply (div_le_div_iff₀ (by positivity) (by positivity)).2
  nlinarith [mul_le_mul_of_nonneg_right hmajor (sq_nonneg frequency)]

#print axioms gamma_weights_summable

/-- The full periodized Gamma response on a compatible mode is its convergent
half-integer multiplier series times that same mode. -/
theorem periodized_gamma_fourierMode {length frequency x : ℝ}
    (hl : 0 < length) (hx : x ∈ Set.Icc 0 length)
    {sign : ℂ} (hs : sign ^ 2 = 1) (boundary : Complex.exp (I * frequency * length) = sign) :
    let a (n : ℕ) : ℝ := (n : ℝ) + 1 / 2
    let q (n : ℕ) := Complex.exp (-(a n : ℂ) * length)
    let c (n : ℕ) := sign * q n / (1 - sign * q n)
    HasSum (fun n : ℕ =>
      ((2 / a n : ℝ) : ℂ) * Complex.exp (I * frequency * x) -
        ∫ y : ℝ in 0..length,
          (Complex.exp (-(a n : ℂ) * |x - y|) +
            c n * (Complex.exp ((a n : ℂ) * (x - y)) + Complex.exp (-(a n : ℂ) * (x - y)))) *
              Complex.exp (I * frequency * y))
      ((↑((∑' n : ℕ, 2 * frequency ^ 2 / (a n * (a n ^ 2 + frequency ^ 2))) : ℝ) : ℂ) *
        Complex.exp (I * frequency * x)) := by
  dsimp only
  let a (n : ℕ) : ℝ := (n : ℝ) + 1 / 2
  let q (n : ℕ) := Complex.exp (-(a n : ℂ) * length)
  let c (n : ℕ) := sign * q n / (1 - sign * q n)
  let mode (y : ℝ) := Complex.exp (I * frequency * y)
  have pointwise (n : ℕ) :
      ((2 / a n : ℝ) : ℂ) * mode x -
          (∫ y : ℝ in 0..length,
          (Complex.exp (-(a n : ℂ) * |x - y|) +
            c n * (Complex.exp ((a n : ℂ) * (x - y)) + Complex.exp (-(a n : ℂ) * (x - y)))) *
              mode y) =
        ((2 * frequency ^ 2 / (a n * (a n ^ 2 + frequency ^ 2)) : ℝ) : ℂ) * mode x := by
    have ha : 0 < a n := by dsimp [a]; positivity
    have hsquare : a n ^ 2 + frequency ^ 2 ≠ 0 := by positivity
    have hint := periodized_exponential_fourierMode (a := a n) ha hl hx hs boundary
    dsimp only at hint
    change _ - (∫ y : ℝ in 0..length, _) = _
    rw [show (∫ y : ℝ in 0..length,
          (Complex.exp (-(a n : ℂ) * |x - y|) +
            c n * (Complex.exp ((a n : ℂ) * (x - y)) + Complex.exp (-(a n : ℂ) * (x - y)))) *
              mode y) = _ from hint,
      ← sub_mul, ← Complex.ofReal_sub]
    congr 2
    field_simp [ha.ne', hsquare]
    ring
  have h := (Complex.ofRealCLM.hasSum (gamma_weights_summable frequency).hasSum).mul_right (mode x)
  simp only [Complex.ofRealCLM_apply] at h
  simpa only [← pointwise, a, q, c, mode] using h

#print axioms periodized_gamma_fourierMode
