import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Tactic

open Complex MeasureTheory

theorem shiftFourierOffDiagonalProbe {length displacement rowFreq columnFreq : ℝ}
    (length_ne_zero : length ≠ 0) (frequency_ne : columnFreq - rowFreq ≠ 0)
    (period : Complex.exp (((↑(columnFreq - rowFreq) : ℂ) * I) * (↑length : ℂ)) = 1) :
    ((Complex.exp ((↑(columnFreq * displacement) : ℂ) * I) +
        Complex.exp ((↑(-(rowFreq * displacement)) : ℂ) * I)) *
      (∫ x : ℝ in 0..(length - displacement),
        Complex.exp (((↑(columnFreq - rowFreq) : ℂ) * I) * (↑x : ℂ)))) /
        (2 * (↑length : ℂ)) =
      (↑(Real.sin (rowFreq * displacement) - Real.sin (columnFreq * displacement)) : ℂ) /
        ((↑(columnFreq - rowFreq) : ℂ) * (↑length : ℂ)) := by
  have freqC : (↑(columnFreq - rowFreq) : ℂ) ≠ 0 :=
    Complex.ofReal_ne_zero.mpr frequency_ne
  have lengthC : (↑length : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr length_ne_zero
  have prod_ne : (↑(columnFreq - rowFreq) : ℂ) * I ≠ 0 :=
    mul_ne_zero freqC I_ne_zero
  rw [integral_exp_mul_complex prod_ne]
  have end_exp :
      Complex.exp (((↑(columnFreq - rowFreq) : ℂ) * I) *
        (↑(length - displacement) : ℂ)) =
      Complex.exp ((↑((rowFreq - columnFreq) * displacement) : ℂ) * I) := by
    have harg :
        (((↑(columnFreq - rowFreq) : ℂ) * I) * (↑(length - displacement) : ℂ)) =
        ((↑(columnFreq - rowFreq) : ℂ) * I) * (↑length : ℂ) +
          (↑((rowFreq - columnFreq) * displacement) : ℂ) * I := by
      push_cast
      ring
    rw [harg, Complex.exp_add, period, one_mul]
  rw [end_exp]
  simp only [Complex.ofReal_zero, mul_zero, Complex.exp_zero]
  have positive_product :
      Complex.exp ((↑(columnFreq * displacement) : ℂ) * I) *
        Complex.exp ((↑((rowFreq - columnFreq) * displacement) : ℂ) * I) =
      Complex.exp ((↑(rowFreq * displacement) : ℂ) * I) := by
    rw [← Complex.exp_add]
    congr 1
    push_cast
    ring
  have negative_product :
      Complex.exp ((↑(-(rowFreq * displacement)) : ℂ) * I) *
        Complex.exp ((↑((rowFreq - columnFreq) * displacement) : ℂ) * I) =
      Complex.exp ((↑(-(columnFreq * displacement)) : ℂ) * I) := by
    rw [← Complex.exp_add]
    congr 1
    push_cast
    ring
  have numerator :
      (Complex.exp ((↑(columnFreq * displacement) : ℂ) * I) +
        Complex.exp ((↑(-(rowFreq * displacement)) : ℂ) * I)) *
      (Complex.exp ((↑((rowFreq - columnFreq) * displacement) : ℂ) * I) - 1) =
      2 * I * (↑(Real.sin (rowFreq * displacement) - Real.sin (columnFreq * displacement)) : ℂ) := by
    rw [add_mul, mul_sub, mul_sub, positive_product, negative_product]
    simp only [mul_one, Complex.exp_mul_I, Complex.ofReal_neg, Complex.cos_neg,
      Complex.sin_neg, Complex.ofReal_sub, Complex.ofReal_sin]
    ring
  rw [← mul_div_assoc, numerator]
  field_simp [freqC, lengthC, Complex.I_ne_zero]

#print axioms shiftFourierOffDiagonalProbe

noncomputable def zeroExtendedShiftEntryProbe
    (length displacement rowFreq columnFreq : ℝ) : ℂ :=
  (Complex.exp ((↑(columnFreq * displacement) : ℂ) * I) *
       (∫ x : ℝ in 0..(length - displacement),
         Complex.exp (((↑(columnFreq - rowFreq) : ℂ) * I) * (↑x : ℂ))) +
   Complex.exp ((↑(-(columnFreq * displacement)) : ℂ) * I) *
       (∫ x : ℝ in displacement..length,
         Complex.exp (((↑(columnFreq - rowFreq) : ℂ) * I) * (↑x : ℂ)))) /
    (2 * (↑length : ℂ))

private theorem shiftedIntegral {length displacement : ℝ} (frequency : ℂ) :
    (∫ x : ℝ in displacement..length, Complex.exp (frequency * (↑x : ℂ))) =
      Complex.exp (frequency * (↑displacement : ℂ)) *
        (∫ x : ℝ in 0..(length - displacement), Complex.exp (frequency * (↑x : ℂ))) := by
  have translated := intervalIntegral.integral_comp_add_right
    (f := fun x : ℝ => Complex.exp (frequency * (↑x : ℂ)))
    (a := 0) (b := length - displacement) displacement
  rw [zero_add, sub_add_cancel] at translated
  rw [← translated]
  have integrand (x : ℝ) :
      Complex.exp (frequency * (↑(x + displacement) : ℂ)) =
        Complex.exp (frequency * (↑displacement : ℂ)) *
          Complex.exp (frequency * (↑x : ℂ)) := by
    rw [Complex.ofReal_add, mul_add, Complex.exp_add, mul_comm]
  simp_rw [integrand, intervalIntegral.integral_const_mul]

private theorem zeroExtendedShiftEntryFactored {length displacement rowFreq columnFreq : ℝ} :
    zeroExtendedShiftEntryProbe length displacement rowFreq columnFreq =
      ((Complex.exp ((↑(columnFreq * displacement) : ℂ) * I) +
          Complex.exp ((↑(-(rowFreq * displacement)) : ℂ) * I)) *
        (∫ x : ℝ in 0..(length - displacement),
          Complex.exp (((↑(columnFreq - rowFreq) : ℂ) * I) * (↑x : ℂ)))) /
        (2 * (↑length : ℂ)) := by
  have phase :
      Complex.exp ((↑(-(columnFreq * displacement)) : ℂ) * I) *
          Complex.exp (((↑(columnFreq - rowFreq) : ℂ) * I) * (↑displacement : ℂ)) =
        Complex.exp ((↑(-(rowFreq * displacement)) : ℂ) * I) := by
    rw [← Complex.exp_add]
    congr 1
    push_cast
    ring
  rw [zeroExtendedShiftEntryProbe,
    shiftedIntegral (length := length) (displacement := displacement), ← mul_assoc, phase, ← add_mul]

noncomputable def intervalFrequencyProbe (length offset : ℝ) (index : ℤ) : ℝ :=
  2 * Real.pi * ((index : ℝ) + offset) / length

theorem zeroExtendedShiftEntryOffDiagonalProbe {length displacement offset : ℝ}
    (positive_length : 0 < length) {row column : ℤ} (distinct : column ≠ row) :
    zeroExtendedShiftEntryProbe length displacement (intervalFrequencyProbe length offset row)
          (intervalFrequencyProbe length offset column) =
      (↑(Real.sin (intervalFrequencyProbe length offset row * displacement) -
          Real.sin (intervalFrequencyProbe length offset column * displacement)) : ℂ) /
        (2 * (Real.pi : ℂ) * (↑(column - row) : ℂ)) := by
  set rowFreq := intervalFrequencyProbe length offset row
  set columnFreq := intervalFrequencyProbe length offset column
  have relation : (columnFreq - rowFreq) * length = 2 * Real.pi * ((column - row : ℤ) : ℝ) := by
    dsimp [rowFreq, columnFreq, intervalFrequencyProbe]
    push_cast
    field_simp [positive_length.ne']
    ring
  have relationC : (↑(columnFreq - rowFreq) : ℂ) * (↑length : ℂ) =
      2 * (Real.pi : ℂ) * (↑(column - row) : ℂ) := by
    exact_mod_cast relation
  have frequency_ne : columnFreq - rowFreq ≠ 0 := by
    intro equal
    rw [equal, zero_mul] at relation
    have index_ne : ((column - row : ℤ) : ℝ) ≠ 0 := by
      exact_mod_cast sub_ne_zero.mpr distinct
    exact (mul_ne_zero (mul_ne_zero two_ne_zero Real.pi_ne_zero) index_ne) relation.symm
  have period :
      Complex.exp (((↑(columnFreq - rowFreq) : ℂ) * I) * (↑length : ℂ)) = 1 := by
    rw [mul_right_comm, relationC]
    convert Complex.exp_int_mul_two_pi_mul_I (column - row) using 2
    ring
  rw [zeroExtendedShiftEntryFactored,
    shiftFourierOffDiagonalProbe positive_length.ne' frequency_ne period, relationC]

theorem zeroExtendedShiftEntryDiagonalProbe {length displacement freq : ℝ}
    (positive_length : 0 < length) :
    zeroExtendedShiftEntryProbe length displacement freq freq =
      (↑((1 - displacement / length) * Real.cos (freq * displacement)) : ℂ) := by
  have lengthC : (↑length : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr positive_length.ne'
  rw [zeroExtendedShiftEntryFactored]
  simp only [sub_self, Complex.ofReal_zero, zero_mul, Complex.exp_zero,
    intervalIntegral.integral_const, sub_zero, Complex.real_smul, mul_one]
  push_cast
  simp only [Complex.exp_mul_I, Complex.cos_neg, Complex.sin_neg]
  field_simp [lengthC]
  ring

#print axioms zeroExtendedShiftEntryOffDiagonalProbe
#print axioms zeroExtendedShiftEntryDiagonalProbe

open scoped BigOperators

noncomputable def finiteSignedArithmeticEntryProbe {ι : Type*} (indices : Finset ι)
    (coefficient displacement : ι → ℝ) (length offset : ℝ) (row column : ℤ) : ℂ :=
  ∑ n ∈ indices, (coefficient n : ℂ) *
    zeroExtendedShiftEntryProbe length (displacement n) (intervalFrequencyProbe length offset row)
      (intervalFrequencyProbe length offset column)

theorem finiteSignedArithmeticEntryOffDiagonalProbe {ι : Type*} (indices : Finset ι)
    (coefficient displacement : ι → ℝ) {length offset : ℝ} (positive_length : 0 < length)
    {row column : ℤ} (distinct : column ≠ row) :
    finiteSignedArithmeticEntryProbe indices coefficient displacement length offset row column =
      (↑((∑ n ∈ indices, coefficient n *
          Real.sin (intervalFrequencyProbe length offset row * displacement n)) -
        ∑ n ∈ indices, coefficient n *
          Real.sin (intervalFrequencyProbe length offset column * displacement n)) : ℂ) /
            (2 * (Real.pi : ℂ) * (↑(column - row) : ℂ)) := by
  simp only [finiteSignedArithmeticEntryProbe,
    zeroExtendedShiftEntryOffDiagonalProbe positive_length distinct, Complex.ofReal_sub,
    Complex.ofReal_sum, Complex.ofReal_mul, ← Finset.sum_sub_distrib]
  rw [Finset.sum_div]
  apply Finset.sum_congr rfl
  intro n hn
  rw [← mul_div_assoc, mul_sub]

theorem finiteSignedArithmeticEntryDiagonalProbe {ι : Type*} (indices : Finset ι)
    (coefficient displacement : ι → ℝ) {length offset : ℝ} (positive_length : 0 < length)
    (row : ℤ) :
    finiteSignedArithmeticEntryProbe indices coefficient displacement length offset row row =
      (↑(∑ n ∈ indices, coefficient n * ((1 - displacement n / length) *
        Real.cos (intervalFrequencyProbe length offset row * displacement n))) : ℂ) := by
  simp only [finiteSignedArithmeticEntryProbe, zeroExtendedShiftEntryDiagonalProbe positive_length,
    Complex.ofReal_sum, Complex.ofReal_mul]

#print axioms finiteSignedArithmeticEntryOffDiagonalProbe
#print axioms finiteSignedArithmeticEntryDiagonalProbe
