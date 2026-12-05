# Upstream frozen signatures and definitions

Inspected `origin/dev` at `a3c30296b86bd92bfd0a19a808c2cf2281f482fb` in the local trureturing repository. Both the local remote-tracking ref and the live remote advertised this SHA.

## `observable_chart_phase_recovery`

- GID `D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSDensityRecovery.observable_chart_phase_recovery`

- Frozen JSON module-level `statement_id` `sha256:52929273732380a55e32c58e68b23f1f1a4b342aa1015e6688c605a09cb6be07`

- Frozen declaration key `ns(ns(ns(ns(ns(ns(n0,2:D5),2:S3),7:Quantum),14:TensorNetworks),30:OpenBoundaryMPSDensityRecovery),31:observable_chart_phase_recovery)`, kind `theorem`

~~~lean
theorem observable_chart_phase_recovery (m : ℕ) (ψ φ : Word (3 + m) → ℂ)
    (hψ : ψ ∈ openBoundaryMPS (3 + m)) (hφ : φ ∈ openBoundaryMPS (3 + m))
    (hc : ObservableChart m ψ) :
    rawPrefix 3 m φ = rawPrefix 3 m ψ ↔ ∃ z : ℂ, ‖z‖ = 1 ∧ φ = z • ψ
~~~

[Lean source](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSDensityRecovery.lean) · [Frozen JSON](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/Golden/Frozen/state/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSDensityRecovery.lean.json)

## `intrinsic_interior_recovery`

- GID `D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSInteriorGenericity.intrinsic_interior_recovery`

- Frozen JSON module-level `statement_id` `sha256:7ba2a211e3056533ae92090b68758586e972c6c1214e36c7759a2a41bda4b66d`

- Frozen declaration key `ns(ns(ns(ns(ns(ns(n0,2:D5),2:S3),7:Quantum),14:TensorNetworks),33:OpenBoundaryMPSInteriorGenericity),27:intrinsic_interior_recovery)`, kind `theorem`

~~~lean
theorem intrinsic_interior_recovery (m : ℕ) (hm : 2 ≤ m) : intrinsicInteriorRecovery m
~~~

[Lean source](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSInteriorGenericity.lean) · [Frozen JSON](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/Golden/Frozen/state/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSInteriorGenericity.lean.json)

## Definitions and imported helpers

The density module directly imports `OpenBoundaryMPSMarginalBirationality` and `PeriodicMPSParentIntersection`. The interior module directly imports `OpenBoundaryMPSIntrinsicQ2Fiber` and `OpenBoundaryMPSInteriorCommonCore`. The intrinsic fiber imports `OpenBoundaryMPSQ2PolynomialFiber`, which imports `OpenBoundaryMPSDensityGenericity`, `OpenBoundaryMPSQuotient`, and `D5.S3.Geometry.PolynomialLocalFiber`. The quotient imports density genericity, which imports density recovery, two-site minimality and common phase polynomials. Two-site minimality imports density recovery and `D5.S3.Geometry.C1LocalFiber` as well as Mathlib. The interior common-core module also imports Mathlib and `D5.S3.Quantum.Schatten.RankOneHadamard`.

### `OpenBoundaryMPSMarginalBirationality`

~~~lean
/-- Coherent amplitudes with independent left and right boundary vectors. -/
def mpsState (n : ℕ) (a₀ a₁ : Matrix (Fin 2) (Fin 2) ℂ)
    (b₀ b₁ : Fin 2 → ℂ) : (Fin n → Fin 2) → ℂ :=
  fun w => dotProduct b₀
    ((List.ofFn fun j => (![a₀, a₁] : Fin 2 → Matrix (Fin 2) (Fin 2) ℂ) (w j)).prod
      *ᵥ b₁)

/-- The source's open-boundary, translation-invariant binary bond-two model. -/
def openBoundaryMPS (n : ℕ) : Set ((Fin n → Fin 2) → ℂ) :=
  {ψ | ∃ a₀ a₁ b₀ b₁, ψ = mpsState n a₀ a₁ b₀ b₁}

def coordinate (i j k : Fin 2) : MvPolynomial (Fin 3 → Fin 2) ℂ :=
  MvPolynomial.X ![i, j, k]
def kernelMatrix : Matrix (Fin 4) (Fin 4) (MvPolynomial (Fin 3 → Fin 2) ℂ) :=
  !![coordinate 0 0 0, coordinate 0 0 1, -coordinate 0 0 0, -coordinate 1 0 0;
     coordinate 0 1 0, coordinate 0 1 1, -coordinate 0 0 1, -coordinate 1 0 1;
     coordinate 1 0 0, coordinate 1 0 1, -coordinate 0 1 0, -coordinate 1 1 0;
     coordinate 1 1 0, coordinate 1 1 1, -coordinate 0 1 1, -coordinate 1 1 1]
def kernelMinor : Matrix (Fin 3) (Fin 3) (MvPolynomial (Fin 3 → Fin 2) ℂ) :=
  kernelMatrix.submatrix (Fin.castLE (by omega)) (Fin.castLE (by omega))
def minorPoly : MvPolynomial (Fin 3 → Fin 2) ℂ := kernelMinor.det
def cramerNumerator : Fin 3 → MvPolynomial (Fin 3 → Fin 2) ℂ :=
  kernelMinor.cramer (fun i => -kernelMatrix (Fin.castLE (by omega) i) 3)
def leftNumerator : Fin 2 → MvPolynomial (Fin 3 → Fin 2) ℂ :=
  ![cramerNumerator 2, minorPoly]
private def rightKernelNumerator : Fin 2 → MvPolynomial (Fin 3 → Fin 2) ℂ :=
  ![cramerNumerator 0, cramerNumerator 1]
def slicePoly (j : Fin 2) :
    Matrix (Fin 2) (Fin 2) (MvPolynomial (Fin 3 → Fin 2) ℂ) :=
  fun i k => coordinate i j k
def basisNumerator :
    Matrix (Fin 2) (Fin 2) (MvPolynomial (Fin 3 → Fin 2) ℂ) :=
  fun i k => dotProduct leftNumerator (fun j => coordinate j i k)
def matrixNumerator (j : Fin 2) :
    Matrix (Fin 2) (Fin 2) (MvPolynomial (Fin 3 → Fin 2) ℂ) :=
  slicePoly j * basisNumerator.adjugate
def sumNumerator :
    Matrix (Fin 2) (Fin 2) (MvPolynomial (Fin 3 → Fin 2) ℂ) :=
  matrixNumerator 0 + matrixNumerator 1
private def boundaryNumerator : Fin 2 → MvPolynomial (Fin 3 → Fin 2) ℂ :=
  basisNumerator *ᵥ rightKernelNumerator
def chartPoly : MvPolynomial (Fin 3 → Fin 2) ℂ :=
  minorPoly * basisNumerator.det * sumNumerator.det *
    (coordinate 0 0 0 * coordinate 1 0 1 - coordinate 0 0 1 * coordinate 1 0 0) *
    (coordinate 0 0 0 * coordinate 0 1 1 - coordinate 0 0 1 * coordinate 0 1 0)

def reconstructedLeft (t : (Fin 3 → Fin 2) → ℂ) : Fin 2 → ℂ :=
  fun i => MvPolynomial.eval t (leftNumerator i) / MvPolynomial.eval t minorPoly
private def reconstructedKernel (t : (Fin 3 → Fin 2) → ℂ) : Fin 2 → ℂ :=
  fun i => MvPolynomial.eval t (rightKernelNumerator i) / MvPolynomial.eval t minorPoly
private def reconstructedBasis (t : (Fin 3 → Fin 2) → ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  fun i k => MvPolynomial.eval t (basisNumerator i k) / MvPolynomial.eval t minorPoly
def reconstructedMatrix (t : (Fin 3 → Fin 2) → ℂ) (j : Fin 2) :
    Matrix (Fin 2) (Fin 2) ℂ :=
  Matrix.of (fun i k => t ![i, j, k]) * (reconstructedBasis t)⁻¹
~~~

[Lines 20–30](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSMarginalBirationality.lean#L20-L30) · [Lines 162–195](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSMarginalBirationality.lean#L162-L195) · [Lines 207–215](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSMarginalBirationality.lean#L207-L215)

### `PeriodicMPSParentIntersection`

~~~lean
abbrev Bond := Matrix (Fin 2) (Fin 2) ℂ
abbrev Word (n : ℕ) := Fin n → Fin 2

def wordMatrix (A : Fin 2 → Bond) {n : ℕ} (w : Word n) : Bond :=
  (List.ofFn fun i => A (w i)).prod

def gamma (A : Fin 2 → Bond) (n : ℕ) (X : Bond) (w : Word n) : ℂ :=
  (X * wordMatrix A w).trace

def TwoSiteSpanning (A : Fin 2 → Bond) : Prop :=
  Submodule.span ℂ (Set.range fun p : Fin 2 × Fin 2 => A p.1 * A p.2) = ⊤
~~~

[Lines 31–41](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/PeriodicMPSParentIntersection.lean#L31-L41)

### `OpenBoundaryMPSDensityRecovery`

~~~lean
/-- Amplitude columns obtained by separating a prefix from its actual complement. -/
def amplitudeColumns (k m : ℕ) (ψ : Word (k + m) → ℂ) :
    Matrix (Word k) (Word m) ℂ := fun u b => ψ (Fin.append u b)

/-- Raw prefix partial trace: sum of amplitudes times conjugate amplitudes. -/
def rawPrefix (k m : ℕ) (ψ : Word (k + m) → ℂ) :
    Matrix (Word k) (Word k) ℂ :=
  amplitudeColumns k m ψ * (amplitudeColumns k m ψ)ᴴ

def transfer (A : Fin 2 → Bond) (X : Bond) : Bond :=
  ∑ i : Fin 2, A i * X * (A i)ᴴ

/-- The canonical core supplied by the coherent three-site reconstruction. -/
def canonicalCore (t : Word 3 → ℂ) : Fin 2 → Bond := reconstructedMatrix t

def ObservableChart (m : ℕ) (ψ : Word (3 + m) → ℂ) : Prop :=
  ∃ v : Word 3 → ℂ,
    let t := rawPrefix 3 m ψ *ᵥ v
    MvPolynomial.eval t chartPoly ≠ 0 ∧ Function.Injective (transfer (canonicalCore t))
~~~

[Lines 27–34](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSDensityRecovery.lean#L27-L34) · [Lines 45–49](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSDensityRecovery.lean#L45-L49) · [Lines 232–236](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSDensityRecovery.lean#L232-L236)

### `OpenBoundaryMPSInteriorCommonCore`

~~~lean
def interiorColumns (p k q : ℕ) (ψ : Word ((p + k) + q) → ℂ) :
    Matrix (Word k) (Word p × Word q) ℂ :=
  fun u ab => ψ (Fin.append (Fin.append ab.1 u) ab.2)

/-- Unnormalized Hermitian interior observation. -/
def rawInterior (p k q : ℕ) (ψ : Word ((p + k) + q) → ℂ) :
    Matrix (Word k) (Word k) ℂ :=
  interiorColumns p k q ψ * (interiorColumns p k q ψ)ᴴ

def dualTransfer (A : Fin 2 → Bond) (X : Bond) : Bond :=
  ∑ i : Fin 2, (A i)ᴴ * X * A i
~~~

[Lines 32–40](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSInteriorCommonCore.lean#L32-L40) · [Lines 51–52](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSInteriorCommonCore.lean#L51-L52)

### `OpenBoundaryMPSDensityGenericity`

~~~lean
def fixedTensor (Q : Matrix (Word 3) (Word 3) ℂ) : Word 3 → ℂ :=
  fun u => Q u (fun _ => 0)
~~~

[Lines 154–155](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSDensityGenericity.lean#L154-L155)

### `OpenBoundaryMPSTwoSiteMinimality`

~~~lean
/-- Five complex core coordinates, a real phase-fixing coordinate and one complex boundary. -/
abbrev Parameter := (Fin 5 → ℂ) × ℝ × ℂ

/-- Two real diagonal entries, a complex off-diagonal entry, and a complex two by two block. -/
abbrev Record := (ℝ × ℝ) × ℂ × Bond

def left (θ : Parameter) : Fin 2 → ℂ := ![θ.1 0, 1]

def core (θ : Parameter) : Fin 2 → Bond :=
  ![!![θ.1 1, θ.1 2; 1 - θ.1 0 * θ.1 1, -θ.1 0 * θ.1 2],
    !![θ.1 3, θ.1 4; -θ.1 0 * θ.1 3, 1 - θ.1 0 * θ.1 4]]

def right (θ : Parameter) : Fin 2 → ℂ := ![(θ.2.1 : ℂ), θ.2.2]

def state (n : ℕ) (θ : Parameter) : Word n → ℂ :=
  mpsState n (core θ 0) (core θ 1) (left θ) (right θ)

def originalCore : Fin 2 → Bond := ![!![1, 2; 3, 4], !![5, 6; 7, 8]]

def witnessParameter (m : ℕ) : Parameter :=
  (![(-3 : ℂ), 1, 1 / 2, -1 / 2, 2],
    (2 : ℝ) ^ (2 + m) * 5, (2 : ℂ) ^ (2 + m) * 17)
~~~

[Lines 34–51](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSTwoSiteMinimality.lean#L34-L51) · [Lines 506–510](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSTwoSiteMinimality.lean#L506-L510)

### `OpenBoundaryMPSQuotient`

~~~lean
def coreCoordinates (t : Word 3 → ℂ) : Fin 5 → ℂ :=
  ![reconstructedLeft t 0, canonicalCore t 0 0 0, canonicalCore t 0 0 1,
    canonicalCore t 1 0 0, canonicalCore t 1 0 1]

def boundaryLeft (l : Fin 2 → ℂ) : Matrix (Fin 2) (Word 3) ℂ :=
  fun k w => if w 2 = k then l (w 0) * l (w 1) else 0

def leftNumeratorMap (t : Word 3 → ℂ) : Matrix (Fin 2) (Word 3) ℂ :=
  boundaryLeft (eval t ∘ leftNumerator)

def transferNumerator (t : Word 3 → ℂ) :
    Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ :=
  OpenBoundaryMPSDensityGenericity.transferMatrix (fun i => (eval t).mapMatrix (matrixNumerator i))

/-- Complex squared modulus, used only as an algebraic scalar. -/
def modulus (z : ℂ) : ℂ := z * star z

/-- The cleared boundary-Gram numerator prior to division by its exact scalar denominator. -/
def gramNumerator (m : ℕ) (Q : Matrix (Word 3) (Word 3) ℂ) : Bond :=
  let t := OpenBoundaryMPSDensityGenericity.fixedTensor Q
  let B := leftNumeratorMap t * Q * (leftNumeratorMap t)ᴴ
  modulus (eval t basisNumerator.det) ^ m •
    (fun i j => ((transferNumerator t).adjugate ^ m *ᵥ (fun kl => B kl.1 kl.2)) (i, j))

/-- The exact denominator keeps the complement length m and the contraction's extra square. -/
def gramDenominator (m : ℕ) (Q : Matrix (Word 3) (Word 3) ℂ) : ℂ :=
  let t := OpenBoundaryMPSDensityGenericity.fixedTensor Q
  modulus (eval t minorPoly) ^ (m + 2) * (transferNumerator t).det ^ m

/-- A rational formula on arbitrary observed matrices; physical claims require an actual state. -/
def boundaryGram (m : ℕ) (Q : Matrix (Word 3) (Word 3) ℂ) : Bond :=
  (gramDenominator m Q)⁻¹ • gramNumerator m Q

abbrev Quotient := OpenBoundaryMPSTwoSiteMinimality.Parameter
def quotientCoordinates (m : ℕ) (Q : Matrix (Word 3) (Word 3) ℂ) : Quotient :=
  (coreCoordinates (OpenBoundaryMPSDensityGenericity.fixedTensor Q),
    (boundaryGram m Q 0 0).re, boundaryGram m Q 1 0 / boundaryGram m Q 0 0)
/-- Only the positive phase representative uses a square root. -/
def positiveBoundary (p : Quotient) : Fin 2 → ℂ :=
  ![((Real.sqrt p.2.1 : ℝ) : ℂ), (Real.sqrt p.2.1 : ℂ) * p.2.2]

abbrev QuotientRealIndex := Fin 5 ⊕ (Fin 5 ⊕ Fin 3)
def quotientRealCoordinates (p : Quotient) : QuotientRealIndex → ℝ :=
  Sum.elim (fun i => (p.1 i).re)
    (Sum.elim (fun i => (p.1 i).im) (fun i => ![p.2.1, p.2.2.re, p.2.2.im] i))
~~~

[Lines 27–29](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSQuotient.lean#L27-L29) · [Lines 128–150](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSQuotient.lean#L128-L150) · [Lines 388–394](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSQuotient.lean#L388-L394) · [Lines 689–692](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSQuotient.lean#L689-L692)

### `OpenBoundaryMPSQ2PolynomialFiber`

~~~lean
abbrev Coordinates := Fin 13 → ℝ
abbrev Poly := MvPolynomial (Fin 13) ℂ
abbrev RealPoly := MvPolynomial (Fin 13) ℝ

def coreCoordinates (x : Coordinates) (i : Fin 5) : ℂ :=
  ⟨x ⟨i.val, by omega⟩, x ⟨i.val + 5, by omega⟩⟩

def sigma (x : Coordinates) : ℝ := x 10
def eta (x : Coordinates) : ℂ := ⟨x 11, x 12⟩

/-- An old parameter, whose final entries are q0 and q1, not sigma and eta. -/
def positiveRepresentative (x : Coordinates) : Parameter :=
  (coreCoordinates x, Real.sqrt (sigma x), (Real.sqrt (sigma x) : ℂ) * eta x)

def coordinatesOf (θ : Parameter) : Coordinates :=
  ![(θ.1 0).re, (θ.1 1).re, (θ.1 2).re, (θ.1 3).re, (θ.1 4).re,
    (θ.1 0).im, (θ.1 1).im, (θ.1 2).im, (θ.1 3).im, (θ.1 4).im,
    θ.2.1 ^ 2, (θ.2.2 / (θ.2.1 : ℂ)).re, (θ.2.2 / (θ.2.1 : ℂ)).im]

abbrev QuotientIndex := OpenBoundaryMPSQuotient.QuotientRealIndex

def quotientIndexEquiv : QuotientIndex ≃ Fin 13 :=
  (Equiv.sumCongr (Equiv.refl (Fin 5)) (finSumFinEquiv (m := 5) (n := 3))).trans
    (finSumFinEquiv (m := 5) (n := 8))

def quotientCoordinates13 (p : OpenBoundaryMPSQuotient.Quotient) : Coordinates :=
  fun j => OpenBoundaryMPSQuotient.quotientRealCoordinates p (quotientIndexEquiv.symm j)
~~~

[Lines 35–47](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSQ2PolynomialFiber.lean#L35-L47) · [Lines 89–92](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSQ2PolynomialFiber.lean#L89-L92) · [Lines 399–407](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSQ2PolynomialFiber.lean#L399-L407)

### `OpenBoundaryMPSInteriorGenericity`

~~~lean
def intrinsicInteriorRecovery (m : ℕ) : Prop :=
  ∃ R : MvPolynomial (ObsIndex ⊕ ObsIndex) ℝ, R ≠ 0 ∧
    (actualPrincipalLocus m R).Nonempty ∧ IsOpen (actualPrincipalLocus m R) ∧
    Dense (actualPrincipalLocus m R) ∧
    (∀ (ψ : openBoundaryMPS (3 + m)) (z : ℂ), ‖z‖ = 1 →
      ∃ hz : z • (ψ : Word (3 + m) → ℂ) ∈ openBoundaryMPS (3 + m),
        (⟨z • (ψ : Word (3 + m) → ℂ), hz⟩ ∈ actualPrincipalLocus m R ↔
          ψ ∈ actualPrincipalLocus m R)) ∧
    ∀ ψ : openBoundaryMPS (3 + m), ψ ∈ actualPrincipalLocus m R →
      let x := quotientCoordinates13 (quotientCoordinates m (rawPrefix 3 m ψ))
      let θ := positiveRepresentative x
      0 < sigma x ∧
      (∃ z : ℂ, ‖z‖ = 1 ∧ (ψ : Word (3 + m) → ℂ) = z • state (3 + m) θ) ∧
      TwoSiteSpanning (core θ) ∧ Function.Injective (transfer (core θ)) ∧
      (∀ k : ℕ, 1 ≤ k →
        ((dualTransfer (core θ))^[k] (vecMulVec (star (left θ)) (left θ))).PosDef ∧
        ((transfer (core θ))^[k] (vecMulVec (right θ) (star (right θ)))).PosDef) ∧
      ∀ p q : ℕ, 1 ≤ p → 1 ≤ q → p + q = m →
        ∀ h : ((p + 3) + q) = 3 + m, ∀ φ : openBoundaryMPS (3 + m),
          rawInterior p 3 q (castState h φ) = rawInterior p 3 q (castState h ψ) ↔
            ∃ z : ℂ, ‖z‖ = 1 ∧ (φ : Word (3 + m) → ℂ) = z • (ψ : Word (3 + m) → ℂ)
~~~

[Lines 278–298](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSInteriorGenericity.lean#L278-L298)

## Evaluation formulas and witness

Write `(a,b,c,d,e,f,g,h)` for the eight entries in lexicographic order. Form the three-by-three matrix with rows `(a,b,-a)`, `(c,d,-b)`, `(e,f,-c)`. Its determinant is `δ = minorPoly(t)`. Replace its last column by `(e,f,g)ᵀ` and take the determinant `γ`. The left numerator is `(γ,δ)`. Define the two matrices `T_j[i,k] = t[i,j,k]` and the two-by-two matrix `B[j,k] = γ t[0,j,k] + δ t[1,j,k]`. The two numerator matrices are `N_j = T_j adj(B)`. Then

```text
chartPoly(t) = δ det(B) det(N_0 + N_1) (af - be) (ad - bc)
canonicalCore(t)[j] = δ N_j / det(B)
reconstructedLeft(t) = (γ/δ, 1)
```

The minor and chart are polynomials. The canonical core is rational on the chart. Both implementations evaluate the same polynomials. Lean keeps a common denominator and checks the resulting identities by cross-multiplication.

For `Q = rawPrefix(3,m,ψ)`, the quotient uses `t = Q e_000`. With `λ = reconstructedLeft(t)`, let `D[k,w] = 1_{w₂=k} λ[w₀] λ[w₁]`. When the chart and transfer determinants are nonzero, the upstream cleared Gram formula equals `H = E_C⁻ᵐ(D Q D*)`, with `C = canonicalCore(t)` and its transfer `E_C`. The coordinate vector is the real parts of `z = (λ₀,C₀₀₀,C₀₀₁,C₁₀₀,C₁₀₁)`, then the imaginary parts of `z`, then `σ = Re H₀₀`, `Re η`, and `Im η` with `η = H₁₀/H₀₀`. The positive boundary is `sqrt(σ) (1,η)ᵀ`.

The exact upstream integer witness uses `A₀ = [[1,2],[3,4]]`, `A₁ = [[5,6],[7,8]]`, the bilinear left row `(1,0)`, and right column `(1,2)ᵀ`. The normalized representation has left row `(-3,1)`, cores `C₀ = [[1,1/2],[4,3/2]]`, `C₁ = [[-1/2,2],[-3/2,7]]`, and right column `2^(2+m) (5,17)ᵀ`. With `U = [[1,2],[5,6]]`, the relation is `2 C_j U = U A_j`. The factor 2 restores the original homogeneous scale. At `m = 2`, the quotient has `σ = 6400` and `η = 17/5`. The proof of `witness_conditions` reports product determinant 64 in the normalized core, `det(C₀) = -1/2`, and the first-step right-column determinant `det([C₀(1,η)ᵀ,C₁(1,η)ᵀ]) = 72/25`.

The upstream two-site lower bound is already formalized by `open_subchart_collision` in `OpenBoundaryMPSTwoSiteMinimality`. It supplies collisions on every nonempty open subset of the canonical chart for chain length at least three. The Gaussian-integer pair in this supplement gives explicit length-five coordinates.

[Witness and gauge identity](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSTwoSiteMinimality.lean#L506-L553) · [Interior witness conditions](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSInteriorGenericity.lean#L183-L209) · [Two-site lower bound](https://github.com/the-omega-institute/trureturing/blob/a3c30296b86bd92bfd0a19a808c2cf2281f482fb/D5/S3/Quantum/TensorNetworks/OpenBoundaryMPSTwoSiteMinimality.lean#L482-L504)
