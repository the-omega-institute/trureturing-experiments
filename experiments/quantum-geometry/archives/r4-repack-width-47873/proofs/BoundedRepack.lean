import UnpackSeam

set_option autoImplicit false

namespace Roadmap45.R4ReadoutUnpack
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open Roadmap45.Discovery (fullRun positive originalRead)
open Roadmap45.Discovery.Batch
open Roadmap45.Discovery.PublicProduction (wireOfExtract)
open TypedSK (Ty)
open TypedSKCodec (Bits contextTokens putTokens tyTokens encodeResult)
open TypedSKValueCodec (bitCode)
open TypedSKSixStateAcceptance (pack unpack observation)
open TypedSKProofWireBounds (request)
open TypedSKProofEvidence (extract)
open BiTagSixStateUniversal (readValue)
open Lax51Proofs.RamToTM (bitsValue)
open private field typeField contextFields from D5.S0.Rewriting.TypedSKGoalCodec
open private tokens_append pair_cap from UnpackSeam

private theorem field_length (xs rest : Bits) :
    (field xs rest).length = 2 * xs.length + 1 + rest.length := by
  induction xs with
  | nil => simp [field, Nat.add_comm]
  | cons b xs ih => simp only [field, List.length_cons, ih]; omega

private theorem field_high (xs rest : Bits)
    (bound : rest.length ≤ (bitsValue rest).size + 2)
    (nz : rest ≠ [] → bitsValue rest ≠ 0) :
    (field xs rest).length ≤ (bitsValue (field xs rest)).size + 2 ∧
      (xs ≠ [] ∨ rest ≠ [] → bitsValue (field xs rest) ≠ 0) := by
  induction xs with
  | nil =>
    cases rest with
    | nil => decide
    | cons b bs =>
      have pos := nz (by simp)
      simp only [List.length_cons] at bound
      have bit : Nat.bit false (bitsValue (b :: bs)) ≠ 0 := by
        simp only [Nat.bit_val]; omega
      rw [field, bitsValue, Nat.size_bit bit]
      exact ⟨by simp only [List.length_cons]; omega, fun _ => bit⟩
  | cons b xs ih =>
    rw [field, bitsValue, bitsValue]
    have outer : Nat.bit true (Nat.bit b (bitsValue (field xs rest))) ≠ 0 := by
      simp only [Nat.bit_val, Bool.toNat_true]; omega
    refine ⟨?_, fun _ => outer⟩
    rw [Nat.size_bit outer]
    by_cases live : xs ≠ [] ∨ rest ≠ []
    · have inner : Nat.bit b (bitsValue (field xs rest)) ≠ 0 := by
        have := ih.2 live
        simp only [Nat.bit_val]; omega
      rw [Nat.size_bit inner]
      simp only [List.length_cons]
      omega
    · simp only [not_or, not_not] at live
      obtain ⟨rfl,rfl⟩ := live
      cases b <;> decide

private theorem payload_length (a : Ty) : 4 ≤ (encodeResult (.accepted a)).length := by
  cases a with
  | atom n => simp only [encodeResult, tyTokens, putTokens, TypedSKCodec.putToken, List.length_cons]; omega
  | arr a b =>
    rw [encodeResult, tyTokens, tokens_append]
    simp only [List.length_cons, List.length_append]
    change 4 ≤ _ + 3 + 1
    omega

private theorem context_fields (Γ : List Ty) :
    let rest := contextFields Γ
    (putTokens (contextTokens Γ)).length ≤ rest.length + 3 ∧
      rest.length ≤ (bitsValue rest).size + 2 ∧ (rest ≠ [] → bitsValue rest ≠ 0) := by
  induction Γ with
  | nil => exact ⟨by decide, by decide, fun h => (h rfl).elim⟩
  | cons a Γ ih =>
    obtain ⟨ctx, len, nz⟩ := ih
    let xs := encodeResult (.accepted a)
    change (putTokens (contextTokens (a :: Γ))).length ≤ (field xs (contextFields Γ)).length + 3 ∧
      (field xs (contextFields Γ)).length ≤ (bitsValue (field xs (contextFields Γ))).size + 2 ∧
      (field xs (contextFields Γ) ≠ [] → bitsValue (field xs (contextFields Γ)) ≠ 0)
    have high := field_high xs (contextFields Γ) len nz
    refine ⟨?_, high.1, fun _ => high.2 (Or.inl (by simp [xs, encodeResult]))⟩
    rw [field_length, contextTokens, tokens_append, tokens_append]
    simp only [List.length_append, xs, encodeResult, List.length_cons]
    have lower := payload_length a
    rw [encodeResult, List.length_cons] at lower
    change (putTokens (contextTokens Γ)).length + (putTokens (tyTokens a)).length + 3 ≤ _
    omega

private theorem declaration_width (xs : Bits) : (bitCode xs).size ≤ 2 * xs.length := by
  have fits : bitsValue xs < 2 ^ xs.length := by
    induction xs with
    | nil => decide
    | cons b xs ih =>
      rw [bitsValue, List.length_cons]
      exact Nat.bit_lt_two_pow_succ_iff.mpr ih
  exact pair_cap _ _ _ (Nat.size_le.mpr Nat.lt_two_pow_self) (Nat.size_le.mpr fits)

private theorem goal_width (width : Nat) (Γ : List Ty) (a : Ty)
    (fit : TypedSKGoalCodec.encode Γ a < 2 ^ width) :
    2 * (putTokens (contextTokens Γ)).length ≤ width ∧
      (bitCode (encodeResult (.accepted a))).size ≤ width := by
  obtain ⟨ctx,len,nz⟩ := context_fields Γ
  let xs := encodeResult (.accepted a)
  let raw := field xs (contextFields Γ)
  have high : raw.length ≤ (bitsValue raw).size + 2 := (field_high xs _ len nz).1
  have frame : raw.length = 2 * xs.length + 1 + (contextFields Γ).length := field_length _ _
  have lower : 4 ≤ xs.length := payload_length a
  have highBit : 2 ^ (raw.length - 3) ≤ bitsValue raw := Nat.lt_size.mp (by omega)
  have square : 2 ^ (2 * (raw.length - 3)) ≤ TypedSKGoalCodec.encode Γ a := by
    rw [Nat.mul_comm, pow_mul]
    change _ ≤ Nat.pair raw.length (bitsValue raw)
    exact (Nat.pow_le_pow_left highBit 2).trans
      ((Nat.pow_le_pow_left (Nat.le_max_right _ _) 2).trans
        (Nat.le_trans (Nat.le_add_right _ _) (Nat.max_sq_add_min_le_pair _ _)))
  have smaller := Nat.lt_size.mpr square
  have limit := Nat.size_le.mpr fit
  have decl := declaration_width xs
  change 2 * (putTokens (contextTokens Γ)).length ≤ width ∧ (bitCode xs).size ≤ width
  constructor <;> omega

/-- The original receipt, with an input-width-only bound on the integer
that is actually handed to the verifier when extraction succeeds. -/
theorem bounded_repack (width : Nat) (Γ : List Ty) (a : Ty)
    (fit : TypedSKGoalCodec.encode Γ a < 2 ^ width) :
    ∃ writes peak w s,
      receipt Γ a (charge Γ a) writes peak ∧
      charge Γ a ≤ together width ∧ peak ≤ cellLimit width ∧
      (wireOfExtract Γ a).size ≤ outputWidth width ∧
      fullRun positive (TypedSKGoalCodec.encode Γ a) w s ∧
      readValue s = some (wireOfExtract Γ a) ∧
      match extract Γ a with
      | none => readValue s = some 0 ∧ originalRead Γ a s = none ∧
          charge Γ a = w + 1 ∧ writes = w ∧ peak = s.size
      | some payload =>
        let r := request Γ a payload
        ∃ n v, originalRead Γ a s = some n ∧ unpack n = some r ∧ n = pack r ∧
          n.size ≤ 8 * (2 * outputWidth width + width) ∧
          verifierRun r v ∧ observation v = some (.ok ()) ∧
          charge Γ a = w + 1 + TypedSKSixStateEquivalence.firstBudget r ∧
          writes = w + (TypedSKSixStateEquivalence.firstBudget r - 1) ∧
          peak = max s.size v.size := by
  obtain ⟨writes,peak,result,scans,space,wire⟩ := receipt_exists width Γ a fit
  have saved := result
  obtain ⟨w,s,run,read,_,branch⟩ := result
  refine ⟨writes,peak,w,s,saved,scans,space,wire,run,read,?_⟩
  cases found : extract Γ a with
  | none =>
    rw [found] at branch
    rw [wireOfExtract, found] at read
    exact ⟨read, branch⟩
  | some payload =>
    rw [found] at branch
    obtain ⟨v,linked,verified,seen,_,ticks,used,peakEq⟩ := branch
    obtain ⟨n,loaded,parsed⟩ := Option.bind_eq_some_iff.mp linked
    obtain ⟨same,_,cap⟩ := terminal_request_width Γ a s _ n _ read loaded parsed
    obtain ⟨ctx,decl⟩ := goal_width width Γ a fit
    exact ⟨n,v,loaded,parsed,same,by omega,verified,seen,ticks,used,peakEq⟩

#print axioms bounded_repack
end Roadmap45.R4ReadoutUnpack
