import ClaimRepair
import FastWireStrip

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.GuardedWire

open Nat.Partrec (Code)
open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKCodec (encodeResult putTokens contextTokens)
open TypedSKGoalCodec (encode)
open TypedSKValueCodec (bitCode)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit comp pair guarded
  dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private guarded_value from FastGoalHalving
open private frame results check testNormal emit from Wire
open private testClaimFast from ClaimRepair
open private emitFast strip_eq from FastWireStrip
open private pair_value from AbstractWalk

/-- All original coordinates, arranged so neither replay nor its full-packet
pairing is carried through the two conditional primitive recursions. -/
private def replayNormalizer : Scalar := comp snd results

private def compact : Scalar :=
  pair fst
    (pair (pair frame (comp snd (comp snd replayNormalizer)))
      (pair check (pair (comp fst replayNormalizer) (comp fst (comp snd replayNormalizer)))))

private def inflate : Scalar :=
  let frames := comp fst snd
  let receipts := comp snd snd
  let nmeta := comp snd receipts
  pair fst (pair (comp fst frames)
    (pair (comp fst receipts)
      (pair (comp fst nmeta) (pair (comp snd nmeta) (comp snd frames)))))

private theorem inflate_compact (n : Nat) :
    Scalar.value inflate (Scalar.value compact n) = n := by
  simp only [inflate, compact, frame, results, check, replayNormalizer,
    comp, pair, fst, snd,
    Nat.unpair_pair, Nat.pair_unpair]

/-- Compute the actual checker guard once, and preserve the whole input in a
reversible rearrangement. Test normalization only after the checker succeeds. -/
private def prepared : Scalar := pair testClaimFast compact

private def afterCheck (d : Nat) : Scalar :=
  guarded (comp testNormal inflate) (comp (emitFast d) inflate)

def scalar (d : Nat) : Scalar :=
  comp (guarded fst (comp (afterCheck d) snd)) prepared

def run (d : Nat) : Code := Scalar.code (scalar d)

private theorem emit_eq (d n : Nat) :
    Scalar.value (emitFast d) n = Scalar.value emit n := by
  simp only [emitFast, emit, pair_value, comp, strip_eq]

theorem equal_claim_assembler (d n : Nat) :
    (run d).eval n = ClaimRepair.claimAssembler.eval n := by
  rw [run, ClaimRepair.claimAssembler, Scalar.correct, Scalar.correct]
  simp only [scalar, prepared, afterCheck, comp, pair, guarded_value, fst, snd,
    Nat.unpair_pair, dispatch_value, lit, inflate_compact, emit_eq]

theorem equal_original (d : Nat) (Γ : List Ty) (a : Ty) (h s rs : Nat)
    (window : (encode Γ a).unpair.1 ≤ 80)
    (fields : ∀ t ∈ a :: Γ, (encodeResult (.accepted t)).length ≤ 20) :
    (run d).eval (P4PositiveEndpoint.packet (encode Γ a) h s rs) =
      (Scalar.code P4PositiveEndpoint.assemble).eval
        (P4PositiveEndpoint.packet (encode Γ a) h s rs) := by
  rw [equal_claim_assembler, ClaimRepair.assemble_same_on_goals Γ a h s rs window fields]

theorem wrong_checker (d : Nat) (Γ : List Ty) (a : Ty) (s f c other : Nat)
    (window : (encode Γ a).unpair.1 ≤ 80)
    (fields : ∀ t ∈ a :: Γ, (encodeResult (.accepted t)).length ≤ 20)
    (wrong : c ≠ Nat.pair 5 (bitCode (encodeResult (.accepted a)))) :
    (run d).eval (P4PositiveEndpoint.packet (encode Γ a)
      (putTokens (contextTokens Γ)).length s (Nat.pair (Nat.pair f c) other)) = Part.some 0 := by
  rw [equal_claim_assembler]
  exact ClaimRepair.wrong_checker_result Γ a s f c other window fields wrong

theorem wrong_normalizer (d : Nat) (Γ : List Ty) (a : Ty) (s f e tag payload : Nat)
    (window : (encode Γ a).unpair.1 ≤ 80)
    (fields : ∀ t ∈ a :: Γ, (encodeResult (.accepted t)).length ≤ 20) (wrong : tag ≠ 5) :
    (run d).eval (P4PositiveEndpoint.packet (encode Γ a)
      (putTokens (contextTokens Γ)).length s
      (Nat.pair (Nat.pair f (Nat.pair 5 (bitCode (encodeResult (.accepted a)))))
        (Nat.pair e (Nat.pair tag payload)))) = Part.some 0 := by
  rw [equal_claim_assembler]
  exact ClaimRepair.wrong_normalizer_tag Γ a s f e tag payload window fields wrong

#print axioms equal_claim_assembler
#print axioms equal_original
#print axioms wrong_checker
#print axioms wrong_normalizer

end Roadmap45.GuardedWire
