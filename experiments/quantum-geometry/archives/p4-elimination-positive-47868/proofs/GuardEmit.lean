import GuardCore

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
set_option maxHeartbeats 300000
namespace Roadmap45.FixedGuardCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4PreparedEliminationRoot (raw)
open D5.S0.Rewriting.P4Radix.LoadCheck (Hit both constHit)
open GuardBounds (cap physical subject)
open private Scalar Scalar.code Scalar.value fst snd lit comp pair
  from D5.S0.Rewriting.TypedSKRunCode
open private Projection Projection.exact from GuardProjection
open private inputKey inputWidth frame check D5.S0.Rewriting.P4PositiveEndpoint.normalize results from Wire
open private emitFast from FastWireStrip

attribute [local irreducible] physical BinaryStrip.scalar

local macro "emit_hits" : tactic =>
  `(tactic| (repeat' first | apply both | exact (Projection.exact (by
      repeat' first | apply Projection.left | apply Projection.right | apply Projection.compose)
      (by assumption)).1))

private theorem subject_arg :
    Scalar.value (pair inputWidth frame) physical = Nat.pair 38 subject := by
  simp only [physical, P4PositiveEndpoint.packet, inputWidth, frame, comp, fst, snd,
    pair, Nat.unpair_pair]

private theorem normal_arg :
    Scalar.value (pair inputWidth (comp snd (comp snd D5.S0.Rewriting.P4PositiveEndpoint.normalize))) physical =
      Nat.pair 38 subject := by
  simp only [physical, P4PositiveEndpoint.packet, GuardBounds.replayReceipt,
    GuardBounds.normReceipt, inputWidth, D5.S0.Rewriting.P4PositiveEndpoint.normalize, results, comp,
    fst, snd, pair, Nat.unpair_pair]

private theorem subject_read : Hit cap (pair inputWidth frame) physical := by
  have fit := physical_fits
  unfold inputWidth frame
  emit_hits

private theorem normal_read :
    Hit cap (pair inputWidth (comp snd (comp snd D5.S0.Rewriting.P4PositiveEndpoint.normalize))) physical := by
  have fit := physical_fits
  unfold inputWidth D5.S0.Rewriting.P4PositiveEndpoint.normalize results
  emit_hits

private theorem raw_read : (Scalar.code inputKey).evaln cap physical = some raw := by
  have read : Hit cap inputKey physical :=
    (Projection.exact (p:=inputKey) (by exact Projection.compose Projection.left Projection.left) physical_fits).1
  have value : Scalar.value inputKey physical = raw := by
    simp only [physical, P4PositiveEndpoint.packet, inputKey, comp, fst, Nat.unpair_pair]
  change (Scalar.code inputKey).evaln cap physical = some (Scalar.value inputKey physical) at read
  rwa [value] at read

private theorem fuel_read :
    (Scalar.code (pair (comp fst check) (comp fst D5.S0.Rewriting.P4PositiveEndpoint.normalize))).evaln cap physical =
      some (Nat.pair 133425 103493) := by
  have fit := physical_fits
  have read : Hit cap (pair (comp fst check) (comp fst D5.S0.Rewriting.P4PositiveEndpoint.normalize)) physical := by
    unfold check D5.S0.Rewriting.P4PositiveEndpoint.normalize results
    emit_hits
  have value : Scalar.value (pair (comp fst check) (comp fst D5.S0.Rewriting.P4PositiveEndpoint.normalize)) physical =
      Nat.pair 133425 103493 := by
    simp only [physical, P4PositiveEndpoint.packet, GuardBounds.replayReceipt, GuardBounds.checkReceipt,
      GuardBounds.normReceipt, check, D5.S0.Rewriting.P4PositiveEndpoint.normalize, results, comp, fst, snd, pair, Nat.unpair_pair]
  change _ = some (Scalar.value _ physical) at read
  rwa [value] at read

open private evaln_pair_at from GuardBounds

/-- Both strip calls actually consume the same original numeric argument. -/
theorem emit_of_strip {z : Nat}
    (strip : (BinaryStrip.run 6).evaln cap (Nat.pair 38 subject) = some z) :
    (Scalar.code (emitFast 6)).evaln cap physical =
      some (Nat.pair raw (Nat.pair 0 (Nat.pair z (Nat.pair z (Nat.pair 133425 103493))))) := by
  have input : (Scalar.code (pair inputWidth frame)).evaln cap physical = some (Nat.pair 38 subject) := by
    have read := subject_read
    change _ = some (Scalar.value (pair inputWidth frame) physical) at read
    rwa [subject_arg] at read
  have normal : (Scalar.code (pair inputWidth (comp snd (comp snd D5.S0.Rewriting.P4PositiveEndpoint.normalize)))).evaln
      cap physical = some (Nat.pair 38 subject) := by
    have read := normal_read
    change _ = some (Scalar.value (pair inputWidth (comp snd (comp snd D5.S0.Rewriting.P4PositiveEndpoint.normalize)))
      physical) at read
    rwa [normal_arg] at read
  have subjectCode := (compose_at (a:=BinaryStrip.scalar 6) input).trans strip
  have normalCode := (compose_at (a:=BinaryStrip.scalar 6) normal).trans strip
  have zero : (Scalar.code (lit 0)).evaln cap physical = some 0 :=
    constHit physical_fits (Nat.two_pow_pos _)
  unfold emitFast
  exact evaln_pair_at _ _ _ _ _ raw_read (evaln_pair_at _ _ _ _ _ zero
    (evaln_pair_at _ _ _ _ _ subjectCode (evaln_pair_at _ _ _ _ _ normalCode fuel_read)))

#print axioms emit_of_strip
end Roadmap45.FixedGuardCapacity
