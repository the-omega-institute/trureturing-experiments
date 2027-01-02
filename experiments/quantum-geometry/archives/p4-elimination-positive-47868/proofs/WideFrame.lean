import WideNumeral

set_option autoImplicit false
namespace D5.S0.Rewriting.P4WideFrame

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (Bits)
open P4Radix.ImportWord (word limit)
open Lax51Proofs.RamToTM (bitsValue)
open private width_bound from NegativeWireBufferExact
open private body from D5.S0.Rewriting.TypedSKNegativeProofWire
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair
  from D5.S0.Rewriting.TypedSKRunCode

/-- The existing envelope fields and a binary block holding the delimiter body.
Rebuild the canonical number, then apply the exact original pair envelope. -/
def frame (d : Nat) : Code :=
  Scalar.code (pair fst (pair (lit 1)
    (pair (comp fst snd) (comp (P4WideNumeral.assemble d) (comp snd snd)))))

def framedInput (d raw : Nat) (bs : Bits) :=
  Nat.pair raw (Nat.pair bs.length (word d (bitsValue bs)))

theorem framed_exact (d raw : Nat) (bs : Bits) (fits : bs.length ≤ 2^d) :
    (frame d).eval (framedInput d raw bs) =
      Part.some (Nat.pair raw (Nat.pair 1 (TypedSKValueCodec.bitCode bs))) := by
  have numeric := (width_bound bs).trans_le
    (Nat.pow_le_pow_right (by decide : 0 < 2) fits)
  rw [frame, Scalar.correct]
  simp only [framedInput, pair, fst, snd, comp, lit, Nat.unpair_pair,
    P4WideNumeral.assemble_value _ _ numeric, TypedSKValueCodec.bitCode]

theorem negative_exact (d : Nat) (Γ : List Ty) (goal : Ty) (m : TypedSKCountermodel.Model)
    (w : (body m).length ≤ 2^d) :
    (frame d).eval (framedInput d (TypedSKGoalCodec.encode Γ goal) (body m)) =
      Part.some (TypedSKNegativeProofWire.encodeNegative Γ goal m) :=
  framed_exact d _ _ w

#print axioms framed_exact
#print axioms negative_exact
end D5.S0.Rewriting.P4WideFrame
