import BinaryStrip
import Wire

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.FastWireStrip

open Nat.Partrec (Code)
open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKProofAcceptance (Evidence)
open TypedSKGoalCodec (encode)
open TypedSKCodec (encodeInput encodeResult)
open TypedSKValueCodec (bitCode packRun)
open P4PositiveEndpoint (assemble packet assembled strip)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit comp pair dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private comp_value from CheckedCompact
open private pair_value from AbstractWalk
open private inputKey inputWidth frame check normalize testClaim testNormal emit from Wire

private theorem strip_eq (d n : Nat) :
    Scalar.value (BinaryStrip.scalar d) n = Scalar.value strip n := by
  obtain ⟨w,r,rfl⟩ : ∃ w r, Nat.pair w r = n := ⟨_,_,Nat.pair_unpair n⟩
  obtain ⟨l,v,rfl⟩ : ∃ l v, Nat.pair l v = r := ⟨_,_,Nat.pair_unpair r⟩
  exact BinaryStrip.scalar_eq d w l v

private def emitFast (d : Nat) : Scalar :=
  let strip := BinaryStrip.scalar d
  let subject := comp strip (pair inputWidth frame)
  let normal := comp strip (pair inputWidth (comp snd (comp snd normalize)))
  let fuels := pair (comp fst check) (comp fst normalize)
  pair inputKey (pair (lit 0) (pair subject (pair normal fuels)))

def scalar (d : Nat) : Scalar :=
  dispatch testClaim (lit 0) (dispatch testNormal (lit 0) (emitFast d))

theorem assembly_eq (d n : Nat) :
    Scalar.value (scalar d) n = Scalar.value assemble n := by
  simp only [scalar, assemble, dispatch_value, emitFast, emit, pair_value, comp_value, strip_eq]

def run (d : Nat) : Code := Scalar.code (scalar d)

theorem equal_run (d n : Nat) :
    (run d).eval n = (Scalar.code assemble).eval n := by
  simp only [run, Scalar.correct, assembly_eq]

theorem emitted (d : Nat) (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence) :
    (run d).eval
      (packet (encode Γ a) (TypedSKCodec.putTokens (TypedSKCodec.contextTokens Γ)).length
        (bitCode (encodeInput Γ t))
        (Nat.pair
          (Nat.pair e.checkingFuel (packRun (.ok (true, encodeResult (.accepted a)))))
          (Nat.pair e.evaluationFuel (packRun (.ok (true, encodeInput Γ e.normal)))))) =
      Part.some (TypedSKProofWire.encode Γ a t e) := by
  rw [equal_run, Scalar.correct]
  exact congrArg Part.some (assembled Γ a t e)

#print axioms equal_run
#print axioms emitted

end Roadmap45.FastWireStrip
