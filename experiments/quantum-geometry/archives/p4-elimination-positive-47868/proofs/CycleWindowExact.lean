import CycleWire

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CycleWindowExact

open TypedSK (Ty)
open P4NegativeConeCode (pack)
open P4StreamBridge (BodyFits window_model)
open P4CyclePrepared (plan_four)
open P4Radix.ImportWord (word limit convert convert_value)
open P4StreamWindow (buffer)
open private body from D5.S0.Rewriting.TypedSKNegativeProofWire
open private Scalar Scalar.value comp pair fst snd lit arg
  from D5.S0.Rewriting.TypedSKRunCode
open private plan from StreamingBody
open private plan_exact from StreamBridge
open private atomCount atomArgs emitAtoms emitAtomCount emitEdges emit count from StreamingBody
open private stream afterCount countAtoms merged converted from CycleWindow

private theorem agree (effect : Scalar) (m bitmap : Nat) (asts ws : List Nat) (init : Nat)
    (good : ∀ w ∈ ws, ∀ j < asts.length, w*m+j < 64) :
    Scalar.value (P4CycleAtoms.write effect)
      (Nat.pair (Nat.pair (Nat.pair m (word 6 bitmap)) (pack asts)) (Nat.pair (pack ws) init)) =
    Scalar.value (P4StreamRows.streamAtoms effect)
      (Nat.pair (Nat.pair (Nat.pair m bitmap) (pack asts)) (Nat.pair (pack ws) init)) := by
  let f := fun i j z => Scalar.value effect (Nat.pair (Nat.pair i j) z)
  rw [P4CycleAtoms.write_value _ f _ _ _ _ _ good (by intros; rfl)]
  rw [P4StreamRows.atom_stream _ f _ _ _ _ _ (by intros; rfl)]

theorem exact (u : List Ty) (root marks offset : Nat)
    (four : u.length = 4) (rootBound : root < 2^u.length) (marksBound : marks < limit 6)
    (unique : u.Nodup) (fits : BodyFits (P4ConeModel.expand u u.length root marks)) :
    Scalar.value (P4CycleWindow.atOffset offset)
      (Nat.pair (TypeFieldSequence.pack u) (P4ModelObservation.packet u.length root marks)) =
      buffer offset (body (P4ConeModel.expand u u.length root marks)) := by
  let ws := P4ConeModel.coneMasks u.length root
  let asts := u.map TypeFieldAST.ast
  have wsEq : P4ConeModel.coneMasks u.length root = ws := rfl
  have astEq : u.map TypeFieldAST.ast = asts := rfl
  have good : ∀ w ∈ ws, ∀ j < asts.length, w*u.length+j < 64 := by
    intro w hw j hj
    have hw := P4ConeModel.cone_mask_bound hw
    have hlen : asts.length = u.length := List.length_map _
    rw [hlen, four] at hj
    rw [four] at hw ⊢
    omega
  rw [← window_model _ _ _ _ rootBound unique fits]
  simp only [P4CycleWindow.atOffset, P4StreamingBody.window, comp, pair, fst, snd, lit, Nat.unpair_pair,
    plan_four _ _ _ four rootBound, plan_exact _ _ _ rootBound, wsEq, astEq,
    stream, merged, afterCount, countAtoms, converted, convert_value _ _ marksBound,
    atomArgs, atomCount, emitAtoms, emitAtomCount, agree _ _ _ _ _ _ good]

#print axioms exact
end D5.S0.Rewriting.P4CycleWindowExact
