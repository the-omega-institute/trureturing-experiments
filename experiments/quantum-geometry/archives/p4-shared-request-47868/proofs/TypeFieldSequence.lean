import TypeFieldAST
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.TypeFieldSequence

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (Bits encodeResult decodeResult)
open TypedSKValueCodec (bitCode bitDecode bitDecode_exact)
open private Scalar Scalar.mk Scalar.code Scalar.value Scalar.correct
  arg lit inc fst snd comp pair repeatStep pred dispatch dispatch_value comp_eval pair_eval left_eval
  from D5.S0.Rewriting.TypedSKRunCode
open private field typeField contextFields rest_lt_field from D5.S0.Rewriting.TypedSKGoalCodec
open TypeFieldAST (ast success)
open private typeResult from TypeFieldAST

/-- Prefix a recovered AST. Zero represents the empty sequence. -/
private def cons (ty tail : Nat) : Nat := Nat.pair 1 (Nat.pair ty tail)

def pack : List Ty → Nat
  | [] => 0
  | ty :: tail => cons (ast ty) (pack tail)

theorem pack_nonempty (a : Ty) (Γ : List Ty) : pack (a :: Γ) ≠ 0 := by
  intro h
  have tag := congrArg (fun n : Nat => n.unpair.1) h
  simp [pack, cons] at tag

theorem pack_injective : Function.Injective pack := by
  intro xs
  induction xs with
  | nil =>
    intro ys h
    cases ys with
    | nil => rfl
    | cons y ys => exact (pack_nonempty y ys h.symm).elim
  | cons x xs ih =>
    intro ys h
    cases ys with
    | nil => exact (pack_nonempty x xs h).elim
    | cons y ys =>
      simp only [pack, cons, Nat.pair_eq_pair, true_and] at h
      rw [TypeFieldAST.ast_injective h.1, ih h.2]

end D5.S0.Rewriting.TypeFieldSequence
