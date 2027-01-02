import SufficientWire
import GuardedRawIntroduction
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4SharedAtom
open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKGoalCodec (decode encode decode_exact)
open TypeFieldSequence (pack)
open private cons from TypeFieldSequence
open private equalFlag equalFlag_value from PairBoundaryCode
open private Scalar.code Scalar.value Scalar.correct arg lit fst snd inc comp pair choose
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

/-- The index is read from the actual goal AST. The shape comparison uses
the same atom on both sides and an empty list tail. -/
private def index := comp snd (comp fst snd)
private def expected :=
  let a := pair (lit 0) index
  pair (lit 1) (pair a (pair (lit 1) (pair a (lit 0))))
private def shape := choose (comp equalFlag (pair arg expected)) (lit 0) (comp inc index)

private def claimedIndex (fields : Nat) : Nat := fields.unpair.2.unpair.1.unpair.2
private def tag (fields : Nat) : Nat :=
  let i := claimedIndex fields
  if fields = pack [.atom i, .atom i] then i+1 else 0

private theorem shape_value (fields : Nat) : Scalar.value shape fields = tag fields := by
  simp [shape, expected, index, tag, claimedIndex, choose, comp, pair, arg, lit, inc, fst, snd,
    equalFlag_value, pack, cons, TypeFieldAST.ast]
  split <;> rename_i h
  · exact (ite_eq_left h).symm
  · exact (ite_eq_right h).symm

theorem tag_atom (i : Nat) : tag (pack [.atom i, .atom i]) = i+1 := by
  simp [tag, claimedIndex, pack, cons, TypeFieldAST.ast]

theorem tag_zero_outside (Γ : List Ty) (a : Ty)
    (outside : ∀ i, Γ ≠ [Ty.atom i] ∨ a ≠ .atom i) : tag (pack (a :: Γ)) = 0 := by
  dsimp only [tag]
  split
  next same =>
    have eq := TypeFieldSequence.pack_injective same
    injection eq with goal rest
    exact ((outside _).elim (fun no => no rest) (fun no => no goal)).elim
  next => rfl

/-- The sole raw parser produces the stack. The shape result retains an
index, so downstream consumers use that same parsed object. -/
def packet : Code :=
  .comp (.pair .left (Scalar.code (comp shape snd))) (.pair .id GuardedRawIntroduction.read)

private theorem packet_of_read (n fields : Nat)
    (h : GuardedRawIntroduction.read.eval n = Part.some fields) :
    packet.eval n = Part.some (Nat.pair n (tag fields)) := by
  simp only [packet, comp_eval, pair_eval, Code.eval_id, h, Part.bind_some, Part.map_some,
    left_eval, right_eval, Nat.unpair_pair, Scalar.correct, comp, snd, shape_value]

theorem packet_on (Γ : List Ty) (a : Ty) :
    packet.eval (encode Γ a) = Part.some (Nat.pair (encode Γ a) (tag (pack (a :: Γ)))) := by
  apply packet_of_read
  rw [GuardedRawIntroduction.read_same, TypeFieldSequenceShell.reader_goal]

theorem packet_atom (i : Nat) :
    packet.eval (encode [.atom i] (.atom i)) = Part.some (Nat.pair (encode [.atom i] (.atom i)) (i+1)) := by
  rw [packet_on, tag_atom]

theorem packet_bad (n : Nat) (h : decode n = none) :
    packet.eval n = Part.some (Nat.pair n 0) := by
  have read : GuardedRawIntroduction.read.eval n = Part.some 0 :=
    (GuardedRawIntroduction.read_same n).trans (P4NegativeIngress.reader_malformed n h)
  rw [packet_of_read n 0 read]
  rfl

#print axioms packet_atom
#print axioms packet_bad
#print axioms tag_zero_outside
end D5.S0.Rewriting.P4SharedAtom
