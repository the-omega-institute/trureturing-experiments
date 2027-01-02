import ProofTermAST
import D5.S0.Rewriting.TypedSKProofEvidence
import FormulaTableReads
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4Reindex

open TypedSK (Ty Term)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4ProofTermAST (term)
open private position reindex from D5.S0.Rewriting.TypedSKProofEvidence
open private pickScalar got from FormulaTableReads
open private scalar from FormulaOrdinal
open private ranked from FactoredRules
open private formulaIndex from WorldIndices
open private Scalar Scalar.value Scalar.code Scalar.correct lit fst snd comp pair dispatch dispatch_value sub sub_value
  from D5.S0.Rewriting.TypedSKRunCode

private theorem position_eq (a : Ty) (Γ : List Ty) :
    position a Γ = if a ∈ Γ then some (Γ.idxOf a) else none := by
  induction Γ with
  | nil => simp [position]
  | cons b Γ ih =>
    by_cases same : a = b
    · subst b
      simp [position]
    · simp [position, same, Ne.symm same, ih]

private def source : Scalar := comp fst fst
private def target : Scalar := comp snd fst
private def index : Scalar := comp fst snd
private def fuel : Scalar := comp snd snd
private def getType : Scalar := comp pickScalar (pair source index)
private def locate : Scalar := comp scalar (pair (comp snd getType) (pair target fuel))
private def fresh : Scalar := pair (lit 0) (sub locate (lit 1))
private def shift : Scalar :=
  dispatch getType (lit 0) (dispatch locate (lit 0) (pair (lit 1) fresh))

def shiftVariable : Code := Scalar.code shift

def input (fromCtx toCtx : List Ty) (i n : Nat) : Nat :=
  Nat.pair (Nat.pair (pack fromCtx) (pack toCtx)) (Nat.pair i n)

def result : Option Term → Nat
  | none => 0
  | some t => Nat.pair 1 (term t)

private theorem lookup_value (fromCtx toCtx : List Ty) (i n : Nat) :
    Scalar.value getType (input fromCtx toCtx i n) = got fromCtx[i]? := by
  have there := P4FormulaTableReads.pick_at fromCtx i
  rw [P4FormulaTableReads.pick, Scalar.correct, Part.some_inj] at there
  simpa only [getType, source, index, input, comp, fst, snd, pair, Nat.unpair_pair] using there

private theorem index_value (fromCtx toCtx : List Ty) (i n : Nat)
    (enough : toCtx.length ≤ n) (a : Ty) (atIndex : fromCtx[i]? = some a) :
    Scalar.value locate (input fromCtx toCtx i n) = if a ∈ toCtx then toCtx.idxOf a + 1 else 0 := by
  have found := lookup_value fromCtx toCtx i n
  rw [atIndex] at found
  have selected : (Scalar.value getType (input fromCtx toCtx i n)).unpair.2 = ast a := by
    rw [found]
    exact congrArg Prod.snd (Nat.unpair_pair 1 (ast a))
  have packed : Scalar.value locate (input fromCtx toCtx i n) =
      Scalar.value scalar (Nat.pair (Scalar.value getType (input fromCtx toCtx i n)).unpair.2
        (Nat.pair (pack toCtx) n)) := by
    simp only [locate, comp, pair, snd]
    have key : Nat.pair (Scalar.value target (input fromCtx toCtx i n)) (Scalar.value fuel (input fromCtx toCtx i n)) = Nat.pair (pack toCtx) n := by
      simp only [target, fuel, comp, fst, snd, input, Nat.unpair_pair]
    exact congrArg (fun k => Scalar.value scalar (Nat.pair (Scalar.value getType (input fromCtx toCtx i n)).unpair.2 k)) key
  calc
    _ = Scalar.value scalar (Nat.pair (ast a) (Nat.pair (pack toCtx) n)) :=
      packed.trans (congrArg (fun v => Scalar.value scalar (Nat.pair v (Nat.pair (pack toCtx) n))) selected)
    _ = _ := by
      rw [P4FormulaOrdinal.rank_value toCtx a n enough]
      by_cases hit : a ∈ toCtx <;> simp [hit, ranked, formulaIndex]

/-- A missing source slot and an absent destination both produce no term.
A repeated type always refers to its first destination occurrence. -/
theorem variable_exact (fromCtx toCtx : List Ty) (i n : Nat) (enough : toCtx.length ≤ n) :
    shiftVariable.eval (input fromCtx toCtx i n) =
      Part.some (result (reindex fromCtx toCtx (.var i))) := by
  rw [shiftVariable, Scalar.correct, shift, dispatch_value, lookup_value]
  cases h : fromCtx[i]? with
  | none => simp [got, reindex, h, result, lit]
  | some a =>
    have loc := index_value fromCtx toCtx i n enough a h
    have nonzero : Nat.pair 1 (ast a) ≠ 0 := by
      intro eq
      have bad := congrArg (fun v : Nat => v.unpair.1) eq
      rw [Nat.unpair_pair] at bad
      cases bad
    simp only [got, nonzero, ite_false, dispatch_value, loc,
      reindex, h, position_eq, bind, Option.bind]
    by_cases hit : a ∈ toCtx <;>
      simp [hit, result, fresh, pair, sub_value, lit, loc, term]

#print axioms variable_exact
end D5.S0.Rewriting.P4Reindex
