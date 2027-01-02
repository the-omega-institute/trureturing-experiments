import Walk

set_option autoImplicit false
namespace D5.S0.Rewriting.P4DropHead

open TypedSK (Ty Term)
open Nat.Partrec (Code)
open P4Reindex (result)
open P4Walk (request termFuel)
open private dropHead compactTerm from D5.S0.Rewriting.TypedSKProofEvidence
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit fst snd comp pair
  choose pred from D5.S0.Rewriting.TypedSKRunCode
open private walk walk_exact mapVariables from Walk

private def positiveLeaf : Scalar :=
  choose snd (lit 0) (pair (lit 1) (pair (lit 0) (comp pred snd)))
private def lowerIndex : Nat → Option Term
  | 0 => none
  | i+1 => some (.var i)

private theorem positiveLeaf_value (ctx i : Nat) :
    Scalar.value positiveLeaf (Nat.pair ctx i) = result (lowerIndex i) := by
  cases i <;> simp [positiveLeaf, choose, snd, lit, pair, comp, lowerIndex,
    pred, result, P4ProofTermAST.term]

private theorem map_drop (t : Term) : mapVariables lowerIndex t = dropHead t := by
  induction t with
  | var i => cases i <;> rfl
  | k a b => rfl
  | s a b c => rfl
  | app f x hf hx => rw [mapVariables, dropHead, hf, hx]

/-- Remove the head lowerIndex from any original term. A reference to the head
returns the same error as the P2 traversal. Constructor annotations are kept. -/
def code : Code := Scalar.code (walk positiveLeaf)

theorem exact_drop (ctx : Nat) (t : Term) :
    code.eval (request ctx t (termFuel t)) = Part.some (result (dropHead t)) := by
  rw [code, Scalar.correct, walk_exact _ _ _ (positiveLeaf_value ctx) t _ (Nat.le_refl _), map_drop]

theorem drop_with_budget (ctx : Nat) (t : Term) (steps : Nat) (enough : termFuel t ≤ steps) :
    code.eval (request ctx t steps) = Part.some (result (dropHead t)) := by
  rw [code, Scalar.correct, walk_exact _ _ _ (positiveLeaf_value ctx) t steps enough, map_drop]

#print axioms drop_with_budget
#print axioms exact_drop
end D5.S0.Rewriting.P4DropHead
