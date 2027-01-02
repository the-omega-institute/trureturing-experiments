import HeadMerge

set_option autoImplicit false
namespace D5.S0.Rewriting.P4MergeGuarded

open TypedSK (Ty Term)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open P4ProofTermAST (term)
open private wire comp_value from CheckedCompact
open private app first second marked combine from HeadMerge
open private equalFlag equalFlag_value from PairBoundaryCode
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit fst snd comp pair
  choose guarded sub sub_value
  from D5.S0.Rewriting.TypedSKRunCode

private theorem guard_value (test body : Scalar) (n : Nat) :
    Scalar.value (guarded test body) n =
      if Scalar.value test n = 0 then 0 else Scalar.value body n := rfl


def input (a : Ty) (l r : Option (Ty × Term)) : Nat :=
  Nat.pair (Nat.pair (ast a) (wire l)) (wire r)

private def leftEntry : Scalar := second fst
private def rightEntry : Scalar := snd
private def leftType : Scalar := first (second leftEntry)
private def rightType : Scalar := first (second rightEntry)
private def leftTerm : Scalar := second (second leftEntry)
private def rightTerm : Scalar := second (second rightEntry)
private def leftChildren : Scalar := second leftType
private def domain : Scalar := first leftChildren
private def codomain : Scalar := second leftChildren
private def comparable : Scalar := comp equalFlag (pair domain rightType)
private def sAST : Scalar := pair (lit 2) (pair (pair (first fst) domain) codomain)
private theorem pair_zero : Nat.pair 0 0 = 0 := by decide

private def hasLeft : Scalar := first leftEntry
private def hasRight : Scalar := first rightEntry
private def isArrow : Scalar := first leftType
private def mergeTerm : Scalar := app (app sAST leftTerm) rightTerm
private def resultType : Scalar := guarded hasLeft
  (guarded hasRight (guarded isArrow (guarded comparable codomain)))
private def hasResult : Scalar := guarded hasLeft
  (guarded hasRight (guarded isArrow comparable))
private def resultTerm : Scalar := guarded hasResult mergeTerm
private def result : Scalar := pair hasResult (pair resultType resultTerm)

def code : Code := Scalar.code result

theorem exact (a : Ty) (l r : Option (Ty × Term)) :
    code.eval (input a l r) = Part.some (wire (combine a l r)) := by
  rw [code, Scalar.correct]
  cases l with
  | none =>
    simp [result, hasResult, resultType, resultTerm, guard_value, hasLeft, leftEntry,
      first, second, input, wire, combine, comp, fst, snd, pair, pair_zero]
  | some l =>
    obtain ⟨fn,f⟩ := l
    cases r with
    | none =>
      simp [result, hasResult, resultType, resultTerm, guard_value, hasLeft, hasRight,
        leftEntry, rightEntry, first, second, input, wire, combine, comp_value,
        comp, fst, snd, pair, pair_zero]
    | some r =>
      obtain ⟨u,x⟩ := r
      cases fn with
      | atom n =>
        simp [result, hasResult, resultType, resultTerm, guard_value, hasLeft, hasRight,
          isArrow, leftType, leftEntry, rightEntry, first, second, input,
          wire, combine, comp, fst, snd, pair, pair_zero, ast]
      | arr dom cod =>
        have same : ast dom = ast u ↔ dom = u :=
          ⟨fun h => TypeFieldAST.ast_injective h, congrArg ast⟩
        by_cases h : dom = u <;>
          simp [result, hasResult, resultType, resultTerm, guard_value, hasLeft, hasRight,
            isArrow, leftType, leftEntry, rightEntry, first, second, input,
            wire, combine, comp, fst, snd, pair, pair_zero, ast, comparable, equalFlag_value,
            leftChildren, domain, codomain, rightType, same, h, mergeTerm, app, sAST, lit,
            leftTerm, rightTerm, term]

#print axioms exact
end D5.S0.Rewriting.P4MergeGuarded
