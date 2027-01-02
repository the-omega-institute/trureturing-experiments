import CheckedCompact

set_option autoImplicit false
namespace D5.S0.Rewriting.P4AbstractMerge

open TypedSK (Ty Term)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open P4ProofTermAST (term)
open private wire from CheckedCompact
open private compactAbstract abstractHead from D5.S0.Rewriting.TypedSKProofEvidence
open private equalFlag equalFlag_value from PairBoundaryCode
open private Scalar Scalar.value Scalar.code Scalar.correct
  arg lit fst snd comp pair choose dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode

private def first (a : Scalar) : Scalar := comp fst a
private def second (a : Scalar) : Scalar := comp snd a
private def marked (a : Scalar) : Scalar := pair (lit 1) a
private def app (f x : Scalar) : Scalar := pair (lit 3) (pair f x)

private def leftEntry : Scalar := first snd
private def rightEntry : Scalar := second snd
private def leftType : Scalar := first (second leftEntry)
private def rightType : Scalar := first (second rightEntry)
private def leftTerm : Scalar := second (second leftEntry)
private def rightTerm : Scalar := second (second rightEntry)
private def leftChildren : Scalar := second leftType
private def domain : Scalar := first leftChildren
private def codomain : Scalar := second leftChildren
private def comparable : Scalar := comp equalFlag (pair domain rightType)
private def sAST : Scalar := pair (lit 2) (pair (pair fst domain) codomain)
private def success : Scalar := marked (pair codomain (app (app sAST leftTerm) rightTerm))
private def both : Scalar := choose (first leftType) (lit 0) (choose comparable (lit 0) success)
private def body : Scalar := dispatch leftEntry (lit 0) (dispatch rightEntry (lit 0) both)

def code : Code := Scalar.code body

def input (a : Ty) (l r : Option (Ty × Term)) : Nat :=
  Nat.pair (ast a) (Nat.pair (wire l) (wire r))

private theorem pair1_nonzero (a : Nat) : Nat.pair 1 a ≠ 0 :=
  Nat.ne_of_gt (Nat.left_le_pair _ _)

private def combine (a : Ty) (l r : Option (Ty × Term)) : Option (Ty × Term) := do
  let (lf, f) ← l
  let (rx, x) ← r
  match lf with
  | .atom _ => none
  | .arr dom cod => if dom = rx then some (cod, .app (.app (.s a dom cod) f) x) else none

theorem merge_exact (a : Ty) (l r : Option (Ty × Term)) :
    code.eval (input a l r) = Part.some (wire (combine a l r)) := by
  rw [code, Scalar.correct]
  cases l with
  | none =>
    simp [body, dispatch_value, leftEntry, input, comp, fst, snd, first, lit, wire, combine]
  | some l =>
    obtain ⟨fn, f⟩ := l
    cases r with
    | none =>
      simp [body, dispatch_value, rightEntry, leftEntry, input, comp, fst, snd, first, second,
        lit, pair1_nonzero, wire, combine]
    | some r =>
      obtain ⟨u, x⟩ := r
      cases fn with
      | atom n =>
        simp [body, dispatch_value, both, choose, leftType, leftEntry, rightEntry, input, comp,
          fst, snd, first, second, lit, pair1_nonzero, wire, ast, combine]
      | arr dom cod =>
        have matchType : ast dom = ast u ↔ dom = u :=
          ⟨fun h => TypeFieldAST.ast_injective h, congrArg ast⟩
        by_cases h : dom = u <;>
          simp [body, dispatch_value, both, choose, leftType, rightType, leftEntry, rightEntry,
            input, comp, fst, snd, first, second, lit, pair1_nonzero, wire, ast, combine,
            leftChildren, domain, codomain, comparable, equalFlag_value, matchType, h,
            success, sAST, pair, marked, app, leftTerm, rightTerm, term]

/-- This branch is exactly the original recursive S fallback on
application when the compact candidate did not pass inference. -/
theorem original_application (Γ : List Ty) (a : Ty) (f x : Term)
    (fallback : compactAbstract Γ a (.app f x) = none) :
    code.eval (input a (abstractHead Γ a f) (abstractHead Γ a x)) =
      Part.some (wire (abstractHead Γ a (.app f x))) := by
  rw [merge_exact]
  rw [abstractHead]
  simp [fallback, combine]
  cases abstractHead Γ a f <;> cases abstractHead Γ a x <;> rfl

#print axioms merge_exact
#print axioms original_application
end D5.S0.Rewriting.P4AbstractMerge
