import Drop

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactAbstract

open TypedSK (Ty Term)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open P4ProofTermAST (term)
open P4Reindex (result)
open P4Walk (termFuel request)
open private compactTerm dropHead from D5.S0.Rewriting.TypedSKProofEvidence
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit fst snd comp pair inc
  choose sub sub_value
  from D5.S0.Rewriting.TypedSKRunCode
open private walk from Walk
open private positiveLeaf from Drop

private def drop : Scalar := walk positiveLeaf
private def outerm : Scalar := comp fst fst
private def wholeTerm : Scalar := comp fst outerm
private def annotation : Scalar := comp snd outerm
private def steps : Scalar := snd
private def nodeTag : Scalar := comp fst wholeTerm
private def fAST : Scalar := comp fst (comp snd wholeTerm)
private def xAST : Scalar := comp snd (comp snd wholeTerm)

private def walkTerm (t : Scalar) : Scalar := comp drop (pair (pair (lit 0) t) steps)
private def kAST : Scalar := pair (lit 1) annotation
private def appAST (f x : Scalar) : Scalar := pair (lit 3) (pair f x)

private def body : Scalar :=
  let shifted := walkTerm wholeTerm
  let generic := comp (choose snd (lit 0) (pair (lit 1) (appAST fst (comp snd snd))))
    (pair kAST shifted)
  choose (sub (lit 3) nodeTag)
    (choose xAST (walkTerm fAST) generic)
    generic

def code : Code := Scalar.code body

def input (b a : Ty) (t : Term) (n : Nat) : Nat :=
  Nat.pair (Nat.pair (Nat.pair (term t) (Nat.pair (ast b) (ast a))) 0) n

private theorem walk_value (t : Term) (n : Nat) (enough : termFuel t ≤ n) :
    Scalar.value drop (request 0 t n) = result (dropHead t) := by
  apply Part.some_inj.mp
  exact (Scalar.correct drop _).symm.trans (P4DropHead.drop_with_budget 0 t n enough)

private theorem zero_pair : Nat.pair 0 0 = 0 := rfl

private theorem term_zero (t : Term) : term t = 0 ↔ t = .var 0 := by
  cases t with
  | var i => cases i with
    | zero => exact ⟨fun _ => rfl, fun _ => rfl⟩
    | succ i =>
      have h := Nat.right_le_pair 0 (i+1)
      have nonzero : Nat.pair 0 (i+1) ≠ 0 := by omega
      simp [term, nonzero]
  | k a b => simp [term, Nat.ne_of_gt ((by decide : 0 < 1).trans_le (Nat.left_le_pair 1 _))]
  | s a b c => simp [term, Nat.ne_of_gt ((by decide : 0 < 2).trans_le (Nat.left_le_pair 2 _))]
  | app f x => simp [term, Nat.ne_of_gt ((by decide : 0 < 3).trans_le (Nat.left_le_pair 3 _))]

private theorem wrapping (b a : Ty) (r : Option Term) :
    Scalar.value (choose snd (lit 0) (pair (lit 1) (appAST fst (comp snd snd))))
      (Nat.pair (term (.k b a)) (result r)) =
        result (r.map (Term.app (.k b a))) := by
  cases r with
  | none => simp [choose, snd, lit, result]
  | some t =>
    have nz : result (some t) ≠ 0 := by
      exact Nat.ne_of_gt ((by decide : 0 < 1).trans_le (Nat.left_le_pair 1 _))
    simp [choose, snd, fst, lit, result, comp, pair, appAST, term] at nz ⊢
    simp [nz]

/-- The exact P2 compact candidate, including the special f applied to
variable zero branch. The caller still checks the inferred arrow type. -/
theorem exact_compact (b a : Ty) (t : Term) (n : Nat) (enough : termFuel t ≤ n) :
    code.eval (input b a t n) = Part.some (result (compactTerm b a t)) := by
  rw [code, Scalar.correct]
  have whole : Scalar.value drop (request 0 t n) = result (dropHead t) := walk_value t n enough
  cases t with
  | var i =>
    simp [body, input, outerm, wholeTerm, annotation, nodeTag, choose, sub_value,
      term, comp, pair, fst, snd, lit, steps, walkTerm, kAST, compactTerm] at ⊢
    have h := whole
    simp only [request, term] at h
    rw [h]
    simpa [choose, snd, fst, comp, lit, pair, appAST, term] using wrapping b a (dropHead (.var i))
  | k v w =>
    simp [body, input, outerm, wholeTerm, annotation, nodeTag, choose, sub_value,
      term, comp, pair, fst, snd, lit, steps, walkTerm, kAST, compactTerm] at ⊢
    have h := whole
    simp only [request, term] at h
    rw [h]
    simpa [choose, snd, fst, comp, lit, pair, appAST, term] using wrapping b a (dropHead (.k v w))
  | s v w z =>
    simp [body, input, outerm, wholeTerm, annotation, nodeTag, choose, sub_value,
      term, comp, pair, fst, snd, lit, steps, walkTerm, kAST, compactTerm] at ⊢
    have h := whole
    simp only [request, term] at h
    rw [h]
    simpa [choose, snd, fst, comp, lit, pair, appAST, term] using wrapping b a (dropHead (.s v w z))
  | app f x =>
    simp only [body, input, outerm, wholeTerm, annotation, nodeTag, choose, sub_value,
      term, comp, pair, fst, snd, lit, steps, walkTerm, kAST, fAST, xAST,
      Nat.unpair_pair, Nat.sub_self, ite_true] at ⊢
    by_cases hx : x = Term.var 0
    · subst x
      simp only [term, zero_pair, compactTerm]
      have fewer : termFuel f ≤ n := by
        simp only [termFuel] at enough
        omega
      exact congrArg Part.some (walk_value f n fewer)
    · rw [ite_eq_right ((not_congr (term_zero x)).mpr hx)]
      have h := whole
      simp only [request, term] at h
      rw [h]
      have eq : compactTerm b a (.app f x) = (dropHead (.app f x)).map (Term.app (.k b a)) := by
        cases x with
        | var i => cases i with
          | zero => exact (hx rfl).elim
          | succ _ => rfl
        | k _ _ | s _ _ _ | app _ _ => rfl
      rw [eq]
      simpa [choose, snd, fst, comp, lit, pair, appAST, term] using wrapping b a (dropHead (.app f x))

#print axioms exact_compact
end D5.S0.Rewriting.P4CompactAbstract
