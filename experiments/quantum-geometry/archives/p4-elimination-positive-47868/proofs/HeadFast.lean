import AbstractWalk

set_option autoImplicit false
namespace D5.S0.Rewriting.P4AbstractFast

open TypedSK (Ty Term infer)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4Walk (request termFuel)
open P4ProofTermAST (term)
open private wire comp_value from CheckedCompact
open private env choice_value pair_value from AbstractWalk
open private step from AbstractWalk
open private readValues initial from Walk
open private repeatStep from D5.S0.Rewriting.TypedSKRunCode
open private leaf ident input tag ty fields lookup lower isK kType sType var k s
  constant out indexedLeaf arr lookup_value from HeadLeaves
open private first second marked app from HeadMerge
open private compactAbstract compactTerm dropHead abstractHead from D5.S0.Rewriting.TypedSKProofEvidence
open private pickScalar got from FormulaTableReads
open private equalFlag equalFlag_value from PairBoundaryCode
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit fst snd comp pair
  choose pred guarded dispatch_value sub sub_value from D5.S0.Rewriting.TypedSKRunCode

private theorem bound_variable (Γ : List Ty) (a : Ty) :
    Scalar.value leaf (input Γ a (.var 0)) = wire (abstractHead Γ a (.var 0)) := by
  have miss : compactAbstract Γ a (.var 0) = none := by simp [compactAbstract, infer, compactTerm, dropHead]
  exact P4AbstractLeaves.var_zero Γ a miss

private theorem free_variable (Γ : List Ty) (a : Ty) (i : Nat) :
    Scalar.value leaf (input Γ a (.var (i+1))) = wire (abstractHead Γ a (.var (i+1))) := by
  have pick := lookup_value Γ a i
  have fld : Scalar.value fields (input Γ a (.var (i+1))) = i+1 := by simp [fields, second, comp, snd, input, term]
  have low : Scalar.value lower (input Γ a (.var (i+1))) = i := by simp [lower, comp, pred, fld]
  have idle : Scalar.value tag (input Γ a (.var (i+1))) = 0 := by simp [tag, first, comp, fst, snd, input, term]
  simp only [leaf, choice_value, idle, ite_true, indexedLeaf, fld, Nat.succ_ne_zero,
    ite_false, dispatch_value, pick]
  cases hx : Γ[i]? with
  | none => simp [got, lit, abstractHead, compactAbstract, infer, hx, wire]
  | some b =>
    have live : Nat.pair 1 (ast b) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair _ _)
    have compact : compactAbstract Γ a (.var (i+1)) = some (b, .app (.k b a) (.var i)) := by
      simp [compactAbstract, compactTerm, dropHead, infer, hx]
    simp only [got, live, ite_false, abstractHead, compact, wire]
    simp [constant, out, marked, app, k, var, pair, lit, second, comp, ty, fst, snd, input, term]
    change (Scalar.value lookup (input Γ a (.var (i+1)))).unpair.2 = ast b ∧
      Scalar.value lower (input Γ a (.var (i+1))) = i
    exact ⟨by rw [pick, hx, got, Nat.unpair_pair], low⟩

private theorem k_constant (Γ : List Ty) (a b c : Ty) :
    Scalar.value leaf (input Γ a (.k b c)) = wire (abstractHead Γ a (.k b c)) := by
  simp [leaf, input, tag, fields, ty, isK, equalFlag_value, choose, first, second, comp, fst,
    snd, term, wire, abstractHead, compactAbstract, compactTerm, dropHead, infer, ast, constant,
    out, marked, app, arr, kType, k, lit, pair]

private theorem s_constant (Γ : List Ty) (a b c d : Ty) :
    Scalar.value leaf (input Γ a (.s b c d)) = wire (abstractHead Γ a (.s b c d)) := by
  simp [leaf, input, tag, fields, ty, isK, equalFlag_value, choose, first, second, comp, fst,
    snd, term, wire, abstractHead, compactAbstract, compactTerm, dropHead, infer, ast, constant,
    out, marked, app, arr, sType, k, lit, pair]

private def asLeaf : Scalar := pair (first (first fst)) (second fst)
private def rawTag : Scalar := first (second fst)
private def isApp : Scalar := comp equalFlag (pair rawTag (lit 3))
private def fasterLeaf : Scalar := choose tag indexedLeaf
  (choose (sub tag (lit 1)) (guarded isK (constant kType snd)) (constant sType snd))
private def routedLeaf : Scalar := guarded (sub (lit 3) rawTag) (comp fasterLeaf asLeaf)
private def full : Scalar := comp readValues (comp (repeatStep step) (pair initial snd))
private def route : Scalar := choose isApp routedLeaf full

private theorem guarded_value (flag result : Scalar) (n : Nat) :
    Scalar.value (guarded flag result) n =
      if Scalar.value flag n = 0 then 0 else Scalar.value result n := rfl

private theorem faster_eq (Γ : List Ty) (a : Ty) (t : Term) :
    Scalar.value fasterLeaf (input Γ a t) = Scalar.value leaf (input Γ a t) := by
  cases t <;> simp [fasterLeaf, leaf, choice_value, guarded_value, tag, first, comp_value,
    input, fst, snd, term, Nat.unpair_pair, isK, pair_value, equalFlag_value, sub_value, lit,
    Nat.reduceSub, ]
def code : Code := Scalar.code route

theorem exact (Γ : List Ty) (a : Ty) (t : Term) (budget : Nat) (enough : termFuel t ≤ budget) :
    code.eval (P4AbstractionWalk.input Γ a t budget) = Part.some (wire (abstractHead Γ a t)) := by
  rw [code, Scalar.correct]
  have fieldsEq : Scalar.value asLeaf (P4AbstractionWalk.input Γ a t budget) = input Γ a t := by
    simp [asLeaf, P4AbstractionWalk.input, request, env, input, pair_value, comp_value, first,
      second, fst, snd]
  have branch : Scalar.value (sub (lit 3) rawTag) (P4AbstractionWalk.input Γ a t budget) = 3 - (term t).unpair.1 := by
    simp [sub_value, rawTag, P4AbstractionWalk.input, request, first, second, comp_value, fst, snd, lit]
  have isAppValue : Scalar.value isApp (P4AbstractionWalk.input Γ a t budget) =
      (if (term t).unpair.1 = 3 then 1 else 0) := by
    simp [isApp, equalFlag_value, pair_value, rawTag, P4AbstractionWalk.input, request, first,
      second, comp_value, fst, snd, lit]
  simp only [route, choice_value, isAppValue]
  have caught : Scalar.value routedLeaf (P4AbstractionWalk.input Γ a t budget) =
      if 3 - (term t).unpair.1 = 0 then 0 else Scalar.value leaf (input Γ a t) := by
    simp only [routedLeaf, guarded_value, branch, comp_value, fieldsEq, faster_eq]
  simp only [caught]
  cases t with
  | var i =>
    simp [term]
    cases i
    · rw [bound_variable]
    · rw [free_variable]
  | k b c =>
    simp [term]
    rw [k_constant]
  | s b c d =>
    simp [term]
    rw [s_constant]
  | app f x =>
    simp only [term, Nat.unpair_pair, Nat.sub_self, Nat.one_ne_zero, ite_true, ite_false]
    have law := P4AbstractionWalk.exact_abstract Γ a (.app f x) budget enough
    rw [P4AbstractionWalk.code, Scalar.correct] at law
    simpa only [full, P4AbstractionWalk.input, request, term] using law

#print axioms exact
end D5.S0.Rewriting.P4AbstractFast
