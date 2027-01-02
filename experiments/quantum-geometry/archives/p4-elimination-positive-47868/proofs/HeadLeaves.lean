import HeadMerge

set_option autoImplicit false
namespace D5.S0.Rewriting.P4AbstractLeaves

open TypedSK (Ty Term)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4ProofTermAST (term)
open private wire from CheckedCompact
open private first second marked app from HeadMerge
open private abstractHead compactAbstract from D5.S0.Rewriting.TypedSKProofEvidence
open private pickScalar got from FormulaTableReads
open private equalFlag equalFlag_value from PairBoundaryCode
open private Scalar Scalar.value Scalar.code Scalar.correct lit fst snd comp pair
  choose pred dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode

private def arr (a b : Scalar) : Scalar := marked (pair a b)
private def k (a b : Scalar) : Scalar := pair (lit 1) (pair a b)
private def s (a b c : Scalar) : Scalar := pair (lit 2) (pair (pair a b) c)
private def var (i : Scalar) : Scalar := pair (lit 0) i
private def ty : Scalar := second fst
private def tag : Scalar := first snd
private def fields : Scalar := second snd
private def out (a t : Scalar) : Scalar := marked (pair a t)
private def constant (a t : Scalar) : Scalar := out a (app (k a ty) t)
private def ident : Scalar := out ty
  (app (app (s ty (arr ty ty) ty) (k ty (arr ty ty))) (k ty ty))
private def lower : Scalar := comp pred fields
private def lookup : Scalar := comp pickScalar (pair (first fst) lower)
private def indexedLeaf : Scalar := choose fields ident
  (dispatch lookup (lit 0) (constant (second lookup) (var lower)))
private def kType : Scalar := arr (first fields) (arr (second fields) (first fields))
private def sType : Scalar :=
  let a := first (first fields)
  let b := second (first fields)
  let c := second fields
  arr (arr a (arr b c)) (arr (arr a b) (arr a c))
private def isK : Scalar := comp equalFlag (pair tag (lit 1))
private def leaf : Scalar := choose tag indexedLeaf (choose isK (constant sType snd) (constant kType snd))

private def input (Γ : List Ty) (a : Ty) (t : Term) : Nat :=
  Nat.pair (Nat.pair (pack Γ) (ast a)) (term t)

private theorem lookup_value (Γ : List Ty) (a : Ty) (i : Nat) :
    Scalar.value lookup (input Γ a (.var (i+1))) = got Γ[i]? := by
  have h := P4FormulaTableReads.pick_at Γ i
  rw [P4FormulaTableReads.pick, Scalar.correct, Part.some_inj] at h
  simpa only [lookup, input, lower, fields, first, second, comp, fst, snd, pair, pred, term,
    Nat.unpair_pair, Nat.add_sub_cancel] using h

theorem var_zero (Γ : List Ty) (a : Ty)
    (h : compactAbstract Γ a (.var 0) = none) :
    Scalar.value leaf (input Γ a (.var 0)) = wire (abstractHead Γ a (.var 0)) := by
  simp [leaf, indexedLeaf, input, tag, fields, ty, ident, choose, first, second, comp, fst, snd, term,
    wire, abstractHead, h, TypedSK.identity, ast, out, marked, app, arr, k, s, lit, pair]

theorem var_succ (Γ : List Ty) (a : Ty) (i : Nat)
    (h : compactAbstract Γ a (.var (i+1)) = none) :
    Scalar.value leaf (input Γ a (.var (i+1))) = wire (abstractHead Γ a (.var (i+1))) := by
  have nz : i+1 ≠ 0 := Nat.succ_ne_zero _
  have pick := lookup_value Γ a i
  have field : Scalar.value fields (input Γ a (.var (i+1))) = i+1 := by
    simp [fields, second, comp, snd, input, term]
  have low : Scalar.value lower (input Γ a (.var (i+1))) = i := by
    simp [lower, comp, pred, field]
  have idle : Scalar.value tag (input Γ a (.var (i+1))) = 0 := by
    simp [tag, first, comp, fst, snd, input, term]
  simp only [leaf, choose, idle, ite_true]
  change Scalar.value indexedLeaf (input Γ a (.var (i+1))) = _
  simp only [indexedLeaf, choose, field, nz, ite_false, dispatch_value, pick]
  cases hx : Γ[i]? with
  | none => simp [got, lit, abstractHead, h, hx, wire]
  | some b =>
    have live : Nat.pair 1 (ast b) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair _ _)
    simp only [got, live, ite_false, abstractHead, h, hx, wire]
    simp [constant, out, marked, app, k, var, pair, lit, second, comp, ty, fst, snd, input, term]
    change (Scalar.value lookup (input Γ a (.var (i+1)))).unpair.2 = ast b ∧
      Scalar.value lower (input Γ a (.var (i+1))) = i
    exact ⟨by rw [pick, hx, got, Nat.unpair_pair], low⟩

theorem k_leaf (Γ : List Ty) (a b c : Ty)
    (h : compactAbstract Γ a (.k b c) = none) :
    Scalar.value leaf (input Γ a (.k b c)) = wire (abstractHead Γ a (.k b c)) := by
  simp [leaf, input, tag, fields, ty, isK, equalFlag_value, choose, first, second, comp, fst,
    snd, term, wire, abstractHead, h, ast, constant, out, marked, app, arr, kType, k, lit, pair]

theorem s_leaf (Γ : List Ty) (a b c d : Ty)
    (h : compactAbstract Γ a (.s b c d) = none) :
    Scalar.value leaf (input Γ a (.s b c d)) = wire (abstractHead Γ a (.s b c d)) := by
  simp [leaf, input, tag, fields, ty, isK, equalFlag_value, choose, first, second, comp, fst,
    snd, term, wire, abstractHead, h, ast, constant, out, marked, app, arr, sType, k, lit, pair]

#print axioms var_zero
#print axioms var_succ
#print axioms k_leaf
#print axioms s_leaf
end D5.S0.Rewriting.P4AbstractLeaves
