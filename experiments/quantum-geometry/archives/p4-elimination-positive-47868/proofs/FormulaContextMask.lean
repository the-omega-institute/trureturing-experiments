import TypeASTTableIndexed
import WorldIndices
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FormulaContextMask

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4WorldIndices (mask)
open private cons from TypeFieldSequence
open private equalFlag equalFlag_value from PairBoundaryCode
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd
  comp pair repeatStep dispatch dispatch_value add add_value from D5.S0.Rewriting.TypedSKRunCode

private def head : Scalar := comp fst (comp snd arg)
private def tail : Scalar := comp snd (comp snd arg)

private def memberState (wanted : Nat) (rows : List Ty) (hit : Bool) : Nat :=
  Nat.pair wanted (Nat.pair (pack rows) hit.toNat)

private def remainder : Scalar := comp fst snd
private def matched : Scalar := comp snd snd
private def nextList : Scalar := comp tail remainder
private def sameHead : Scalar := comp equalFlag (pair fst (comp head remainder))
private def checkMember : Scalar :=
  dispatch matched
    (dispatch remainder arg (pair fst (pair nextList sameHead)))
    arg

private theorem check_hit (wanted : Nat) (rows : List Ty) :
    Scalar.value checkMember (memberState wanted rows true) = memberState wanted rows true := by
  simp [checkMember, dispatch_value, matched, comp, snd, memberState, arg]

private theorem check_nil (wanted : Nat) :
    Scalar.value checkMember (memberState wanted [] false) = memberState wanted [] false := by
  simp [checkMember, dispatch_value, matched, remainder, comp, fst, snd, memberState, pack, arg]

private theorem check_cons (needle a : Ty) (rows : List Ty) :
    Scalar.value checkMember (memberState (ast needle) (a :: rows) false) =
      memberState (ast needle) rows (decide (needle = a)) := by
  have present : Nat.pair 1 (Nat.pair (ast a) (pack rows)) ≠ 0 := TypeFieldSequence.pack_nonempty a rows
  by_cases h : needle = a
  · subst a
    simp [checkMember, dispatch_value, matched, remainder, comp, fst, snd, memberState,
      nextList, sameHead, tail, head, equalFlag_value, pair, present, pack, cons, arg]
  · have different : ast needle ≠ ast a := fun eq => h (TypeFieldAST.ast_injective eq)
    simp [checkMember, dispatch_value, matched, remainder, comp, fst, snd, memberState,
      nextList, sameHead, tail, head, equalFlag_value, pair, present, pack, cons, h, different, arg]

private theorem member_stable (wanted : Nat) (rows : List Ty) (fuel : Nat) :
    ((Scalar.value checkMember)^[fuel]) (memberState wanted rows true) =
      memberState wanted rows true := by
  induction fuel with
  | zero => rfl
  | succ n ih => rw [Function.iterate_succ_apply', ih, check_hit]

private theorem member_empty (wanted fuel : Nat) :
    ((Scalar.value checkMember)^[fuel]) (memberState wanted [] false) =
      memberState wanted [] false := by
  induction fuel with
  | zero => rfl
  | succ n ih => rw [Function.iterate_succ_apply', ih, check_nil]

private theorem member_value (needle : Ty) (rows : List Ty) (fuel : Nat) (enough : rows.length ≤ fuel) :
    Scalar.value matched (((Scalar.value checkMember)^[fuel]) (memberState (ast needle) rows false)) =
      (decide (needle ∈ rows)).toNat := by
  induction rows generalizing fuel with
  | nil => rw [member_empty]; simp [matched, comp, snd, memberState]
  | cons a rest ih =>
    cases fuel with
    | zero => simp at enough
    | succ k =>
      rw [Function.iterate_succ_apply, check_cons]
      by_cases same : needle = a
      · rw [decide_eq_true same, member_stable]
        simp [same, matched, comp, snd, memberState]
      · rw [decide_eq_false same, ih k (by simpa only [List.length_cons, Nat.succ_le_succ_iff] using enough)]
        simp [same]

private def membership : Scalar :=
  comp matched (comp (repeatStep checkMember)
    (pair (pair fst (pair (comp fst snd) (lit 0))) (comp snd snd)))

private theorem membership_value (needle : Ty) (rows : List Ty) (fuel : Nat) (enough : rows.length ≤ fuel) :
    Scalar.value membership (Nat.pair (ast needle) (Nat.pair (pack rows) fuel)) =
      (decide (needle ∈ rows)).toNat := by
  simp only [membership, comp, repeatStep, pair, fst, snd, Nat.unpair_pair, lit]
  exact member_value needle rows fuel enough

private def maskState (formulas context : List Ty) (fuel value : Nat) : Nat :=
  Nat.pair (pack formulas) (Nat.pair (Nat.pair (pack context) fuel) value)

private def updateBit : Scalar := comp membership (pair (comp head fst) (comp fst snd))
private def acc : Scalar := comp snd snd
private def doubled : Scalar := add acc acc
private def scan : Scalar :=
  dispatch fst arg (pair (comp tail fst) (pair (comp fst snd) (add doubled updateBit)))

private theorem scan_empty (context : List Ty) (fuel value : Nat) :
    Scalar.value scan (maskState [] context fuel value) = maskState [] context fuel value := by
  simp [scan, dispatch_value, fst, maskState, pack, arg]

private theorem scan_cons (a : Ty) (formulas context : List Ty) (fuel value : Nat)
    (enough : context.length ≤ fuel) :
    Scalar.value scan (maskState (a :: formulas) context fuel value) =
      maskState formulas context fuel (2*value + (decide (a ∈ context)).toNat) := by
  have nonzero : pack (a :: formulas) ≠ 0 := TypeFieldSequence.pack_nonempty _ _
  simp only [scan, dispatch_value, maskState, fst, Nat.unpair_pair, nonzero, ite_false, pair, comp,
    tail, snd, add_value, doubled, acc, updateBit]
  simp [pack, cons, arg, head, comp, fst, snd, membership_value a context fuel enough, Nat.two_mul]

private theorem scanned (formulas context : List Ty) (fuel value n : Nat)
    (enough : context.length ≤ fuel) (visits : formulas.length ≤ n) :
    Scalar.value acc (((Scalar.value scan)^[n]) (maskState formulas context fuel value)) =
      value * 2 ^ formulas.length + mask formulas context := by
  induction formulas generalizing value n with
  | nil =>
    have stable (k : Nat) :
        ((Scalar.value scan)^[k]) (maskState [] context fuel value) = maskState [] context fuel value := by
      induction k with
      | zero => rfl
      | succ k ih => rw [Function.iterate_succ_apply', ih, scan_empty]
    rw [stable]; simp [acc, comp, snd, maskState, mask]
  | cons a tail ih =>
    cases n with
    | zero => simp at visits
    | succ n =>
      rw [Function.iterate_succ_apply, scan_cons a tail context fuel value enough]
      rw [ih _ n (by simpa only [List.length_cons, Nat.succ_le_succ_iff] using visits)]
      simp only [List.length_cons, Nat.pow_succ, mask]
      by_cases has : a ∈ context
      · simp [has, Nat.add_mul, Nat.mul_assoc, Nat.mul_comm 2 (2 ^ tail.length),
          Nat.add_comm, Nat.add_left_comm, Nat.add_assoc, Nat.mul_left_comm]
      · simp [has, Nat.mul_assoc, Nat.mul_comm 2 (2 ^ tail.length), Nat.mul_left_comm]

private def initialization : Scalar := pair fst (pair (comp fst snd) (lit 0))
private def visitBound : Scalar := comp snd snd
private def projected : Scalar := comp acc (comp (repeatStep scan) (pair initialization visitBound))

/-- Actual fixed code for the frozen context mask on two ordered tables. Both
loop bounds are supplied, and may exceed the exact list lengths. -/
def projectMask : Code := Scalar.code projected

theorem project_exact (formulas context : List Ty) (contextFuel formulaFuel : Nat)
    (c : context.length ≤ contextFuel) (f : formulas.length ≤ formulaFuel) :
    projectMask.eval (Nat.pair (pack formulas) (Nat.pair (Nat.pair (pack context) contextFuel) formulaFuel)) =
      Part.some (mask formulas context) := by
  rw [projectMask, Scalar.correct]
  simp only [projected, comp, repeatStep, pair, initialization, visitBound, fst, snd, lit, Nat.unpair_pair]
  simpa only [maskState, Nat.zero_mul, Nat.zero_add] using
    congrArg Part.some (scanned formulas context contextFuel 0 formulaFuel c f)

#print axioms project_exact

end D5.S0.Rewriting.P4FormulaContextMask
