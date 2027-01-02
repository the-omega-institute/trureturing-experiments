import ASTStackCapacity

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ASTTableCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open TypedSK (Ty)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4PreparedEliminationRoot (A C rows Γ)
open P4Radix.Checker.Wide (evaln_comp_frame)
open Roadmap45.ReportRoute (loop_at)
open Roadmap45.IndexedWindow.Bounded (big)
open private Scalar Scalar.code Scalar.value fst snd lit comp pair arg repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private visit visitState visit_root visit_empty afterRoot insert
  collect reverseOut reverseStep seen indexPack from TypeASTTableIndexed
open private D5.S0.Rewriting.P4FormulaIndex.chain from DynamicFormulaIndex
open private push from TypeASTTableIndexed
open private cons from TypeFieldSequence
open private orderedFields from OrderedASTTable
open private evaln_pair_at evaln_comp_at from GuardBounds

local notation "rootB" => P4PreparedEliminationRoot.B
local notation "ceiling" => GuardBounds.cap
local notation "visitCap" => (2^4095 + 16)

def typedRoots : List Ty := [A, rootB, C]
def tableInput : Nat := Nat.pair (pack typedRoots) 9
def tableResult : Nat := Nat.pair (pack rows) (pack Γ)

private def workAndSeen : Nat → List Ty × List Ty
  | 0 => (typedRoots, [])
  | j+1 =>
    let (q, seen) := workAndSeen j
    match q with
    | [] => ([], seen)
    | h :: t => (afterRoot h t, insert seen h)

def walkInput (j : Nat) : Nat := visitState (workAndSeen j).1 (workAndSeen j).2 9
def walkEnd : Nat := visitState [] [C, rootB, A] 9

private theorem visitAtStage (j : Nat) :
    Scalar.value visit (walkInput j) = walkInput (j+1) := by
  unfold walkInput
  rw [workAndSeen]
  cases eq : workAndSeen j with
  | mk q seen =>
    cases q with
    | nil => exact visit_empty _ _
    | cons h t => exact visit_root _ _ _ _

private theorem walkSemantic (j : Nat) :
    ((Scalar.value visit)^[j]) (walkInput 0) = walkInput j := by
  induction j with
  | zero => rfl
  | succ j ih => rw [Function.iterate_succ_apply', ih, visitAtStage]

theorem terminalWalk : walkInput 9 = walkEnd ∧ (walkEnd).size ≤ 900 := by
  decide +kernel

private theorem walkFits : ∀ j : Fin 10, walkInput j.val < 2^900 := by
  decide +kernel

private theorem visitHitOfEq (j : Nat)
    (h : (Scalar.code visit).evaln visitCap (walkInput j) = some (walkInput (j+1))) :
    Hit visitCap visit (walkInput j) :=
  h.trans (congrArg some (visitAtStage j).symm)

private theorem replayWalk
    (visits : ∀ j < 9, (Scalar.code visit).evaln visitCap (walkInput j) = some (walkInput (j+1))) :
    (Scalar.code (repeatStep visit)).evaln ceiling (Nat.pair (walkInput 0) 9) = some walkEnd := by
  have run := loop_at (walkInput 0) 9 ceiling visitCap visit (walkFits ⟨0,by decide⟩)
    (by decide) (by decide +kernel) (by decide +kernel)
    (fun j h => (walkSemantic j).symm ▸ visitHitOfEq j (visits j h))
    (fun j h => (walkSemantic j).symm ▸ (walkFits ⟨j,by omega⟩ : B 900 (walkInput j)))
  exact run.trans (congrArg some (by
    simp only [repeatStep, Nat.unpair_pair]
    rw [walkSemantic, terminalWalk.1]))

private def reversedAt : Nat → Nat
  | 0 => Nat.pair (D5.S0.Rewriting.P4FormulaIndex.chain ([C,rootB,A].map ast)) 0
  | n+1 => Scalar.value reverseStep (reversedAt n)

private theorem reverseTrace (j : Nat) :
    ((Scalar.value reverseStep)^[j]) (reversedAt 0) = reversedAt j := by
  induction j with
  | zero => rfl
  | succ j ih => rw [Function.iterate_succ_apply', ih, reversedAt]

private theorem reverse_step {x : Nat} (fit : x < 2^4095) : Hit (2^4095) reverseStep x :=
  both (right (f fit) (subL fit))
    (both (constHit fit (n:=1) (by decide +kernel)) (both (left (f fit) (subL fit)) (s fit)))

private theorem reverseSizes : ∀ j : Fin 4, reversedAt j.val < 2^900 := by
  decide +kernel

private theorem reversed :
    (Scalar.code (repeatStep reverseStep)).evaln ceiling (Nat.pair (reversedAt 0) 3) =
      some (reversedAt 3) := by
  have seed : B 900 (reversedAt 0) := reverseSizes ⟨0, by decide⟩
  have hit := loop_at (reversedAt 0) 3 ceiling (2^4095) reverseStep seed
    (by decide) le_rfl (by decide +kernel)
    (fun j hj => by rw [reverseTrace]; exact reverse_step (ok (reverseSizes ⟨j,by omega⟩) (by decide)))
    (fun j hj => by rw [reverseTrace]; exact reverseSizes ⟨j,by omega⟩)
  exact hit.trans (congrArg some (by simpa only [repeatStep, Nat.unpair_pair] using reverseTrace 3))

theorem emitWalk :
    (Scalar.code reverseOut).evaln ceiling walkEnd = some (pack rows) := by
  have full : walkEnd < ceiling := by decide +kernel
  have seenHit : Hit ceiling seen walkEnd := left (s full) (subR full)
  have seenFit : Scalar.value seen walkEnd < ceiling := subL (subR full)
  have h := both (both (right seenHit seenFit) (constHit full (n:=0) (by decide +kernel)))
    (left seenHit seenFit)
  have args : Scalar.value (pair (pair (comp snd seen) (lit 0)) (comp fst seen)) walkEnd =
      Nat.pair (reversedAt 0) 3 := by decide +kernel
  have start : (Scalar.code (pair (pair (comp snd seen) (lit 0)) (comp fst seen))).evaln ceiling walkEnd =
      some (Nat.pair (reversedAt 0) 3) := h.trans (congrArg some args)
  have finish : Code.right.evaln ceiling (reversedAt 3) = some (pack rows) := by
    have proj : Hit ceiling snd (reversedAt 3) := s (by decide +kernel)
    exact proj.trans (congrArg some (by decide +kernel))
  change (Code.comp .right (.comp (Scalar.code (repeatStep reverseStep))
    (Scalar.code (pair (pair (comp snd seen) (lit 0)) (comp fst seen))))).evaln ceiling walkEnd = _
  rw [evaln_comp_frame, evaln_comp_frame, start, Option.bind_some, reversed, Option.bind_some]
  exact finish

theorem table_at_walk
    (visits : ∀ j < 9, (Scalar.code visit).evaln visitCap (walkInput j) = some (walkInput (j+1))) :
    TypeASTTableIndexed.table.evaln ceiling tableInput = some (pack rows) := by
  let setup := pair fst (pair (lit 0) snd)
  have fit : tableInput < ceiling := by decide +kernel
  have setupHit : Hit ceiling setup tableInput :=
    both (f fit) (both (constHit fit (n:=0) (by decide +kernel)) (s fit))
  have h := both setupHit (s fit)
  have args : Scalar.value (pair setup snd) tableInput = Nat.pair (walkInput 0) 9 := by decide +kernel
  have prep : (Scalar.code (pair setup snd)).evaln ceiling tableInput = some (Nat.pair (walkInput 0) 9) :=
    h.trans (congrArg some args)
  change (Code.comp (Scalar.code reverseOut)
    (.comp (Scalar.code (repeatStep visit)) (Scalar.code (pair setup snd)))).evaln ceiling tableInput = _
  rw [evaln_comp_frame, evaln_comp_frame, prep, Option.bind_some, replayWalk visits, Option.bind_some]
  exact emitWalk

/-- Keep the actual table branch and original context projection. -/
theorem producer_at_table
    (ordered : orderedFields.evaln ceiling Roadmap45.PositiveFrontCapacity.orderedStack =
      some (pack typedRoots))
    (table : TypeASTTableIndexed.table.evaln ceiling tableInput = some (pack rows)) :
    P4OrderedASTTable.produce.evaln ceiling Roadmap45.PositiveFrontCapacity.orderedStack =
      some tableResult := by
  let input := pack typedRoots
  have full : input < ceiling := by decide +kernel
  have const9 : (Code.const 9).evaln ceiling input = some 9 := constHit full (n:=9) (by decide +kernel)
  have pair9 := evaln_pair_at _ _ _ _ _ (show Code.id.evaln ceiling input = some input from idHit full) const9
  have tab := evaln_comp_at _ _ _ _ _ pair9 table
  have right : Code.right.evaln ceiling input = some (Nat.pair (ast A) (pack Γ)) := by
    have result : Hit ceiling snd input := s full
    exact result.trans (congrArg some (by decide +kernel))
  have inside : Code.right.evaln ceiling (Nat.pair (ast A) (pack Γ)) = some (pack Γ) := by
    have result : Hit ceiling snd (Nat.pair (ast A) (pack Γ)) := s (by decide +kernel)
    simpa only [Hit, snd, Nat.unpair_pair] using result
  have context := evaln_comp_at _ _ _ _ _ right inside
  exact evaln_comp_at _ _ _ _ _ ordered (evaln_pair_at _ _ _ _ _ tab context)

#print axioms emitWalk
#print axioms table_at_walk
#print axioms producer_at_table
end Roadmap45.ASTTableCapacity
