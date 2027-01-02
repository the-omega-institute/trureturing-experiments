import ASTTableWalk
import ASTTableFind

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ASTTableCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open TypedSK (Ty)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4PreparedEliminationRoot (A C rows Γ)
open Roadmap45.ReportRoute (dispatch_at)
open private Scalar Scalar.code Scalar.value fst snd lit comp pair arg dispatch dispatch_value inc
  from D5.S0.Rewriting.TypedSKRunCode
open private visit visitState visit_root visit_empty afterRoot insert indexPack
  top rest budget seen addSeen children member head tail push from TypeASTTableIndexed
open private D5.S0.Rewriting.P4FormulaIndex.chain D5.S0.Rewriting.P4FormulaIndex.find from DynamicFormulaIndex
open private workAndSeen visitAtStage from ASTTableWalk
open private cons from TypeFieldSequence
local notation "rootB" => P4PreparedEliminationRoot.B
local notation "visitCap" => (2^4095+16)
local notation "ceiling" => GuardBounds.cap

private theorem constructorPush {x : Nat} {a t : Scalar} (full : x < visitCap)
    (h : Hit visitCap a x) (r : Hit visitCap t x) : Hit visitCap (push a t) x :=
  both (constHit full (n:=1) (by decide)) (both h r)

private theorem childrenHit {x : Nat} (capX : B 1024 x)
    (headCap : B 512 (Scalar.value top x))
    (out : B 900 (Scalar.value children x)) : Hit visitCap children x := by
  have full := ok capX (by decide : 2^1024 ≤ visitCap)
  have W := subL full
  have pair' := right (f full) W
  have P := subR W
  have tPath : Hit visitCap top x := left pair' P
  have restPath : Hit visitCap rest x := right pair' P
  have headFit := ok headCap (by decide : 2^512 ≤ visitCap)
  have body := right tPath headFit
  have bodyFit := subR headFit
  have first := left body bodyFit
  have second := right body bodyFit
  have yes := constructorPush full first (constructorPush full second restPath)
  change Hit visitCap (dispatch (comp fst top) rest (push (comp fst (comp snd top)) (push (comp snd (comp snd top)) rest))) x
  refine dispatch_at (by decide : 2^4095 ≤ visitCap) capX (left tPath headFit) (leftB headCap)
    (fun z => ⟨restPath, ?_⟩) (fun nz => ⟨yes, ?_⟩)
  · simpa only [children, dispatch_value, ite_eq_left z] using out
  · simpa only [children, dispatch_value, ite_eq_right nz] using out

private theorem memberHit {x : Nat} (capX : B 1024 x) (xs : List Nat)
    (query : Scalar.value top x ≤ 37) (shape : Scalar.value seen x = P4FormulaIndex.pack xs)
    (entry : ∀ a ∈ xs, a ≤ 37) (len : xs.length ≤ 3) (width : B 64 (D5.S0.Rewriting.P4FormulaIndex.chain xs)) :
    Hit visitCap (member top seen) x := by
  have full := ok capX (by decide : 2^1024 ≤ visitCap)
  have h : Hit visitCap top x := left (right (f full) (subL full)) (subR (subL full))
  have s' : Hit visitCap seen x := left (s full) (subR full)
  have eq : Scalar.value (pair top seen) x = Nat.pair (Scalar.value top x) (P4FormulaIndex.pack xs) := by
    simp only [pair, shape]
  exact chain (both h s') (eq.symm ▸ findAt _ query _ entry len width)

private theorem addSeenHit {x : Nat} (full : x < visitCap) : Hit visitCap addSeen x := by
  have t : Hit visitCap top x := left (right (f full) (subL full)) (subR (subL full))
  have s' : Hit visitCap seen x := left (s full) (subR full)
  have X := subL (subR full)
  exact both (chain (left s' X) (i (subL X))) (both t (right s' X))

private theorem visitHit {x : Nat} (room : B 1024 x) (all : B 900 (Scalar.value visit x))
    (headCap : B 512 (Scalar.value top x))
    (chCap : Scalar.value fst x ≠ 0 → B 900 (Scalar.value children x))
    (mem : Scalar.value fst x ≠ 0 → Hit visitCap (member top seen) x)
    (flag : Scalar.value fst x ≠ 0 → B 512 (Scalar.value (member top seen) x))
    (seenSize : B 900 (Scalar.value seen x)) (newSize : B 900 (Scalar.value addSeen x))
    (walkFlag : B 512 (Scalar.value fst x)) (idle : B 900 x) :
    Hit visitCap visit x := by
  have full := ok room (by decide : 2^1024 ≤ visitCap)
  have old : Hit visitCap seen x := left (s full) (subR full)
  have b : Hit visitCap budget x := right (s full) (subR full)
  change Hit visitCap (dispatch fst arg (pair children (pair (dispatch (member top seen) addSeen seen) budget))) x
  refine dispatch_at (by decide : 2^4095 ≤ visitCap) room (f full) walkFlag
    (fun _ => ⟨idHit full, idle⟩) ?_
  intro actual
  have data := dispatch_at (by decide : 2^4095 ≤ visitCap) room (mem actual) (flag actual)
    (fun _ => ⟨addSeenHit full, newSize⟩) (fun _ => ⟨old, seenSize⟩)
  refine ⟨both (childrenHit room headCap (chCap actual)) (both data b),?_⟩
  simpa only [visit, dispatch_value fst, ite_eq_right actual] using all

private def validVisit (j : Nat) : Prop :=
  let x := walkInput j
  let xs := (workAndSeen j).2.map ast
  x < 2^900 ∧ Scalar.value fst x < 2^512 ∧
  Scalar.value top x < 2^512 ∧ Scalar.value visit x < 2^900 ∧
  Scalar.value children x < 2^900 ∧ Scalar.value seen x < 2^900 ∧
  Scalar.value addSeen x < 2^900 ∧
  Scalar.value top x ≤ 37 ∧
  Scalar.value seen x = P4FormulaIndex.pack xs ∧
  xs.length ≤ 3 ∧ D5.S0.Rewriting.P4FormulaIndex.chain xs < 2^64 ∧
  Scalar.value (member top seen) x < 2^512

private instance validVisitDec (j : Nat) : Decidable (validVisit j) := by
  unfold validVisit
  infer_instance

private theorem fixedVisits : ∀ j : Fin 9, validVisit j.val := by
  decide +kernel

private theorem fixedTypes :
    ∀ j : Fin 9, ((workAndSeen j.val).2.map ast).all (fun t => decide (t ≤ 37)) = true := by
  decide +kernel

theorem actualVisits (j : Nat) (stop : j < 9) :
    (Scalar.code visit).evaln visitCap (walkInput j) = some (walkInput (j+1)) := by
  let x := walkInput j
  let xs := (workAndSeen j).2.map ast
  have input := fixedVisits ⟨j,stop⟩
  have decoded : x < 2^900 ∧ Scalar.value fst x < 2^512 ∧
      Scalar.value top x < 2^512 ∧ Scalar.value visit x < 2^900 ∧
      Scalar.value children x < 2^900 ∧ Scalar.value seen x < 2^900 ∧
      Scalar.value addSeen x < 2^900 ∧ Scalar.value top x ≤ 37 ∧
      Scalar.value seen x = P4FormulaIndex.pack xs ∧ xs.length ≤ 3 ∧
      D5.S0.Rewriting.P4FormulaIndex.chain xs < 2^64 ∧
      Scalar.value (member top seen) x < 2^512 := input
  rcases decoded with ⟨fromFit,flag,topWidth,final,ch,seenW,newW,query,shape,len,chainW,memW⟩
  have bounds : ∀ t ∈ xs, t ≤ 37 :=
    fun t ht => of_decide_eq_true ((List.all_eq_true.mp (fixedTypes ⟨j,stop⟩)) t ht)
  have room : B 1024 x := grow (show B 900 x from fromFit) (by decide)
  have visited : Hit visitCap visit x :=
    visitHit room final topWidth (fun _ => ch)
      (fun _ => memberHit room xs query shape bounds len chainW)
      (fun _ => memW) seenW newW flag fromFit
  exact visited.trans (congrArg some (visitAtStage j))

#print axioms actualVisits
end Roadmap45.ASTTableCapacity
