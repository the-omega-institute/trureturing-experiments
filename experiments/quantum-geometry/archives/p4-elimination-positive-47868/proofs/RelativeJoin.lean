import RelativeArgs

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4PreparedEliminationRoot (rows A)
open GuardBounds (cap)
open ReportRoute (rootWorld)
open P4Radix.LoadCheck (B Hit f s i chain both constHit idHit)
open private Scalar Scalar.code Scalar.value fst snd comp pair lit arg sub sub_value pred repeatStep dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private left_at right_at evaln_pair_at evaln_comp_at from GuardBounds
open private joined fromRow index wCoord old dimensions goalBit packRequest from ShallowRuleJoin
open private ordered request from CompactRule
open private projection from BoundedMove
open private relativeRule from TwoRoundReport

def rowWire := P4CompactRowRead.wire rows A
def joinedArgs := Nat.pair rowWire (Nat.pair 0 (Nat.pair 0 6))
def selectedArgs := request 0 2 6 rowWire

inductive Read : Scalar → Prop
  | left : Read fst
  | right : Read snd
  | along {a b : Scalar} : Read a → Read b → Read (comp a b)

theorem Read.hit {p : Scalar} (read : Read p) {x : Nat} (fit : x < cap) :
    Hit cap p x ∧ Scalar.value p x ≤ x := by
  induction read generalizing x with
  | left => exact ⟨f fit, Nat.unpair_left_le _⟩
  | right => exact ⟨s fit, Nat.unpair_right_le _⟩
  | along _ _ a b =>
    obtain ⟨taken, smaller⟩ := b fit
    obtain ⟨chosen, size⟩ := a (smaller.trans_lt fit)
    exact ⟨chain taken chosen, size.trans smaller⟩

local macro "read_at" : tactic =>
  `(tactic| exact (Read.hit (by repeat' first | apply Read.left | apply Read.right | apply Read.along)
    (by assumption)).1)

theorem eval_hit {p : Scalar} {x v : Nat} (h : Hit cap p x) (eq : Scalar.value p x = v) :
    (Scalar.code p).evaln cap x = some v :=
  (show (Scalar.code p).evaln cap x = some (Scalar.value p x) from h).trans (congrArg some eq)

theorem sub_hit {p q : Scalar} {x : Nat} (hp : Hit cap p x) (hq : Hit cap q x)
    (smallP : Scalar.value p x ≤ 8) (smallQ : Scalar.value q x ≤ 8) :
    Hit cap (sub p q) x := by
  apply chain (both hp hq)
  simp only [pair]
  have iter (j : Nat) : ((Scalar.value pred)^[j]) (Scalar.value p x) ≤ 8 := by
    induction j with
    | zero => simpa using smallP
    | succ j ih => rw [Function.iterate_succ_apply']; exact (Nat.pred_le _).trans ih
  apply P4Radix.LoadCheck.loopHit _ _ _ (2^2049) _ (smallP.trans_lt (by decide)) (smallQ.trans (by decide : 8 ≤ 64)) (by decide +kernel)
    (by unfold cap; omega)
  · intro j _
    have size : B 1024 (((Scalar.value pred)^[j]) (Scalar.value p x)) :=
      (iter j).trans_lt (by decide)
    have id := idHit (IndexedWindow.Bounded.big le_rfl size)
    have hit := (projection le_rfl size arg id
      (by simpa [arg] using (iter j).trans (by decide : 8 ≤ 256))).2
    simp only [Hit, comp, P4Radix.Checker.Wide.evaln_comp_frame, arg, id_eq] at hit
    rw [show Code.id.evaln (2^2049) (((Scalar.value pred)^[j]) (Scalar.value p x)) =
        some (((Scalar.value pred)^[j]) (Scalar.value p x)) from id, Option.bind_some] at hit
    exact hit
  · intro j _
    exact (iter j).trans_lt (by decide)

theorem request_at_cap :
    (Scalar.code packRequest).evaln cap joinedArgs = some selectedArgs := by
  have fit : joinedArgs < cap := by decide +kernel
  have wc : Hit cap wCoord joinedArgs := by unfold wCoord; read_at
  have mark : Hit cap old joinedArgs := by unfold old; read_at
  have col : Hit cap index joinedArgs := by unfold index; read_at
  have count : Hit cap dimensions joinedArgs := by unfold dimensions; read_at
  have one : Hit cap (lit 1) joinedArgs := constHit fit (by decide +kernel)
  have sub1 := sub_hit count one (by decide +kernel) (by decide +kernel)
  have bit := sub_hit sub1 col (by simp only [sub_value]; decide +kernel) (by decide +kernel)
  have out : Hit cap packRequest joinedArgs := both (both wc bit) (both mark (f fit))
  exact eval_hit out (by
    simp only [packRequest, goalBit, wCoord, index, old, dimensions,
      joinedArgs, selectedArgs, request, comp, pair, fst, snd, lit, sub_value, Nat.unpair_pair]
    decide +kernel)

theorem hit_value_of_eq {p : Scalar} {x v : Nat}
    (h : (Scalar.code p).evaln cap x = some v) : Hit cap p x ∧ Scalar.value p x = v := by
  have member := Code.evaln_sound (show v ∈ (Scalar.code p).evaln cap x from h)
  rw [Scalar.correct] at member
  have exactValue : Scalar.value p x = v := (Part.mem_some_iff.mp member).symm
  exact ⟨h.trans (congrArg some exactValue.symm), exactValue⟩

theorem fromRow_of_ordered
    (next : P4CompactRule.nextRule.evaln cap selectedArgs = some 4) :
    (Scalar.code fromRow).evaln cap joinedArgs = some 4 := by
  have fit : joinedArgs < cap := by decide +kernel
  have val : Scalar.value fst joinedArgs = rowWire := by simp only [fst, joinedArgs, Nat.unpair_pair]
  have tag : rowWire ≠ 0 := by decide +kernel
  have calcRun : (Scalar.code (comp ordered packRequest)).evaln cap joinedArgs = some 4 :=
    evaln_comp_at _ _ _ _ _ request_at_cap next
  obtain ⟨nextHit, value⟩ := hit_value_of_eq calcRun
  have out : Hit cap fromRow joinedArgs := ReportRoute.dispatch_at (by unfold cap; decide +kernel)
    (by unfold B; decide +kernel) (f fit) (by rw [val]; unfold B; decide +kernel)
    (fun absent => False.elim (tag (val.symm.trans absent)))
    (fun _ => ⟨nextHit, by rw [value]; unfold B; decide +kernel⟩)
  exact eval_hit out (by
    rw [fromRow, dispatch_value, val, ite_eq_right tag]
    exact value)

theorem relative_of_row_ordered
    (row : P4ShallowRuleRow.fromTable.evaln cap rowArgs = some rowWire)
    (next : P4CompactRule.nextRule.evaln cap selectedArgs = some 4) :
    relativeRule.evaln cap rootWorld = some 4 := by
  have full : ruleArgs < cap := by decide +kernel
  have left := left_at rowArgs (Nat.pair 0 6) full
  have right := right_at rowArgs (Nat.pair 0 6) full
  have ordinal : (Code.comp .right .left).evaln cap rowArgs = some 0 :=
    evaln_comp_at _ _ _ _ _
      (left_at (Nat.pair table 0) 3 (by decide +kernel))
      (right_at table 0 (by decide +kernel))
  have rwRow := evaln_comp_at _ _ _ _ _ left row
  have getOrdinal := evaln_comp_at _ _ _ _ _ left ordinal
  have nextArgs := evaln_pair_at _ _ _ _ _ rwRow (evaln_pair_at _ _ _ _ _ getOrdinal right)
  apply relative_of_join
  unfold P4ShallowRuleJoin.fromTable joined
  exact evaln_comp_at _ _ _ _ _ nextArgs (fromRow_of_ordered next)

#print axioms request_at_cap
#print axioms fromRow_of_ordered
#print axioms relative_of_row_ordered
end Roadmap45.RelativeRuleBudget
