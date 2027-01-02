import LeafRow
import LeafRankNumbers

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
set_option maxHeartbeats 200000
namespace Roadmap45.RelativeRuleBudget

open D5.S0.Rewriting
open Nat.Partrec (Code)
open P4PreparedEliminationRoot (rows A)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open GuardBounds (cap)
open ReportRoute (dispatch_at)
open P4Radix.LoadCheck (B Hit f s i both chain constHit idHit ok grow)
open private Scalar Scalar.code Scalar.value fst snd comp pair lit inc arg dispatch dispatch_value
  repeatStep from D5.S0.Rewriting.TypedSKRunCode
open private P4ShallowOrdinal.cursor P4ShallowOrdinal.remaining needleValue pos matchPos headAst
  tailRows same step scalar step_cons step_hit from ShallowOrdinal
open private cons from TypeFieldSequence
open private equalFlag_value from PairBoundaryCode
open private evaln_comp_at from GuardBounds
open private relativeRule from TwoRoundReport

local notation "floorFuel" => (2^4095)
private theorem proj_at {k x : Nat} {p : Scalar} (head : Read p) (fit : x < k) :
    Hit k p x ∧ Scalar.value p x ≤ x := by
  induction head generalizing x with
  | left => exact ⟨f fit, Nat.unpair_left_le _⟩
  | right => exact ⟨s fit, Nat.unpair_right_le _⟩
  | along _ _ a b =>
    obtain ⟨rb, le⟩ := b fit
    obtain ⟨ra, le'⟩ := a (le.trans_lt fit)
    exact ⟨chain rb ra, le'.trans le⟩

local macro "ord_proj" : tactic =>
  `(tactic| exact (proj_at (by repeat' first | apply Read.left | apply Read.right | apply Read.along)
    (by assumption)).1)

attribute [local irreducible] leafCursor

private theorem rank_step_at (j t : Nat) (hj : j < 3) (ht : t < 3) :
    Hit floorFuel step (leafCursor j t) := by
  let k := floorFuel
  let x := leafCursor j t
  have inSize : B 900 x := cursor_data j t hj (by omega)
  have geom : B 1024 x := grow inSize (by decide)
  have fit : x < k := ok inSize (by decide +kernel)
  have matchHit : Hit k matchPos x := by unfold matchPos; ord_proj
  have matchSize := cursor_mark j t hj ht
  have hold : Hit k arg x ∧ B 900 (Scalar.value arg x) := ⟨idHit fit, inSize⟩
  have output := cursor_data j (t+1) hj (by omega)
  rw [← cursor_transition j t hj ht] at output
  change B 900 (Scalar.value step x) at output
  unfold step at output ⊢
  refine dispatch_at (k:=k) le_rfl geom matchHit matchSize ?_ (fun _ => hold)
  intro miss
  have listHit : Hit k P4ShallowOrdinal.remaining x := f fit
  have listSize := cursor_list j t hj ht
  have after := output
  rw [dispatch_value, ite_eq_left miss] at after
  refine ⟨dispatch_at (k:=k) le_rfl geom listHit listSize (fun _ => hold) ?_, after⟩
  intro live
  have after' := after
  rw [dispatch_value, ite_eq_right live] at after'
  have n : Hit k needleValue x :=
    chain (s fit) (f ((Nat.unpair_right_le x).trans_lt fit))
  have lx : x.unpair.1 < k := (Nat.unpair_left_le x).trans_lt fit
  have lx2 : x.unpair.1.unpair.2 < k := (Nat.unpair_right_le x.unpair.1).trans_lt lx
  have head : Hit k headAst x := chain (chain (f fit) (s lx)) (f lx2)
  have tail : Hit k tailRows x := chain (chain (f fit) (s lx)) (s lx2)
  have rx : x.unpair.2 < k := (Nat.unpair_right_le x).trans_lt fit
  have rx2 : x.unpair.2.unpair.2 < k := (Nat.unpair_right_le x.unpair.2).trans_lt rx
  have position : Hit k pos x := chain (chain (s fit) (s rx)) (f rx2)
  have increment : Hit k (comp inc pos) x :=
    chain position (i ((Nat.unpair_left_le x.unpair.2.unpair.2).trans_lt rx2))
  obtain ⟨a,b⟩ := cursor_operands j t hj ht
  have compare : Hit k same x := chain (both n head) (equal_at (k:=k) le_rfl a b)
  have flag : B 512 (Scalar.value same x) := by
    simp only [same, comp, pair, equalFlag_value]
    unfold B
    split <;> decide
  refine ⟨dispatch_at (k:=k) le_rfl geom compare flag ?_ ?_, after'⟩
  · intro different
    refine ⟨both tail (both n (both increment (constHit fit (Nat.two_pow_pos _)))), ?_⟩
    rwa [dispatch_value, ite_eq_left different] at after'
  · intro matched
    refine ⟨both listHit (both n (both position increment)), ?_⟩
    rwa [dispatch_value, ite_eq_right matched] at after'

private theorem states (j t : Nat) (hj : j < 3) (ht : t ≤ 3) :
    ((Scalar.value step)^[t]) (leafCursor j 0) = leafCursor j t := by
  induction t with
  | zero => rfl
  | succ t ih =>
    rw [Function.iterate_succ_apply', ih (by omega), cursor_transition j t hj (by omega)]

theorem rank_at (j : Nat) (hj : j < 3) :
    P4ShallowOrdinal.code.evaln cap (rankInput j) = some (rankResult j) := by
  let x := rankInput j
  have full : x < cap := by dsimp only [x]; interval_cases j <;> decide +kernel
  have readNeedle : Hit cap (comp fst snd) x := by ord_proj
  have count : Hit cap (comp snd snd) x := by ord_proj
  let init := pair fst (pair (comp fst snd) (pair (lit 0) (lit 0)))
  have build : Hit cap (pair init (comp snd snd)) x :=
    both (both (f full) (both readNeedle (both (constHit full (Nat.two_pow_pos _))
      (constHit full (Nat.two_pow_pos _))))) count
  have exactBuild : Scalar.value (pair init (comp snd snd)) x = Nat.pair (leafCursor j 0) 3 := by
    obtain ⟨shape, first⟩ := cursor_input j hj
    dsimp only [x, init]
    rw [← shape, first]
    simp only [pair, comp, fst, snd, lit, Nat.unpair_pair, P4ShallowOrdinal.cursor]
  have loop := ReportRoute.loop_at (leafCursor j 0) 3 cap floorFuel step (cursor_data j 0 hj (by decide))
    (by decide) le_rfl (by decide +kernel)
    (fun t ht => by rw [states j t hj (by omega)]; exact rank_step_at j t hj ht)
    (fun t ht => by rw [states j t hj (by omega)]; exact cursor_data j t hj (by omega))
  have loopOut : (Scalar.code (repeatStep step)).evaln cap (Nat.pair (leafCursor j 0) 3) =
      some (leafCursor j 3) := eval_hit loop (by simp only [repeatStep, Nat.unpair_pair, states j 3 hj (by decide)])
  have finalFit : leafCursor j 3 < cap := ok (cursor_data j 3 hj le_rfl) (by decide +kernel)
  have readFlag : Hit cap matchPos (leafCursor j 3) := by unfold matchPos; ord_proj
  have output := rank_table j hj
  exact evaln_comp_at _ _ _ _ _ (evaln_comp_at _ _ _ _ _ (eval_hit build exactBuild) loopOut)
    (eval_hit readFlag output)

theorem relative_at_capacity :
    relativeRule.evaln cap ReportRoute.rootWorld = some 4 :=
  relative_from_rank rank_at

#print axioms rank_at
#print axioms relative_at_capacity
end Roadmap45.RelativeRuleBudget
