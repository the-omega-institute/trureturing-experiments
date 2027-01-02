import TermNumbersV4
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open Nat.Partrec (Code)
open P4Radix.LoadCheck (B Hit f s i chain both constHit idHit bound grow subHit)
open GuardBounds (cap)
open P4PreparedEliminationRoot (A C Γ root)
open TypedSKCodec (putTokens termTokens)
open TypedSKValueCodec (bitCode)
open TypeFieldAST (ast)
open private Scalar Scalar.code dispatch_value Scalar.value fst snd arg comp pair lit inc sub sub_value repeatStep add add_value
  from D5.S0.Rewriting.TypedSKRunCode
open private powerOfTwo power_value from BitmapRoundCode
open private addBounded from ObservationHit
open private cat cat_exact appendToken pushOne base varFrame variable_payload from ProofTermFrames

open private hyp varAST from ProofTermAST
open private scalar from FormulaOrdinal
open private hypFrame from PreparedEliminationRoot
open private evaln_comp_at evaln_pair_at left_at right_at from GuardBounds

local notation "V" => P4PreparedEliminationRoot.B

private theorem step_one : Hit (2^4095) pushOne base := by
  have full : base < 2^4095 := by decide +kernel
  have m : Scalar.value fst base = 3 := by decide +kernel
  have exponent : Hit (2^4095) powerOfTwo 3 := by
    exact power_at _ _ (by decide) (by decide +kernel)
  have power : Hit (2^4095) (comp powerOfTwo fst) base := by
    apply chain (f full)
    rw [m]
    exact exponent
  have size : Scalar.value fst base < 2^4095 := by rw [m]; decide
  exact both (chain (f full) (i size)) (addBounded (by unfold IndexedWindow.Bounded.enough; decide)
    (s full) power (by decide +kernel) (by simp only [comp, power_value, m]; decide))

private theorem var_at (j : Nat) (small : j ≤ 1) :
    P4ProofTermFrames.variableFrame.evaln cap j = some (bitCode (putTokens (termTokens (.var j)))) := by
  have fit : j < cap := by unfold cap; omega
  have app : Hit cap (repeatStep pushOne) (Nat.pair base j) := by
    apply loop_at _ _ _ (2^4095) _ (by unfold B; decide +kernel) (by omega) le_rfl (by unfold cap; omega)
    · intro k hk
      have eq : k = 0 := by omega
      subst k
      exact step_one
    · intro k hk
      have eq : k = 0 := by omega
      subst k
      simpa only [Function.iterate_zero_apply] using (show B 900 base by unfold B; decide +kernel)
  have start : Hit cap (comp (repeatStep pushOne) (pair (lit base) arg)) j :=
    chain (both (constHit fit (by decide +kernel)) (idHit fit))
      (by simp only [pair, lit, arg, id_eq]; exact app)
  let value := bitCode ([false,true,false] ++ List.replicate j true)
  have result : Hit cap varFrame j := by
    apply chain start
    simp only [comp, pair, lit, arg, id_eq, repeatStep, Nat.unpair_pair, variable_payload]
    have room : value < cap := by dsimp only [value]; interval_cases j <;> decide +kernel
    exact both (chain (f room) (i ((Nat.unpair_left_le _).trans_lt room))) (s room)
  have member : Scalar.value varFrame j ∈ P4ProofTermFrames.variableFrame.eval j := Code.evaln_sound result
  rw [P4ProofTermFrames.var_frame] at member
  rw [Hit, Part.mem_some_iff.mp member] at result
  exact result

private theorem variable_at (needle : TypedSK.Ty) (present : needle = V ∨ needle = C)
    (idx : Nat) (bounded : idx ≤ 1) (eq : Γ.idxOf needle = idx) :
    hypFrame.evaln cap (Nat.pair (ast needle) fields) =
      some (bitCode (putTokens (termTokens (.var idx)))) := by
  let x := Nat.pair (ast needle) fields
  have full : x < cap := by rcases present with rfl | rfl <;> decide +kernel
  have rank := rank_at needle present
  have rankVal : Scalar.value scalar x = idx+1 := by
    rcases present with rfl | rfl <;> rw [← eq] <;> decide +kernel
  have input : Hit cap (pair scalar (lit 0)) x := both rank (constHit full (by decide +kernel))
  have inner : Scalar.value (pair scalar (lit 0)) x = Nat.pair (idx+1) 0 := by
    simp only [pair, lit, rankVal]
  have branch_hit : Hit cap hyp x := by
    apply chain input
    rw [inner]
    have full' : Nat.pair (idx+1) 0 < cap := by interval_cases idx <;> decide +kernel
    have size' : B 1024 (Nat.pair (idx+1) 0) := by interval_cases idx <;> unfold B <;> decide +kernel
    have flag : B 512 (Scalar.value fst (Nat.pair (idx+1) 0)) := by
      simp only [B, fst, Nat.unpair_pair]; omega
    apply IndexedWindow.Bounded.dispatchWide (by unfold IndexedWindow.Bounded.enough; decide +kernel)
      size' (f full') flag
    · exact fun _ => ⟨constHit full' (by decide +kernel), by simp [lit, B]⟩
    · intro _
      have sub := subHit (by decide +kernel) (f full') (constHit (n:=1) full' (by decide +kernel))
        (by simp only [fst, Nat.unpair_pair]; omega) (by simp [lit])
      exact ⟨both (constHit full' (by decide +kernel)) (both (constHit full' (by decide +kernel)) sub),
        by interval_cases idx <;> unfold B <;> decide +kernel⟩
  have hit : P4ProofTermAST.hypothesis.evaln cap x = some (Nat.pair 1 (Nat.pair 0 idx)) := by
    have eq' : Scalar.value hyp x = Nat.pair 1 (Nat.pair 0 idx) := by
      simp only [hyp, comp, rankVal, dispatch_value, fst, Nat.unpair_pair, Nat.succ_ne_zero,
        ite_false, pair, lit, varAST, sub_value, Nat.add_sub_cancel]
    rw [Hit, eq'] at branch_hit
    exact branch_hit
  have right := right_at 1 (Nat.pair 0 idx) (by interval_cases idx <;> decide +kernel)
  have ordinal := right_at 0 idx (by interval_cases idx <;> decide +kernel)
  exact evaln_comp_at _ _ _ _ _ (evaln_comp_at _ _ _ _ _ hit
    (evaln_comp_at _ _ _ _ _ right ordinal)) (var_at _ bounded)

#print axioms variable_at
end Roadmap45.ReportRoute
