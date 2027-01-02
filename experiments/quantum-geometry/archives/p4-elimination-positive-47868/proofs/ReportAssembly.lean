import RootScan
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open P4Radix.LoadCheck (B Hit f s chain both bound grow idHit)
open P4Radix.ImportWord (word bit limit positive limit_succ split_word)
open P4RootWord (square_shell)
open P4WideNumeral (assemble assemble_value)
open P4WideDigits (subtract subtract_value)
open private Scalar Scalar.code Scalar.value fst snd arg pair comp from D5.S0.Rewriting.TypedSKRunCode
open private wideBits from PositiveFrontCapacity
open private orient orient_value from WideNumeral
open private relativeRule from TwoRoundReport
open P4PreparedEliminationRoot (marks)

local notation "budget" => GuardBounds.cap

private theorem orient_at (d q r : Nat) (hd : d ≤ 6) (hq : q < limit d) (hr : r < limit d) :
    Hit budget (orient d) (Nat.pair (word d q) (word d r)) := by
  let x := Nat.pair (word d q) (word d r)
  let delta := comp (subtract d) (pair snd fst)
  have small : B 256 x := bound (wideBits _ (by omega) _) (wideBits _ (by omega) _)
  have full : x < budget := grow small (by decide : 256 ≤ 4096)
  have difference : Hit budget delta x := by
    apply chain (both (s full) (f full))
    simp only [pair, fst, snd, x, Nat.unpair_pair]
    exact subtract_at _ _ _ hd
  have view : Scalar.value delta x =
      Nat.pair (word d (if q ≤ r then r-q else limit d+r-q)) (if q ≤ r then 1 else 0) := by
    simp only [delta, x, comp, pair, fst, snd, Nat.unpair_pair, subtract_value _ _ _ hr hq]
  have safe : Scalar.value delta x < budget := by
    rw [view]
    exact grow (bound (wideBits _ (by omega) _) (show B 128 _ from by unfold B; split <;> decide))
      (by decide : 256 ≤ 4096)
  have check : Hit budget (comp snd delta) x := chain difference (s safe)
  have left : Hit budget (comp fst delta) x := chain difference (f safe)
  have enough : IndexedWindow.Bounded.enough budget := by unfold IndexedWindow.Bounded.enough; decide +kernel
  apply IndexedWindow.Bounded.dispatchWide enough (grow small (by decide)) check
  · simp only [comp, view, snd, Nat.unpair_pair, B]
    split <;> decide
  · intro _
    refine ⟨both (s full) (f full), ?_⟩
    simp only [x, pair, snd, fst, Nat.unpair_pair]
    exact grow (bound (wideBits _ (by omega) _) (wideBits _ (by omega) _)) (by decide : 256 ≤ 512)
  · intro _
    refine ⟨both (f full) left, ?_⟩
    have eq : Scalar.value (comp fst delta) x = word d (if q ≤ r then r-q else limit d+r-q) := by
      simp only [comp, view, fst, Nat.unpair_pair]
    change B 512 (Nat.pair (Scalar.value fst x) (Scalar.value (comp fst delta) x))
    rw [eq]
    have leftValue : Scalar.value fst x = word d q := by simp only [x, fst, Nat.unpair_pair]
    rw [leftValue]
    exact grow (bound (wideBits d (by omega) _) (wideBits d (by omega) _)) (by decide : 256 ≤ 512)

private theorem smaller (d a b : Nat) (hd : d+1 ≤ 6)
    (left : Hit budget (assemble d) (word d a)) (right : Hit budget (assemble d) (word d b)) :
    Hit budget (pair (comp (assemble d) (comp fst fst)) (comp (assemble d) (comp fst snd)))
      (Nat.pair (word (d+1) a) (word (d+1) b)) := by
  let x := Nat.pair (word (d+1) a) (word (d+1) b)
  have full : x < budget := grow (bound (wideBits _ (by omega) _) (wideBits _ (by omega) _))
    (by decide : 256 ≤ 4096)
  have l := (Nat.unpair_left_le x).trans_lt full
  have r := (Nat.unpair_right_le x).trans_lt full
  apply both
  · apply chain (chain (f full) (f l))
    simp only [comp, fst, x, Nat.unpair_pair, split_word]
    exact left
  · apply chain (chain (s full) (f r))
    simp only [comp, fst, snd, x, Nat.unpair_pair, split_word]
    exact right

theorem assemble_at (d n : Nat) (hd : d ≤ 6) (fit : n < limit d) :
    Hit budget (assemble d) (word d n) := by
  induction d generalizing n with
  | zero => exact idHit (grow (wideBits _ (by decide) _) (by decide : 128 ≤ 4096))
  | succ d ih =>
    obtain ⟨q,r,shell,eq,span⟩ := square_shell d n fit
    have qb : q < limit d := by
      by_contra! le
      have order := Nat.pow_le_pow_left le 2
      rw [pow_two (limit d), ← limit_succ] at order
      omega
    have high : limit d ≤ limit (d+1) := by
      rw [limit_succ]
      exact Nat.le_mul_of_pos_right _ (positive d)
    have rb : r < limit (d+1) := by omega
    have ordered := orient_at (d+1) q r hd (qb.trans_le high) rb
    rw [assemble]
    apply chain (chain (shell_at d n hd) (by rw [shell]; exact ordered))
    simp only [comp, shell, orient_value _ _ _ (qb.trans_le high) rb]
    by_cases h : q ≤ r
    · rw [ite_eq_left h]
      exact smaller _ _ _ hd (ih _ (by omega) qb) (ih _ (by omega) (by omega))
    · rw [ite_eq_right h]
      exact smaller _ _ _ hd (ih _ (by omega) (by omega)) (ih _ (by omega) qb)

theorem numeral : (Scalar.code (assemble 5)).evaln budget (word 5 marks) = some marks := by
  have bound : marks < limit 5 := by decide +kernel
  have hit := assemble_at 5 marks (by decide) bound
  rw [Hit, assemble_value _ _ bound] at hit
  exact hit

theorem report_at_cap (selected : relativeRule.evaln budget rootWorld = some 4) :
    P4TwoRoundReport.produce.evaln budget original = some digit :=
  original_report_at_cap world_at_cap selected (finished numeral)

#print axioms numeral
#print axioms report_at_cap
end Roadmap45.ReportRoute
