import ReportAssembly
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open P4Radix
open P4Radix.LoadCheck (B Hit f s chain both constHit bound grow idHit widen)
open P4Radix.ImportWord (word bit limit convert convert_value)
open private Scalar Scalar.value arg fst snd lit comp pair repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private boundaryShift shiftDown shift_value from FastGoalHalving
open private wideBits wideDigit convertWide from PositiveFrontCapacity
open private dividePow shift_many from BinaryStrip

local notation "budget" => GuardBounds.cap

private theorem first_digit (d : Nat) (g : Nat → Nat) (small : ∀ i, g i ≤ 1) (hd : d ≤ 6) :
    Hit (2^4095) (P4WideDigits.readAt d 0) (Digits.block d g) := by
  have full := grow (wideDigit d (by omega) g small) (by decide : 128 ≤ 4095)
  induction d with
  | zero => exact idHit full
  | succ d ih =>
    rw [P4WideDigits.readAt, ite_eq_left (Nat.two_pow_pos _)]
    apply chain (f full)
    simp only [fst, Digits.block, Nat.unpair_pair]
    exact ih (by omega) (grow (wideDigit _ (by omega) g small) (by decide : 128 ≤ 4095))

private theorem slide_right (d carry : Nat) (g : Nat → Nat) (small : ∀ i, g i ≤ 1)
    (hd : d ≤ 6) (hc : carry ≤ 1) :
    Hit (2^4095) (boundaryShift d) (Nat.pair carry (Digits.block d g)) := by
  have full : Nat.pair carry (Digits.block d g) < 2^4095 :=
    grow (bound (hc.trans_lt (by decide)) (wideDigit _ (by omega) _ small)) (by decide : 256 ≤ 4095)
  induction d generalizing g carry with
  | zero => exact f full
  | succ d ih =>
    have inner := (Nat.unpair_right_le _).trans_lt full
    have first := chain (s full) (f inner)
    have second := chain (s full) (s inner)
    have lower : Scalar.value (comp snd snd) (Nat.pair carry (Digits.block (d+1) g)) =
        Digits.block d (fun j => g (2^d+j)) := by
      simp only [comp, snd, Digits.block, Nat.unpair_pair]
    have edge : Hit (2^4095) (comp (P4WideDigits.readAt d 0) (comp snd snd))
        (Nat.pair carry (Digits.block (d+1) g)) := by
      apply chain second
      rw [lower]
      exact first_digit _ _ (fun j => small (2^d+j)) (by omega)
    rw [boundaryShift]
    apply both
    · apply chain (both edge first)
      simp only [pair, comp, fst, snd, Nat.unpair_pair, Digits.block,
        P4WideDigits.read_at _ _ _ (Nat.two_pow_pos _)]
      exact ih _ _ small (by omega) (small _)
        (grow (bound ((small _).trans_lt (by decide)) (wideDigit _ (by omega) _ small)) (by decide : 256 ≤ 4095))
    · apply chain (both (f full) second)
      simp only [pair, fst, Nat.unpair_pair, lower]
      exact ih _ _ (fun j => small (2^d+j)) (by omega) hc
        (grow (bound (hc.trans_lt (by decide)) (wideDigit _ (by omega) _ (fun j => small (2^d+j)))) (by decide : 256 ≤ 4095))

private theorem half_word (d n : Nat) (hd : d ≤ 6) :
    Hit (2^4095) (shiftDown d) (word d n) := by
  have full : word d n < 2^4095 := grow (wideBits d (by omega) n) (by decide : 128 ≤ 4095)
  apply chain (both (constHit full (by decide +kernel)) (idHit full))
  simp only [pair, lit, arg, id_eq]
  exact slide_right _ _ _ (fun _ => Nat.le_of_lt_succ (Nat.mod_lt _ (by decide))) hd (by decide)

private theorem halves (d n j : Nat) (hd : d ≤ 6) (hn : n < limit d) (hj : j ≤ 64) :
    Hit budget (repeatStep (shiftDown d)) (Nat.pair (word d n) j) := by
  have small (t : Nat) : B 900 (word d t) := grow (wideBits d (by omega) _) (by decide)
  apply loop_at _ _ _ (2^4095) _ (small n) (by omega) le_rfl (by unfold GuardBounds.cap; omega)
  · intro t _
    rw [shift_many _ _ _ hn]
    exact half_word d (n / 2^t) hd
  · intro t _
    rw [shift_many _ _ _ hn]
    exact small _

theorem divide_at (d n j : Nat) (hd : d ≤ 6) (hn : n < limit d) (hj : j ≤ 64) :
    Hit budget (dividePow d) (Nat.pair n j) := by
  have nx : n < 2^128 := hn.trans_le (Nat.pow_le_pow_right (by decide) (by
    exact (Nat.pow_le_pow_right (by decide : 0 < 2) hd).trans (by decide)))
  have full : Nat.pair n j < budget := grow (bound (p:=128) nx (by unfold B; omega))
    (by decide : 256 ≤ 4096)
  have convertHit : Hit budget (comp (convert d) fst) (Nat.pair n j) := by
    apply chain (f full)
    simp only [fst, Nat.unpair_pair]
    exact widen (convertWide d n (by omega) hn) (by decide +kernel)
  apply chain
  · apply chain (both convertHit (s full))
    simp only [pair, comp, fst, snd, Nat.unpair_pair, convert_value _ _ hn]
    exact halves d n j hd hn hj
  · simp only [comp, pair, fst, snd, Nat.unpair_pair, convert_value _ _ hn, repeatStep, shift_many _ _ _ hn]
    exact assemble_at _ _ hd ((Nat.div_le_self _ _).trans_lt hn)

#print axioms divide_at
end Roadmap45.ReportRoute
