import RootStep
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open P4Radix
open P4Radix.LoadCheck (B Hit f s chain both constHit bound grow idHit)
open P4Radix.ImportWord (word bit limit positive trim)
open P4WideDigits (subtract subtract_value shiftIn shift_value readAt read_at)
open private Scalar Scalar.value fst snd lit arg comp pair dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private trial extended stage select next scan from RootWord
open private wideBits wideDigit from PositiveFrontCapacity

local notation "budget" => GuardBounds.cap

private theorem read_at_budget (d i : Nat) (g : Nat → Nat) (valid : ∀ j, g j ≤ 1)
    (hd : d ≤ 6) (hi : i < 2^d) :
    Hit budget (readAt d i) (Digits.block d g) := by
  induction d generalizing i g with
  | zero => exact idHit (grow (wideDigit _ (by omega) _ valid) (by decide : 128 ≤ 4096))
  | succ d ih =>
    have x : Digits.block (d+1) g < budget :=
      grow (wideDigit _ (by omega) _ valid) (by decide : 128 ≤ 4096)
    rw [readAt]
    by_cases low : i < 2^d
    · rw [ite_eq_left low]
      apply chain (f x)
      simp only [fst, Digits.block, Nat.unpair_pair]
      exact ih _ _ valid (by omega) low
    · rw [ite_eq_right low]
      apply chain (s x)
      simp only [snd, Digits.block, Nat.unpair_pair]
      rw [pow_succ] at hi
      exact ih _ _ (fun j => valid (2^d+j)) (by omega) (by omega)

private theorem preserves (d q r b c : Nat) (hb : b < 2) (hc : c < 2) :
    ∃ l z, Scalar.value (next d) (Nat.pair (Nat.pair b c) (Nat.pair (word d q) (word d r))) =
      Nat.pair (word d l) (word d z) := by
  let a := 2*(2*r+b)+c
  let t := 2*(2*q+0)+1
  have ra := Nat.mod_lt a (positive d)
  have rt := Nat.mod_lt t (positive d)
  simp only [next, stage, pair, extended, trial, comp, lit, fst, snd, Nat.unpair_pair,
    shift_value _ _ _ hb, shift_value _ _ _ hc, shift_value _ _ _ (by decide : 0 < 2),
    shift_value _ _ _ (by decide : 1 < 2)]
  change ∃ l z, Scalar.value (select d) (Nat.pair (word d q) (Nat.pair (word d a)
    (Scalar.value (subtract d) (Nat.pair (word d a) (word d t))))) = _
  rw [← trim d a, ← trim d t, subtract_value _ _ _ ra rt]
  by_cases borrow : t % limit d ≤ a % limit d
  · refine ⟨2*q+1, a%limit d-t%limit d, ?_⟩
    simp [select, comp, pair, fst, snd, dispatch_value, borrow, shift_value _ _ _ (by decide : 1 < 2)]
  · refine ⟨2*q+0, a%limit d, ?_⟩
    simp [select, comp, pair, fst, snd, dispatch_value, borrow, shift_value _ _ _ (by decide : 0 < 2)]

theorem scan_at (d k n q r : Nat) (hd : d ≤ 6) (hk : 2*k ≤ 2^d) :
    Hit budget (scan d k) (Nat.pair (word d n) (Nat.pair (word d q) (word d r))) := by
  induction k generalizing q r with
  | zero =>
    have small : B 512 (Nat.pair (word d n) (Nat.pair (word d q) (word d r))) :=
      bound (grow (wideBits d (by omega) _) (by decide))
        (bound (wideBits d (by omega) _) (wideBits d (by omega) _))
    exact s (grow small (by decide : 512 ≤ 4096))
  | succ k ih =>
    let x := Nat.pair (word d n) (Nat.pair (word d q) (word d r))
    have small : B 512 x := bound (grow (wideBits d (by omega) _) (by decide))
        (bound (wideBits d (by omega) _) (wideBits d (by omega) _))
    have full : x < budget := grow small (by decide : 512 ≤ 4096)
    have read (i : Nat) (hi : i < 2^d) : Hit budget (comp (readAt d i) fst) x := by
      apply chain (f full)
      simp only [x, fst, Nat.unpair_pair]
      exact read_at_budget d i (bit n) (fun _ => Nat.le_of_lt_succ (Nat.mod_lt _ (by decide))) hd hi
    let packet := pair (comp (readAt d (2*k+1)) fst) (comp (readAt d (2*k)) fst)
    have valid : Hit budget packet x := both (read _ (by omega)) (read _ (by omega))
    have bp : bit n (2*k+1) < 2 := Nat.mod_lt _ (by decide)
    have cp : bit n (2*k) < 2 := Nat.mod_lt _ (by decide)
    have incoming : Scalar.value (pair packet snd) x =
        Nat.pair (Nat.pair (bit n (2*k+1)) (bit n (2*k))) (Nat.pair (word d q) (word d r)) := by
      simp only [packet, pair, comp, fst, snd, x, Nat.unpair_pair, word,
        read_at _ _ _ (by omega : 2*k+1 < 2^d), read_at _ _ _ (by omega : 2*k < 2^d)]
    have nextHit : Hit budget (comp (next d) (pair packet snd)) x := by
      apply chain (both valid (s full))
      rw [incoming]
      exact next_at _ _ _ _ _ hd bp cp
    rw [scan]
    apply chain (both (f full) nextHit)
    simp only [pair, comp, fst, x, Nat.unpair_pair]
    rw [show Nat.pair (Scalar.value packet x) (Scalar.value snd x) =
      Nat.pair (Nat.pair (bit n (2*k+1)) (bit n (2*k))) (Nat.pair (word d q) (word d r)) from incoming]
    obtain ⟨l,z,eq⟩ := preserves d q r _ _ bp cp
    rw [eq]
    exact ih l z (by omega)

theorem shell_at (d n : Nat) (hd : d+1 ≤ 6) :
    Hit budget (P4RootWord.squareShell d) (word (d+1) n) := by
  have full : word (d+1) n < budget := grow (wideBits _ (by omega) _) (by decide : 128 ≤ 4096)
  apply chain (both (idHit full) (constHit full (by decide +kernel)))
  simp only [pair, arg, id_eq, lit]
  have zero : Nat.pair (word (d+1) 0) (word (d+1) 0) = 0 := by rw [ImportWord.zero]; rfl
  rw [← zero]
  exact scan_at _ _ _ _ _ hd (by rw [pow_succ]; omega)

#print axioms shell_at
end Roadmap45.ReportRoute
