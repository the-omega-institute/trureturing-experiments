import ContextWidthCapacity
import ReportAssembly
import Batteries.Tactic.OpenPrivate
set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ContextBuild

open D5.S0.Rewriting
open P4Radix
open P4Radix.LoadCheck (B Hit f s chain both constHit idHit bound grow widen)
open P4Radix.ImportWord (word bit limit positive trim)
open P4WideDigits (subtract shiftIn)
open private Scalar Scalar.value fst snd lit arg comp pair dispatch
  from D5.S0.Rewriting.TypedSKRunCode
open private inv inv_word from WideDigits
open private slide slide_value from Digits
open private wideBits wideDigit rippleWide slideWide from PositiveFrontCapacity

local notation "budget" => (2^4095 : Nat)

theorem inv_at (d : Nat) (hd : d ≤ 6) (g : Nat → Nat) (small : ∀ i, g i ≤ 1) :
    Hit budget (inv d) (Digits.block d g) := by
  induction d generalizing g with
  | zero =>
    have b := small 0
    have valid : B 1024 (g 0) := b.trans_lt (by decide)
    have enough : IndexedWindow.Bounded.enough budget := by unfold IndexedWindow.Bounded.enough; decide +kernel
    have full := IndexedWindow.Bounded.big enough valid
    change Hit budget (dispatch arg (lit 1) (lit 0)) (g 0)
    apply IndexedWindow.Bounded.dispatchWide enough valid (idHit full) (by
      simp only [arg, id_eq, B]; omega)
    · exact fun _ => ⟨constHit full (by decide +kernel), by simp [lit, B]⟩
    · exact fun _ => ⟨constHit full (by decide +kernel), by simp [lit, B]⟩
  | succ d ih =>
    have input : Digits.block (d+1) g < budget :=
      grow (wideDigit _ (by omega) _ small) (by decide : 128 ≤ 4095)
    rw [inv, Digits.block]
    apply both
    · apply chain (f (by simpa only [Digits.block] using input))
      simp only [fst, Nat.unpair_pair]
      exact ih (by omega) _ small
    · apply chain (s (by simpa only [Digits.block] using input))
      simp only [snd, Nat.unpair_pair]
      exact ih (by omega) _ (fun i => small (2^d+i))

theorem subtract_at (d x y : Nat) (hd : d ≤ 6) :
    Hit budget (subtract d) (Nat.pair (word d x) (word d y)) := by
  have fX := wideBits d (by omega) x
  have fY := wideBits d (by omega) y
  have input : Nat.pair (word d x) (word d y) < budget :=
    grow (bound fX fY) (by decide : 256 ≤ 4095)
  have invY : Hit budget (inv d) (word d y) :=
    inv_at d hd (bit y) (fun i => Nat.le_of_lt_succ (Nat.mod_lt _ (by decide)))
  have takeY := chain (s input) (show Hit budget (inv d) (Scalar.value snd (Nat.pair (word d x) (word d y))) by
    simpa only [snd, Nat.unpair_pair] using invY)
  apply chain (both (f input) (both takeY (constHit input (by decide +kernel))))
  simp only [pair, comp, fst, snd, lit, Nat.unpair_pair]
  have fit := Nat.mod_lt y (positive d)
  rw [← trim d y, inv_word _ _ fit, ← trim d x]
  exact widen (rippleWide d _ _ _ (by omega) (Nat.mod_lt _ (positive d)) (by omega) le_rfl)
    (by decide +kernel)

theorem shift_at (d b x : Nat) (hd : d ≤ 6) (hb : b ≤ 1) :
    Hit budget (shiftIn d) (Nat.pair b (word d x)) := by
  have work : Hit budget (slide d) (Nat.pair b (word d x)) :=
    widen (slideWide d (by omega) b hb (bit x) (fun _ => Nat.le_of_lt_succ (Nat.mod_lt _ (by decide))))
      (by decide +kernel)
  apply chain work
  apply f
  simp only [word, slide_value]
  have limit : ∀ i, P4Radix.Digits.place b (bit x) i ≤ 1 := by
    intro i
    cases i with
    | zero => exact hb
    | succ i => exact Nat.le_of_lt_succ (Nat.mod_lt _ (by decide))
  have value := wideDigit d (by omega) (P4Radix.Digits.place b (bit x)) limit
  exact grow (bound value (show B 128 (bit x (2^d-1)) from
    (Nat.mod_lt _ (by decide : 0 < 2)).trans_le (by decide))) (by decide : 256 ≤ 4095)


end Roadmap45.ContextBuild

namespace Roadmap45.ContextBuild

open D5.S0.Rewriting
open P4Radix
open P4Radix.LoadCheck (B Hit f s chain both constHit bound grow)
open P4Radix.ImportWord (word bit limit positive trim)
open P4WideDigits (subtract subtract_value shiftIn shift_value)
open private Scalar Scalar.value fst snd lit arg comp pair dispatch
  from D5.S0.Rewriting.TypedSKRunCode
open private trial extended stage select next from RootWord
open private wideBits from PositiveFrontCapacity

local notation "budget" => (2^4095 : Nat)

private theorem wrap {d x : Nat} (hd : d ≤ 6) : B 128 (word d x) :=
  wideBits d (by omega) x

private theorem step_select (d q t z flag : Nat) (hd : d ≤ 6) (bitFlag : flag ≤ 1) :
    Hit budget (select d)
      (Nat.pair (word d q) (Nat.pair (word d t) (Nat.pair (word d z) flag))) := by
  let a := Nat.pair (word d q) (Nat.pair (word d t) (Nat.pair (word d z) flag))
  have b1 : B 256 (Nat.pair (word d z) flag) :=
    bound (wrap hd) (bitFlag.trans_lt (by decide))
  have b2 : B 512 a.unpair.2 := by
    simp only [a, Nat.unpair_pair]
    exact bound (grow (wrap hd) (by decide)) b1
  have b3 : B 1024 a := by
    simp only [a, Nat.unpair_pair] at b2
    exact bound (grow (wrap hd) (by decide)) b2
  have full : a < budget := grow b3 (by decide : 1024 ≤ 4095)
  have right := (Nat.unpair_right_le a).trans_lt full
  have inner := (Nat.unpair_right_le a.unpair.2).trans_lt right
  have get : Hit budget (comp snd (comp snd snd)) a := chain (chain (s full) (s right)) (s inner)
  have getValue : Scalar.value (comp snd (comp snd snd)) a = flag := by
    simp only [a, comp, snd, Nat.unpair_pair]
  have read := chain (s full) (f right)
  have diff := chain (chain (s full) (s right)) (f inner)
  apply both
  · apply chain (both get (f full))
    simp only [pair, fst, getValue, a, Nat.unpair_pair]
    exact shift_at d flag q hd bitFlag
  · have enough : IndexedWindow.Bounded.enough budget := by unfold IndexedWindow.Bounded.enough; decide +kernel
    refine IndexedWindow.Bounded.dispatchWide enough b3 get (by rw [getValue]; unfold B; omega) ?_ ?_
    · refine fun _ => ⟨read, ?_⟩
      simp only [comp, fst, snd, Nat.unpair_pair]
      exact grow (wrap hd) (by decide)
    · refine fun _ => ⟨diff, ?_⟩
      simp only [comp, fst, snd, Nat.unpair_pair]
      exact grow (wrap hd) (by decide)

private theorem make_stage (d q r b c : Nat) (hd : d ≤ 6) (hb : b < 2) (hc : c < 2) :
    Hit budget (stage d) (Nat.pair (Nat.pair b c) (Nat.pair (word d q) (word d r))) := by
  let x := Nat.pair (Nat.pair b c) (Nat.pair (word d q) (word d r))
  have first : B 256 (Nat.pair b c) := bound (p:=128) (by unfold B; omega) (by unfold B; omega)
  have other : B 256 (Nat.pair (word d q) (word d r)) := bound (wrap hd) (wrap hd)
  have full : x < budget := grow (bound first other) (by decide : 512 ≤ 4095)
  have l := (Nat.unpair_left_le x).trans_lt full
  have r' := (Nat.unpair_right_le x).trans_lt full
  have getQ := chain (s full) (f r')
  have getR := chain (s full) (s r')
  have hi := chain (f full) (f l)
  have lo := chain (f full) (s l)
  have firstTrial : Hit budget (comp (shiftIn d) (pair (lit 0) (comp fst snd))) x := by
    apply chain (both (constHit full (by decide +kernel)) getQ)
    simp only [pair, comp, lit, fst, snd, x, Nat.unpair_pair]
    exact shift_at d 0 q hd (by decide)
  have trialHit : Hit budget (trial d) x := by
    apply chain (both (constHit full (by decide +kernel)) firstTrial)
    simp only [pair, comp, lit, fst, snd, x, Nat.unpair_pair, shift_value _ _ _ (by decide : 0 < 2)]
    exact shift_at d 1 _ hd le_rfl
  have firstExt : Hit budget (comp (shiftIn d) (pair (comp fst fst) (comp snd snd))) x := by
    apply chain (both hi getR)
    simp only [pair, comp, fst, snd, x, Nat.unpair_pair]
    exact shift_at d b r hd (by omega)
  have extHit : Hit budget (extended d) x := by
    apply chain (both lo firstExt)
    simp only [pair, comp, fst, snd, x, Nat.unpair_pair, shift_value _ _ _ hb]
    exact shift_at d c _ hd (by omega)
  refine both getQ (both extHit ?_)
  apply chain (both extHit trialHit)
  simp only [pair, extended, trial, comp, lit, fst, snd, x, Nat.unpair_pair,
    shift_value _ _ _ hb, shift_value _ _ _ hc, shift_value _ _ _ (by decide : 0 < 2),
    shift_value _ _ _ (by decide : 1 < 2)]
  exact subtract_at d _ _ hd

theorem next_at (d q r b c : Nat) (hd : d ≤ 6) (hb : b < 2) (hc : c < 2) :
    Hit budget (next d) (Nat.pair (Nat.pair b c) (Nat.pair (word d q) (word d r))) := by
  apply chain (make_stage _ _ _ _ _ hd hb hc)
  let a := 2*(2*r+b)+c
  let z := 2*(2*q+0)+1
  have ra := Nat.mod_lt a (positive d)
  have rz := Nat.mod_lt z (positive d)
  simp only [stage, pair, extended, trial, comp, lit, fst, snd, Nat.unpair_pair,
    shift_value _ _ _ hb, shift_value _ _ _ hc, shift_value _ _ _ (by decide : 0 < 2),
    shift_value _ _ _ (by decide : 1 < 2)]
  change Hit budget (select d) (Nat.pair (word d q) (Nat.pair (word d a)
    (Scalar.value (subtract d) (Nat.pair (word d a) (word d z)))))
  rw [← trim d a, ← trim d z, subtract_value _ _ _ ra rz]
  exact step_select _ _ _ _ _ hd (by split <;> decide)


end Roadmap45.ContextBuild

namespace Roadmap45.ContextBuild

open D5.S0.Rewriting
open P4Radix
open P4Radix.LoadCheck (B Hit f s chain both constHit bound grow idHit)
open P4Radix.ImportWord (word bit limit positive trim)
open P4WideDigits (subtract subtract_value shiftIn shift_value readAt read_at)
open private Scalar Scalar.value fst snd lit arg comp pair dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private trial extended stage select next scan from RootWord
open private wideBits wideDigit from PositiveFrontCapacity

local notation "budget" => (2^4095 : Nat)

private theorem read_at_budget (d i : Nat) (g : Nat → Nat) (valid : ∀ j, g j ≤ 1)
    (hd : d ≤ 6) (hi : i < 2^d) :
    Hit budget (readAt d i) (Digits.block d g) := by
  induction d generalizing i g with
  | zero => exact idHit (grow (wideDigit _ (by omega) _ valid) (by decide : 128 ≤ 4095))
  | succ d ih =>
    have x : Digits.block (d+1) g < budget :=
      grow (wideDigit _ (by omega) _ valid) (by decide : 128 ≤ 4095)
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
    exact s (grow small (by decide : 512 ≤ 4095))
  | succ k ih =>
    let x := Nat.pair (word d n) (Nat.pair (word d q) (word d r))
    have small : B 512 x := bound (grow (wideBits d (by omega) _) (by decide))
        (bound (wideBits d (by omega) _) (wideBits d (by omega) _))
    have full : x < budget := grow small (by decide : 512 ≤ 4095)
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
  have full : word (d+1) n < budget := grow (wideBits _ (by omega) _) (by decide : 128 ≤ 4095)
  apply chain (both (idHit full) (constHit full (by decide +kernel)))
  simp only [pair, arg, id_eq, lit]
  have zero : Nat.pair (word (d+1) 0) (word (d+1) 0) = 0 := by rw [ImportWord.zero]; rfl
  rw [← zero]
  exact scan_at _ _ _ _ _ hd (by rw [pow_succ]; omega)


end Roadmap45.ContextBuild

namespace Roadmap45.ContextBuild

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

local notation "budget" => (2^4095 : Nat)

private theorem orient_at (d q r : Nat) (hd : d ≤ 6) (hq : q < limit d) (hr : r < limit d) :
    Hit budget (orient d) (Nat.pair (word d q) (word d r)) := by
  let x := Nat.pair (word d q) (word d r)
  let delta := comp (subtract d) (pair snd fst)
  have small : B 256 x := bound (wideBits _ (by omega) _) (wideBits _ (by omega) _)
  have full : x < budget := grow small (by decide : 256 ≤ 4095)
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
      (by decide : 256 ≤ 4095)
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
    (by decide : 256 ≤ 4095)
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
  | zero => exact idHit (grow (wideBits _ (by decide) _) (by decide : 128 ≤ 4095))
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


end Roadmap45.ContextBuild

#print axioms Roadmap45.ContextBuild.assemble_at
