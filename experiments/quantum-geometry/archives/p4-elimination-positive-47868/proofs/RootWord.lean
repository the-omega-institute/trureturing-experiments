import WideDigits

set_option autoImplicit false
namespace D5.S0.Rewriting.P4RootWord

open Nat.Partrec (Code)
open P4Radix
open P4Radix.ImportWord (word bit limit positive limit_succ split_word zero)
open P4WideDigits (subtract subtract_value shiftIn shift_value readAt read_at)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair
  dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode

-- Argument: ((high bit,low bit),(root,remainder)).
private def trial (d : Nat) : Scalar :=
  comp (shiftIn d) (pair (lit 1) (comp (shiftIn d) (pair (lit 0) (comp fst snd))))
private def extended (d : Nat) : Scalar :=
  comp (shiftIn d) (pair (comp snd fst)
    (comp (shiftIn d) (pair (comp fst fst) (comp snd snd))))
private def stage (d : Nat) : Scalar :=
  pair (comp fst snd)
    (pair (extended d) (comp (subtract d) (pair (extended d) (trial d))))
private def select (d : Nat) : Scalar :=
  let ok := comp snd (comp snd snd)
  pair (comp (shiftIn d) (pair ok fst))
    (dispatch ok (comp fst snd) (comp fst (comp snd snd)))
private def next (d : Nat) : Scalar := comp (select d) (stage d)

private def rootAfter (q r b c : Nat) : Nat := 2*q + if 4*q+1 ≤ 4*r+2*b+c then 1 else 0
private def restAfter (q r b c : Nat) : Nat :=
  if 4*q+1 ≤ 4*r+2*b+c then (4*r+2*b+c)-(4*q+1) else 4*r+2*b+c

private theorem next_exact (d q r b c : Nat) (bh : b < 2) (ch : c < 2)
    (fitTrial : 4*q+1 < limit d) (fitRest : 4*r+2*b+c < limit d) :
    Scalar.value (next d)
      (Nat.pair (Nat.pair b c) (Nat.pair (word d q) (word d r))) =
      Nat.pair (word d (rootAfter q r b c)) (word d (restAfter q r b c)) := by
  have t : 2*(2*q+0)+1 = 4*q+1 := by omega
  have s : 2*(2*r+b)+c = 4*r+2*b+c := by omega
  simp only [next, select, stage, trial, extended, comp, pair, fst, snd, lit, Nat.unpair_pair,
    shift_value _ _ _ (by decide : 0 < 2), shift_value _ _ _ (by decide : 1 < 2),
    shift_value _ _ _ bh, shift_value _ _ _ ch, t, s,
    subtract_value _ _ _ fitRest fitTrial, rootAfter, restAfter]
  by_cases h : 4*q+1 ≤ 4*r+2*b+c
  · simp [h, dispatch_value, shift_value]
  · simp [h, dispatch_value, shift_value]

private theorem maintains (q r b c : Nat) (hr : r ≤ 2*q) (bh : b < 2) (ch : c < 2) :
    (rootAfter q r b c)^2 + restAfter q r b c = 4*(q^2+r)+2*b+c ∧
      restAfter q r b c ≤ 2*rootAfter q r b c := by
  unfold rootAfter restAfter
  by_cases h : 4*q+1 ≤ 4*r+2*b+c
  · simp only [h, ite_true]
    have diff : (4*r+2*b+c)-(4*q+1) + (4*q+1) = 4*r+2*b+c := Nat.sub_add_cancel h
    constructor
    · nlinarith [diff]
    · omega
  · simp only [h, ite_false]
    constructor
    · ring
    · omega

private def scan (d : Nat) : Nat → Scalar
  | 0 => snd
  | k+1 =>
    let packet := pair (comp (readAt d (2*k+1)) fst) (comp (readAt d (2*k)) fst)
    comp (scan d k) (pair fst (comp (next d) (pair packet snd)))

private theorem bits_div4 (n k : Nat) :
    n / 4^k = 4*(n/4^(k+1))+2*bit n (2*k+1)+bit n (2*k) := by
  have pow : (2 : Nat)^(2*k) = 4^k := by rw [pow_mul]; rfl
  have hi : n / (2 ^ (2*k+1)) = n / 4^k / 2 := by rw [pow_succ, pow, ← Nat.div_div_eq_div_mul]
  have top : n / 4^(k+1) = n / 4^k / 2 / 2 := by
    simp only [pow_succ, Nat.div_div_eq_div_mul, Nat.mul_assoc]
  rw [bit, bit, hi, pow, top]
  omega

private theorem limit_mod_four (d : Nat) : limit (d+1) % 4 = 0 := by
  unfold limit
  rw [pow_succ (2 : Nat) d, Nat.mul_comm _ 2, pow_mul]
  change (4 : Nat) ^ (2^d) % 4 = 0
  rw [← Nat.sub_add_cancel (show 1 ≤ 2^d by exact Nat.one_le_pow d 2 (by decide)), pow_succ]
  exact Nat.mul_mod_left _ _

private theorem scan_exact (d k n q r : Nat) (steps : k ≤ 2^d)
    (input : n < limit (d+1)) (hr : r ≤ 2*q) (start : q^2+r = n/4^k) :
    ∃ finalRoot finalRest,
      Scalar.value (scan (d+1) k)
        (Nat.pair (word (d+1) n) (Nat.pair (word (d+1) q) (word (d+1) r))) =
        Nat.pair (word (d+1) finalRoot) (word (d+1) finalRest) ∧
      finalRoot^2 + finalRest = n ∧ finalRest ≤ 2*finalRoot := by
  induction k generalizing q r with
  | zero =>
    exact ⟨q,r, by simp [scan, snd], by simpa using start, hr⟩
  | succ k ih =>
    let b := bit n (2*k+1)
    let c := bit n (2*k)
    have bh : b < 2 := Nat.mod_lt _ (by decide)
    have ch : c < 2 := Nat.mod_lt _ (by decide)
    have li : 2*k+1 < 2^(d+1) := by rw [pow_succ]; omega
    have lj : 2*k < 2^(d+1) := by omega
    have align : n / 4^k = 4*(q^2+r)+2*b+c := by
      rw [bits_div4, ← start]
    have below := (Nat.div_le_self n (4^k)).trans_lt input
    rw [align] at below
    have trialFit : 4*q+1 < limit (d+1) := by
      have le : q ≤ q^2 := by
        cases q <;> simp [pow_two, Nat.succ_mul]
      have even := limit_mod_four d
      omega
    have restFit : 4*r+2*b+c < limit (d+1) := by omega
    simp only [scan, comp, pair, fst, snd, Nat.unpair_pair, word, read_at _ _ _ li, read_at _ _ _ lj]
    change ∃ p s, Scalar.value (scan (d+1) k)
      (Nat.pair (word (d+1) n)
        (Scalar.value (next (d+1)) (Nat.pair (Nat.pair b c) (Nat.pair (word (d+1) q) (word (d+1) r))))) = _ ∧ _ ∧ _
    rw [next_exact _ _ _ _ _ bh ch trialFit restFit]
    have pass := maintains q r b c hr bh ch
    exact ih _ _ (by omega) pass.2 (pass.1.trans align.symm)

def squareShell (d : Nat) : Scalar :=
  comp (scan (d+1) (2^d)) (pair arg (lit 0))

theorem square_shell (d n : Nat) (input : n < limit (d+1)) :
    ∃ q r, Scalar.value (squareShell d) (word (d+1) n) =
      Nat.pair (word (d+1) q) (word (d+1) r) ∧ q^2+r=n ∧ r≤2*q := by
  have boundEq : (4 : Nat)^(2^d) = limit (d+1) := by
    unfold limit
    rw [pow_succ (2 : Nat) d, Nat.mul_comm (2^d) 2, pow_mul]
    rfl
  simpa only [squareShell, comp, pair, arg, id_eq, lit, zero, show Nat.pair 0 0 = 0 by rfl] using
    scan_exact d (2^d) n 0 0 (Nat.le_refl _) input (by decide)
      (by simp [boundEq, Nat.div_eq_of_lt input])

#print axioms square_shell
end D5.S0.Rewriting.P4RootWord
