import BoundedBranch
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.Bounded

open D5.S0.Rewriting.P4Radix
open D5.S0.Rewriting.P4Radix.LoadCheck
open Roadmap45.IndexedTapeBlock (readDigit writeDigit changedDigit)
open private Scalar Scalar.code Scalar.value fst snd lit inc comp pair choose guarded dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private constant constant_value from SharedROM
open private leftOf readAt writeAt coordinate read_at_correct write_at_correct from IndexedTapeBlock
open private block_four from WindowCapacity

theorem dataWidth (d : Nat) (hd : d ≤ 8) (f : Nat → Nat) (valid : ∀ i, f i < 4) :
    B 512 (Digits.block d f) :=
  grow (p:=2*2^d) (block_four d f valid)
    (Nat.mul_le_mul_left 2 (Nat.pow_le_pow_right (by decide) hd))

theorem cutoff {k x : Nat} (h : enough k) (hx : B 1024 x)
    (s : Scalar) (hs : Hit k s x) (offset : Nat) (small : Scalar.value s x < 2^24)
    (lim : offset < 2^24) :
    Hit k (leftOf s offset) x ∧
    Scalar.value (leftOf s offset) x = if Scalar.value s x < offset then 1 else 0 := by
  refine ⟨chain (both hs (fixed h hx lim)) ?_, ?_⟩
  · simp only [pair, constant_value]
    exact lessHit h small lim
  · simp only [leftOf, comp, pair, constant_value, lessFlag_value]

theorem readHit {k : Nat} (h : enough k) (d base i : Nat) (limit : base+2^d ≤ 256)
    (start : base ≤ i) (inside : i < base+2^d)
    (f : Nat → Nat) (valid : ∀ j, f j < 4) :
    Hit k (readAt d base) (Nat.pair i (Digits.block d f)) := by
  induction d generalizing base f with
  | zero =>
    have inB : B 1024 (Nat.pair i (Digits.block 0 f)) :=
      bound (p:=512) (by unfold B; omega) (dataWidth 0 (by decide) f valid)
    exact s (big h inB)
  | succ d ih =>
    let mid := base+2^d
    have double : 2^(d+1) = 2^d + 2^d := by rw [Nat.pow_succ, Nat.mul_two]
    rw [double] at limit inside
    have width : d+1 ≤ 8 := by
      by_contra bad
      have larger := Nat.pow_le_pow_right (by decide : 0 < 2) (show 9 ≤ d+1 by omega)
      rw [double] at larger
      omega
    let x := Nat.pair i (Digits.block (d+1) f)
    have inB : B 1024 x := bound (p:=512) (by unfold B; omega) (dataWidth _ width _ valid)
    have full := big h inB
    have test : Hit k (leftOf fst mid) x ∧
        Scalar.value (leftOf fst mid) x = if i < mid then 1 else 0 := by
      simpa only [x, fst, Nat.unpair_pair] using
        (cutoff h inB fst (D5.S0.Rewriting.P4Radix.LoadCheck.f full) mid
          (by simp only [x, fst, Nat.unpair_pair]; omega) (by unfold mid; omega))
    rw [readAt]
    apply dispatchWide h inB test.1 (by rw [test.2]; unfold B; split <;> decide)
    · intro zero
      rw [test.2] at zero
      have side : mid ≤ i := by split at zero <;> omega
      have splitRight := both (D5.S0.Rewriting.P4Radix.LoadCheck.f full)
        (chain (s full) (s ((Nat.unpair_right_le _).trans_lt full)))
      have splitVal : Scalar.value (pair fst (comp snd snd)) x =
          Nat.pair i (Digits.block d (fun j => f (2^d+j))) := by
        simp only [x, pair, comp, fst, snd, Digits.block, Nat.unpair_pair]
      have range : i < mid+2^d := by unfold mid; omega
      refine ⟨chain splitRight ?_, ?_⟩
      · rw [splitVal]
        exact ih mid (by unfold mid; omega) side range _ (fun _ => valid _)
      · change B 512 (Scalar.value (readAt d mid) (Scalar.value (pair fst (comp snd snd)) x))
        rw [splitVal, read_at_correct d mid _ i side range]
        exact (valid _).trans_le (by decide : 4 ≤ 2^512)
    · intro nonzero
      rw [test.2] at nonzero
      have side : i < mid := by split at nonzero <;> omega
      have splitLeft := both (D5.S0.Rewriting.P4Radix.LoadCheck.f full)
        (chain (s full) (D5.S0.Rewriting.P4Radix.LoadCheck.f ((Nat.unpair_right_le _).trans_lt full)))
      have splitVal : Scalar.value (pair fst (comp fst snd)) x = Nat.pair i (Digits.block d f) := by
        simp only [x, pair, comp, fst, snd, Digits.block, Nat.unpair_pair]
      refine ⟨chain splitLeft ?_, ?_⟩
      · rw [splitVal]
        exact ih base (by omega) start side f valid
      · change B 512 (Scalar.value (readAt d base) (Scalar.value (pair fst (comp fst snd)) x))
        rw [splitVal, read_at_correct d base _ i start side]
        exact (valid _).trans_le (by decide : 4 ≤ 2^512)

theorem read256 {k : Nat} (h : enough k) (w : RandomAccessTape.Window) (valid : Alphabet w)
    (i : Nat) (hi : i < 256) :
    (Scalar.code (readDigit 8)).evaln k (Nat.pair i (data w)) = some (w.read i).val := by
  have solution := readHit h 8 0 i (by decide) (Nat.zero_le _) hi _ valid
  rw [Hit, read_at_correct 8 0 _ i (Nat.zero_le _) hi, Nat.sub_zero] at solution
  exact solution

theorem writeHit {k : Nat} (h : enough k) (d base i word : Nat) (limit : base+2^d ≤ 256)
    (start : base ≤ i) (inside : i < base+2^d) (symbol : word < 4)
    (f : Nat → Nat) (valid : ∀ j, f j < 4) :
    Hit k (writeAt d base) (Nat.pair (Nat.pair i word) (Digits.block d f)) := by
  induction d generalizing base f with
  | zero =>
    have key : B 512 (Nat.pair i word) := bound (p:=256) (by unfold B; omega) (by unfold B; omega)
    have inB : B 1024 (Nat.pair (Nat.pair i word) (Digits.block 0 f)) :=
      bound key (dataWidth 0 (by decide) f valid)
    have full := big h inB
    exact chain (D5.S0.Rewriting.P4Radix.LoadCheck.f full) (s ((Nat.unpair_left_le _).trans_lt full))
  | succ d ih =>
    let mid := base+2^d
    have double : 2^(d+1) = 2^d + 2^d := by rw [Nat.pow_succ, Nat.mul_two]
    rw [double] at limit inside
    have width : d+1 ≤ 8 := by
      by_contra bad
      have larger := Nat.pow_le_pow_right (by decide : 0 < 2) (show 9 ≤ d+1 by omega)
      rw [double] at larger
      omega
    let x := Nat.pair (Nat.pair i word) (Digits.block (d+1) f)
    have key : B 512 (Nat.pair i word) := bound (p:=256) (by unfold B; omega) (by unfold B; omega)
    have inB : B 1024 x := bound key (dataWidth _ width _ valid)
    have full := big h inB
    have first := D5.S0.Rewriting.P4Radix.LoadCheck.f full
    have coord : Hit k coordinate x := chain first (D5.S0.Rewriting.P4Radix.LoadCheck.f ((Nat.unpair_left_le _).trans_lt full))
    have test : Hit k (leftOf coordinate mid) x ∧
        Scalar.value (leftOf coordinate mid) x = if i < mid then 1 else 0 := by
      simpa only [x, coordinate, comp, fst, Nat.unpair_pair] using
        (cutoff h inB coordinate coord mid
          (by simp only [x, coordinate, comp, fst, Nat.unpair_pair]; omega) (by unfold mid; omega))
    have left := chain (s full) (D5.S0.Rewriting.P4Radix.LoadCheck.f ((Nat.unpair_right_le _).trans_lt full))
    have right := chain (s full) (s ((Nat.unpair_right_le _).trans_lt full))
    have leftVal : Scalar.value (comp fst snd) x = Digits.block d f := by
      simp only [x, comp, fst, snd, Digits.block, Nat.unpair_pair]
    have rightVal : Scalar.value (comp snd snd) x = Digits.block d (fun j => f (2^d+j)) := by
      simp only [x, comp, fst, snd, Digits.block, Nat.unpair_pair]
    have sides : d ≤ 7 := by omega
    have shifted (g : Nat → Nat) (small : ∀ j, g j < 4) (p : Nat) :
        B 256 (Digits.block d (changedDigit g p word)) :=
      grow (p:=2*2^d) (block_four d _ (fun j => by unfold changedDigit; split; exact symbol; exact small _))
        (Nat.mul_le_mul_left 2 (Nat.pow_le_pow_right (by decide) sides))
    have block (g : Nat → Nat) (small : ∀ j, g j < 4) : B 256 (Digits.block d g) :=
      grow (p:=2*2^d) (block_four d g small)
        (Nat.mul_le_mul_left 2 (Nat.pow_le_pow_right (by decide) sides))
    rw [writeAt]
    apply dispatchWide h inB test.1 (by rw [test.2]; unfold B; split <;> decide)
    · intro zero
      rw [test.2] at zero
      have side : mid ≤ i := by split at zero <;> omega
      have range : i < mid+2^d := by unfold mid; omega
      have splitVal : Scalar.value (pair fst (comp snd snd)) x =
          Nat.pair (Nat.pair i word) (Digits.block d (fun j => f (2^d+j))) := by
        simp only [x, pair, comp, fst, snd, Digits.block, Nat.unpair_pair]
      refine ⟨both left (chain (both first right) ?_), ?_⟩
      · rw [splitVal]
        exact ih mid (by unfold mid; omega) side range _ (fun _ => valid _)
      · change B 512 (Nat.pair (Scalar.value (comp fst snd) x)
          (Scalar.value (writeAt d mid) (Scalar.value (pair fst (comp snd snd)) x)))
        rw [leftVal, splitVal, write_at_correct d mid _ i word side range]
        exact bound (block f valid) (shifted _ (fun _ => valid _) _)
    · intro nonzero
      rw [test.2] at nonzero
      have side : i < mid := by split at nonzero <;> omega
      have splitVal : Scalar.value (pair fst (comp fst snd)) x =
          Nat.pair (Nat.pair i word) (Digits.block d f) := by
        simp only [x, pair, comp, fst, snd, Digits.block, Nat.unpair_pair]
      refine ⟨both (chain (both first left) ?_) right, ?_⟩
      · rw [splitVal]
        exact ih base (by omega) start side f valid
      · change B 512 (Nat.pair (Scalar.value (writeAt d base) (Scalar.value (pair fst (comp fst snd)) x))
          (Scalar.value (comp snd snd) x))
        rw [rightVal, splitVal, write_at_correct d base _ i word start side]
        exact bound (shifted f valid _) (block _ (fun _ => valid _))

theorem write256 {k : Nat} (h : enough k) (w : RandomAccessTape.Window) (valid : Alphabet w)
    (s : Fin 4) (d : D5.S0.Computability.WordNetwork.Direction)
    (size : w.cells.size = 256) (head : w.pos < w.cells.size) :
    (Scalar.code (writeDigit 8)).evaln k (Nat.pair (Nat.pair w.pos s.val) (data w)) =
      some (data (w.move s d)) := by
  have solution := writeHit h 8 0 w.pos s.val (by decide) (Nat.zero_le _) (by omega) s.isLt _ valid
  rw [Hit] at solution
  rw [← write_exact w s d head size]
  exact solution

#print axioms read256
#print axioms write256
end Roadmap45.IndexedWindow.Bounded
