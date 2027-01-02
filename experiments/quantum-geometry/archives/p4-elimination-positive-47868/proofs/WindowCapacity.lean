import LoadedReplay
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.P4Radix
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open Roadmap45.RandomAccessTape (Window IndexedAdvances)
open private read_place from WindowLoad

def Alphabet (w : Window) := ∀ i, (w.read i).val < 4

theorem alphabet_move (w : Window) (a : Alphabet w) (s : Fin 4) (d : Direction)
    (room : w.Room d) : Alphabet (w.move s d) := by
  have head : w.pos < w.cells.size := by cases d <;> simp [Window.Room] at room <;> omega
  intro i
  rw [Window.read_move _ _ _ _ head]
  split
  · exact s.isLt
  · exact a i

theorem alphabet_start (bs : List Bool) : Alphabet (initialWindow bs) := by
  intro i
  change ((Window.place (checkingTarget.initial bs).tape 256 128).read i).val < 4
  by_cases inside : i < 256
  · rw [read_place _ _ _ _ inside]
    have valid := (D5.S0.Computability.WordNetwork.initial_valid checkingTarget.program bs).1
    have tape : (checkingTarget.initial bs).tape.Valid := valid.2
    split
    · cases h : (checkingTarget.initial bs).tape.left[128-(i+1)]? with
      | none => decide
      | some s => exact tape.1 _ (List.mem_of_getElem? h)
    · cases h : (checkingTarget.initial bs).tape.right[i-128]? with
      | none => decide
      | some s => exact tape.2 _ (List.mem_of_getElem? h)
  · simp [Window.read, Window.place, inside]

theorem alphabet_trace {p : Program 4008} {n : Nat} {q q' : Word} {w w' : Window}
    (trace : IndexedAdvances p n q w q' w') (valid : Alphabet w) : Alphabet w' := by
  induction trace with
  | zero => exact valid
  | @more _ _ _ _ _ _ _ first _ ih =>
    obtain ⟨hq,hs,s,d,next,rowEq,room⟩ := RandomAccessTape.next_ready first
    simp only [RandomAccessTape.tick, dite_eq_left hq, dite_eq_left hs, rowEq, ite_eq_left room] at first
    cases first
    exact ih (alphabet_move _ valid s d room)

private theorem pair_bound {a b m : Nat} (ha : a < m) (hb : b < m) :
    Nat.pair a b < m^2 :=
  (Nat.pair_lt_max_add_one_sq a b).trans_le
    (Nat.pow_le_pow_left (Nat.succ_le_of_lt (max_lt ha hb)) 2)

private theorem block_four (d : Nat) (f : Nat → Nat) (h : ∀ i, f i < 4) :
    Digits.block d f < 2^(2*2^d) := by
  induction d generalizing f with
  | zero => exact h 0
  | succ d ih =>
    rw [Digits.block, Nat.pow_succ 2 d, ← Nat.mul_assoc, pow_mul]
    exact pair_bound (ih f h) (ih _ (fun i => h _))

theorem frame_bound (w : Window) (inv : w.Invariant) (size : w.cells.size = 256)
    (valid : Alphabet w) (t q : Nat) (tt : t < 8) (qq : q < 4096) :
    frame t q w < 2^1024 := by
  have fit := inv.1
  unfold Window.Fits at fit
  have pos : w.pos < 2^12 := by omega
  have left : w.leftLen < 2^12 := by omega
  have right : w.rightLen < 2^12 := by omega
  have lt : Nat.pair w.leftLen w.rightLen < 2^24 := pair_bound left right
  have lp : location w < 2^48 := pair_bound (pos.trans_le (by decide)) lt
  have st : Nat.pair t q < 2^24 := pair_bound (tt.trans_le (by decide)) qq
  have head : Nat.pair (Nat.pair t q) (location w) < 2^96 := pair_bound (st.trans_le (by decide)) lp
  have payload : data w < 2^512 := block_four 8 _ valid
  exact pair_bound (head.trans_le (by decide +kernel)) payload

theorem prefix_bound {bs : List Bool} {n : Nat} {q : Word} {w : Window}
    (length : bs.length ≤ 64)
    (trace : IndexedAdvances checkingTarget.program n (checkingTarget.initial bs).state
      (initialWindow bs) q w) :
    frame 0 q.val w < 2^1024 := by
  obtain ⟨inv,size⟩ := initial_valid bs length
  obtain ⟨_,inv',size'⟩ := advance_exact trace inv size
  exact frame_bound w inv' size' (alphabet_trace trace (alphabet_start bs)) _ _ (by decide) q.isLt

theorem body_bound (initial current counter : Nat)
    (start : initial < 2^1024) (now : current < 2^1024) (steps : counter ≤ 133425) :
    Nat.pair initial (Nat.pair counter current) < 2^4096 - 133425 := by
  have initSmall : initial < 2^2048-1 := start.trans_le (by decide +kernel)
  have smaller : counter < 2^1024-1 := steps.trans_lt (by decide +kernel)
  have inner : Nat.pair counter current < (2^1024-1)^2 + (2^1024-1) := by
    have curr : current ≤ 2^1024-1 := by omega
    have count : counter ≤ 2^1024-1 := smaller.le
    unfold Nat.pair
    split
    · rw [pow_two]
      exact Nat.add_lt_add_of_le_of_lt (Nat.mul_le_mul curr curr) smaller
    · rename_i h
      have big : counter * counter + counter ≤ (2^1024-1)^2 := by
        rw [pow_two]
        have next : counter + 1 ≤ 2^1024-1 := smaller
        simpa [Nat.mul_add] using Nat.mul_le_mul count next
      have last : current < 2^1024-1 := lt_of_le_of_lt (Nat.le_of_not_gt h) smaller
      exact Nat.add_lt_add_of_le_of_lt big last
  have innerSmall : Nat.pair counter current < 2^2048-1 := inner.trans_le (by decide +kernel)
  have strict : max initial (Nat.pair counter current) + 1 ≤ 2^2048-1 := by omega
  exact (Nat.pair_lt_max_add_one_sq _ _).trans_le
    ((Nat.pow_le_pow_left strict 2).trans (by decide +kernel))

theorem all_bodies {bs : List Bool} {n : Nat} {q : Word} {w : Window}
    (length : bs.length ≤ 64) (fuel : n ≤ 133425)
    (trace : IndexedAdvances checkingTarget.program n (checkingTarget.initial bs).state
      (initialWindow bs) q w) :
    ∀ k ≤ n, ∃ mid : Word, ∃ middle : Window,
      IndexedAdvances checkingTarget.program k (checkingTarget.initial bs).state
        (initialWindow bs) mid middle ∧
      Nat.pair (frame 0 (checkingTarget.initial bs).state.val (initialWindow bs))
        (Nat.pair k (frame 0 mid.val middle)) < 2^4096 - 133425 := by
  intro k hk
  obtain ⟨mid,middle,before,_⟩ := trace.split_at hk
  have start := prefix_bound length (IndexedAdvances.zero (p := checkingTarget.program)
    (checkingTarget.initial bs).state (initialWindow bs))
  exact ⟨mid,middle,before,body_bound _ _ _ start (prefix_bound length before) (hk.trans fuel)⟩

#print axioms prefix_bound
#print axioms body_bound
#print axioms all_bodies
end Roadmap45.IndexedWindow
