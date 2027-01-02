import Digits

set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace D5.S0.Rewriting.P4Radix.Digits
open D5.S0.Computability.WordNetwork (Word)
open P4CompactReplay (content side)
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg inc lit comp pair
  pred from D5.S0.Rewriting.TypedSKRunCode
open private radix from CompactTape

/-- The leaves are precisely the base-4096 digits of the original content. -/
theorem digit_content (ws : List Word) (i : Nat) :
    digit ws i = content ws / 4096^i % 4096 := by
  induction ws generalizing i with
  | nil => simp [digit, content]
  | cons w ws ih =>
    have h := w.isLt
    cases i with
    | zero => simp only [digit, List.getElem?_cons_zero, Option.getD_some, content, radix, pow_zero,
        Nat.div_one]; omega
    | succ i =>
      rw [pow_succ', ← Nat.div_div_eq_div_mul]
      simp only [digit, List.getElem?_cons_succ, content, radix]
      rw [show (w.val + 4096*content ws)/4096 = content ws by omega]
      exact ih i

theorem packed_content (d : Nat) (ws : List Word) :
    pack d ws = Nat.pair (side ws).unpair.1
      (block d (fun i => (side ws).unpair.2 / 4096^i % 4096)) := by
  simp only [side, Nat.unpair_pair, pack]
  rw [show digit ws = (fun i => content ws / 4096^i % 4096) from funext (digit_content ws)]

private theorem small (d : Nat) (f : Nat → Nat) (h : ∀ i, f i < 4) :
    block d f < 4 ^ (2^d) := by
  induction d generalizing f with
  | zero => simpa [block] using h 0
  | succ d ih =>
    rw [block, Nat.pow_succ 2, pow_mul]
    apply (Nat.pair_lt_max_add_one_sq _ _).trans_le
    exact Nat.pow_le_pow_left
      (Nat.succ_le_of_lt (max_lt (ih f h) (ih _ (fun i => h _)))) 2

theorem packed_small (ws : List Word) (h : ws.length ≤ 128) (good : ∀ w ∈ ws, w.val < 4) :
    pack 7 ws < 2^512 := by
  have digits : ∀ i, digit ws i < 4 := by
    intro i
    by_cases hi : i < ws.length
    · simp only [digit, List.getElem?_eq_getElem hi, Option.getD_some]
      exact good _ (List.getElem_mem hi)
    · simp [digit, List.getElem?_eq_none (Nat.le_of_not_gt hi)]
  have lt : ws.length < 4^(2^7) := h.trans_lt (by decide)
  apply (Nat.pair_lt_max_add_one_sq _ _).trans_le
  exact (Nat.pow_le_pow_left (Nat.succ_le_of_lt (max_lt lt (small 7 _ digits))) 2).trans
    (by rw [← pow_mul, show 4 = 2^2 by rfl, ← pow_mul]; exact le_rfl)

theorem input_small (w : Word) (ws : List Word) (h : ws.length ≤ 128)
    (good : ∀ a ∈ ws, a.val < 4) : Nat.pair w.val (pack 7 ws) < 2^1024 := by
  have lt : w.val < 2^512 :=
    w.isLt.trans (Nat.pow_lt_pow_right (by decide : 1 < 2) (by decide : 12 < 512))
  apply (Nat.pair_lt_max_add_one_sq _ _).trans_le
  exact (Nat.pow_le_pow_left (Nat.succ_le_of_lt (max_lt lt (packed_small ws h good))) 2).trans
    (by rw [← pow_mul])

/-- Shift in the other direction, supplying a blank at the high end.
The high half's first digit enters the low half. -/
private def pull : Nat → Scalar
  | 0 => comp (pair snd fst) arg
  | d+1 =>
    let hi := comp (pull d) (pair (comp snd fst) snd)
    let lo := comp (pull d) (pair snd (comp snd fst))
    let join := pair (pair (comp fst snd) (comp fst fst)) (comp snd snd)
    comp join (comp (pair fst lo) (pair hi (comp fst fst)))

private theorem drop_value (d : Nat) (f : Nat → Nat) (z : Nat) (h : f (2^d) = z) :
    Scalar.value (pull d) (Nat.pair (block d f) z) =
      Nat.pair (block d (fun i => f (i+1))) (f 0) := by
  induction d generalizing f z with
  | zero => simp [pull, comp, pair, arg, fst, snd, block, ← h]
  | succ d ih =>
    simp only [pull, block, comp, pair, fst, snd, Nat.unpair_pair]
    rw [ih (fun i => f (2^d+i)) z (by rw [← h, Nat.pow_succ]; congr 1; omega)]
    simp only [Nat.unpair_pair, Nat.add_zero]
    rw [ih f _ rfl]
    simp only [Nat.unpair_pair, Nat.add_assoc]

def popTail (d : Nat) : Code := Scalar.code
  (pair (comp pred fst) (comp fst (comp (pull d) (pair snd (lit 0)))))

theorem tail_exact (d : Nat) (ws : List Word) (h : ws.length ≤ 2^d) :
    (popTail d).eval (pack d ws) = Part.some (pack d ws.tail) := by
  have last : digit ws (2^d) = 0 := by simp [digit, List.getElem?_eq_none h]
  have shift : (fun i => digit ws (i+1)) = digit ws.tail := by
    funext i
    cases ws <;> rfl
  rw [popTail, Scalar.correct]
  simp only [pack, pair, comp, pred, fst, snd, lit, Nat.unpair_pair, drop_value _ _ _ last,
    shift, List.length_tail]

#print axioms packed_content
#print axioms input_small
#print axioms tail_exact
end D5.S0.Rewriting.P4Radix.Digits
