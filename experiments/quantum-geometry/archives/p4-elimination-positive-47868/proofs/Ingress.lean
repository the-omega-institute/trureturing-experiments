import Run02
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.Six
open D5.S0.Computability.WordNetwork
open Nat.Partrec (Code)
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode packInput)
open Lax51Proofs.RamToTM (bitsValue)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  repeatStep pair_eval comp_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open private head tail push head_value tail_value push_value from Six03
open private inputWords from CompactLoad

/-- Read low bits into a digit window, then turn the window over.
Only the original bit payload is passed to the donor half operation. -/
private def peel (d : Nat) : Scalar :=
  let split := comp P4PairHalf.halve fst
  pair (comp fst split) (comp (push d) (pair (comp inc (comp snd split)) snd))

private theorem peel_step (d : Nat) (b : Bool) (bs : Bits) (acc : List Word) :
    Scalar.value (peel d) (Nat.pair (bitsValue (b::bs)) (Digits.pack d acc)) =
      Nat.pair (bitsValue bs) (Digits.pack d ((if b then 2 else 1)::acc)) := by
  have half : bitsValue (b::bs) / 2 = bitsValue bs := by
    cases b <;> simp only [bitsValue, Nat.bit_val, Bool.toNat_false, Bool.toNat_true] <;> omega
  have digit : (bitsValue (b::bs) % 2).succ = (if b then (2:Word) else 1).val := by
    cases b <;> simp only [bitsValue, Nat.bit_val, Bool.toNat_false, Bool.toNat_true,
      Bool.false_eq_true, ↓reduceIte] <;> omega
  simp only [peel, pair, comp, fst, snd, Nat.unpair_pair, P4PairHalf.halve_value, inc,
    half, digit, push_value]

private theorem peeled (d : Nat) (bs : Bits) (acc : List Word) :
    ((Scalar.value (peel d))^[bs.length]) (Nat.pair (bitsValue bs) (Digits.pack d acc)) =
      Nat.pair 0 (Digits.pack d ((inputWords bs).reverse ++ acc)) := by
  induction bs generalizing acc with
  | nil => rfl
  | cons b bs ih =>
    rw [List.length_cons, Function.iterate_succ_apply, peel_step]
    simpa only [inputWords, List.map_cons, List.reverse_cons, List.append_assoc,
      List.singleton_append] using ih ((if b then 2 else 1)::acc)

private theorem empty (d : Nat) : Digits.pack d [] = 0 := by
  have zero (n : Nat) (f : Nat → Nat) (h : ∀ i, f i = 0) : Digits.block n f = 0 := by
    induction n generalizing f with
    | zero => exact h 0
    | succ n ih => rw [Digits.block, ih f h, ih _ (fun i => h _)]; rfl
  rw [Digits.pack, zero _ _ (fun i => by simp [Digits.digit])]
  rfl

private def turn (d : Nat) : Scalar :=
  pair (comp (tail d) fst) (comp (push d) (pair (comp (head d) fst) snd))

private theorem turned (d : Nat) (xs acc : List Word) (h : xs.length ≤ 2^d) :
    ((Scalar.value (turn d))^[xs.length]) (Nat.pair (Digits.pack d xs) (Digits.pack d acc)) =
      Nat.pair 0 (Digits.pack d (xs.reverse ++ acc)) := by
  induction xs generalizing acc with
  | nil => simp [empty]
  | cons w xs ih =>
    rw [List.length_cons, Function.iterate_succ_apply]
    simp only [turn, pair, comp, fst, snd, Nat.unpair_pair, tail_value _ _ h, head_value,
      List.headD_cons, List.tail_cons, push_value, List.reverse_cons, List.append_assoc,
      List.singleton_append]
    exact ih (w::acc) (by simp at h; omega)

private def load (d : Nat) : Scalar :=
  let first := comp snd (comp (repeatStep (peel d)) (pair (pair snd (lit 0)) fst))
  let right := comp snd (comp (repeatStep (turn d)) (pair (pair first (lit 0)) fst))
  pair (lit 0) right

def loader (d : Nat) : Code := Scalar.code (load d)

theorem loader_exact (d : Nat) (bs : Bits) (h : bs.length ≤ 2^d) :
    (loader d).eval (bitCode bs) = Part.some (start d (initial table bs)) := by
  have p := peeled d bs []
  have t := turned d (inputWords bs).reverse [] (by simpa [inputWords] using h)
  simp only [List.append_nil, List.length_reverse, List.reverse_reverse, inputWords,
    List.length_map, empty] at p t
  rw [loader, Scalar.correct]
  simp only [load, comp, pair, snd, fst, lit, repeatStep, bitCode, Nat.unpair_pair, p, t, start, frame, initial, empty, show table.start.val = 0 by rfl]
  rfl

def fromBits (d : Nat) : Code :=
  .comp (bounded d) (.pair (.comp (loader d) .left) .right)

theorem from_bits_exact (d n : Nat) (bs : Bits) (h : bs.length ≤ 2^d) :
    (fromBits d).eval (packInput (bs,n)) =
      Part.some (observe d (trace d n (initial table bs))) := by
  have fit : fits d (initial table bs).tape := by simpa [fits, initial] using h
  simp only [fromBits, comp_eval, pair_eval, left_eval, right_eval, packInput,
    Nat.unpair_pair, loader_exact d bs h, Part.bind_some, Part.map_some, bounded_exact d n _ fit]

#print axioms loader_exact
#print axioms from_bits_exact
end D5.S0.Rewriting.P4Radix.Six
