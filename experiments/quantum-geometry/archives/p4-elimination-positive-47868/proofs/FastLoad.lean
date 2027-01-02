import Convert01

set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.ImportWord
open D5.S0.Computability.WordNetwork
open Nat.Partrec (Code)
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode)
open Lax51Proofs.RamToTM (bitsValue)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  sub sub_value dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private bitsValue_bound from D5.S0.Rewriting.TypedSKValueCodec
open private inputWords from CompactLoad
open private empty from Ingress

/-- Only the length controls padding. A zero bit in the input is word 1,
whereas a vacant cell is word 0. -/
private def paint : Nat → Scalar
  | 0 => dispatch fst (lit 0) (comp inc snd)
  | d+1 =>
    let lo := pair fst (comp fst snd)
    let hi := pair (sub fst (lit (2^d))) (comp snd snd)
    pair (comp (paint d) lo) (comp (paint d) hi)

private theorem paint_value (d l : Nat) (f : Nat → Nat) :
    Scalar.value (paint d) (Nat.pair l (Digits.block d f)) =
      Digits.block d (fun i => if i < l then (f i).succ else 0) := by
  induction d generalizing l f with
  | zero =>
    simp only [paint, dispatch_value, fst, snd, comp, inc, lit, Nat.unpair_pair, Digits.block]
    split_ifs <;> first | rfl | omega
  | succ d ih =>
    simp only [paint, comp, pair, fst, snd, lit, sub_value, Digits.block, Nat.unpair_pair, ih]
    congr 2
    funext i
    have same : i < l - 2^d ↔ 2^d + i < l := by omega
    simp only [same]

private theorem input_digit (bs : Bits) (i : Nat) :
    Digits.digit (inputWords bs) i =
      if i < bs.length then (bit (bitsValue bs) i).succ else 0 := by
  induction bs generalizing i with
  | nil => simp [inputWords, Digits.digit]
  | cons b bs ih =>
    cases i with
    | zero =>
      cases b <;> simp [inputWords, Digits.digit, bit, bitsValue, Nat.bit_val]
    | succ i =>
      have half : bitsValue (b::bs) / 2 = bitsValue bs := by
        cases b <;> simp only [bitsValue, Nat.bit_val, Bool.toNat_false, Bool.toNat_true] <;> omega
      simp only [inputWords, Digits.digit, List.map_cons, List.getElem?_cons_succ,
        List.length_cons, Nat.succ_lt_succ_iff, bit, pow_succ', ← Nat.div_div_eq_div_mul, half]
      exact ih i

private def load (d : Nat) : Scalar :=
  let binary := comp (convert d) snd
  let right := pair fst (comp (paint d) (pair fst binary))
  pair (lit 0) right

def loader (d : Nat) : Code := Scalar.code (load d)

theorem loader_exact (d : Nat) (bs : Bits) (h : bs.length ≤ 2^d) :
    (loader d).eval (bitCode bs) = Part.some (Six.start d (initial Six.table bs)) := by
  have small : bitsValue bs < limit d :=
    (bitsValue_bound bs).trans_le (Nat.pow_le_pow_right (by decide) h)
  have painting : (fun i => if i < bs.length then (bit (bitsValue bs) i).succ else 0) =
      Digits.digit (inputWords bs) := (funext (input_digit bs)).symm
  rw [loader, Scalar.correct]
  simp only [load, comp, pair, fst, snd, lit, bitCode, Nat.unpair_pair, convert_value _ _ small,
    word, paint_value, painting, Six.start, Six.frame, initial, empty, show Six.table.start.val = 0 by rfl]
  simp only [inputWords, Digits.pack, List.length_map]
  rfl

#print axioms loader_exact
end D5.S0.Rewriting.P4Radix.ImportWord
