import CompactRun
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactReplay

open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open TypedSKCodec (Bits)
open D5.S0.Rewriting.TypedSKProofAcceptance (Target)
open D5.S0.Rewriting.TypedSKValueCodec (bitCode packInput)
open Lax51Proofs.RamToTM (bitsValue)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit arg inc comp pair repeatStep
  indexLit indexLit_value from D5.S0.Rewriting.TypedSKRunCode
open private head tail cons from CompactTape
open private cells running head_value tail_value cons_value from CompactTick

private def inputWords (w : Bits) : List Word := w.map fun b => if b then 2 else 1

private def peelBit : Scalar :=
  let split := comp P4PairHalf.halve fst
  pair (comp fst split) (comp cons (pair (comp inc (comp snd split)) snd))

private theorem peel_one (b : Bool) (w : Bits) (acc : List Word) :
    Scalar.value peelBit (Nat.pair (bitsValue (b :: w)) (side acc)) =
      Nat.pair (bitsValue w) (side ((if b then 2 else 1) :: acc)) := by
  have half : bitsValue (b :: w) / 2 = bitsValue w := by
    cases b <;> simp only [bitsValue, Nat.bit_val, Bool.toNat_false, Bool.toNat_true] <;> omega
  let a : Word := if b then 2 else 1
  have digit : (bitsValue (b :: w) % 2).succ = a.val := by
    cases b <;> simp only [bitsValue, Nat.bit_val, Bool.toNat_false, Bool.toNat_true, a,
      Bool.false_eq_true, ↓reduceIte] <;> omega
  simp only [peelBit, pair, comp, fst, snd, Nat.unpair_pair, P4PairHalf.halve_value, inc,
    half, digit, cons_value, a]

private theorem peel_value (w : Bits) (acc : List Word) :
    ((Scalar.value peelBit)^[w.length]) (Nat.pair (bitsValue w) (side acc)) =
      Nat.pair 0 (side ((inputWords w).reverse ++ acc)) := by
  induction w generalizing acc with
  | nil => rfl
  | cons b w ih =>
    rw [List.length_cons, Function.iterate_succ_apply, peel_one]
    simpa only [inputWords, List.map_cons, List.reverse_cons, List.append_assoc,
      List.singleton_append] using ih ((if b then 2 else 1) :: acc)

private def turn : Scalar :=
  pair (comp tail fst) (comp cons (pair (comp head fst) snd))

private theorem turn_one (w : Word) (ws acc : List Word) :
    Scalar.value turn (Nat.pair (side (w :: ws)) (side acc)) =
      Nat.pair (side ws) (side (w :: acc)) := by
  simp only [turn, pair, comp, fst, snd, Nat.unpair_pair, tail_value, List.tail_cons,
    head_value, List.headD_cons, cons_value]

private theorem turn_value (ws acc : List Word) :
    ((Scalar.value turn)^[ws.length]) (Nat.pair (side ws) (side acc)) =
      Nat.pair 0 (side (ws.reverse ++ acc)) := by
  induction ws generalizing acc with
  | nil => rfl
  | cons w ws ih =>
    rw [List.length_cons, Function.iterate_succ_apply, turn_one, List.reverse_cons,
      List.append_assoc, List.singleton_append]
    exact ih (w :: acc)

private def loadWords (suffix : Scalar) : Scalar :=
  let reversed := comp snd (comp (repeatStep peelBit) (pair (pair snd (lit 0)) fst))
  comp snd (comp (repeatStep turn) (pair (pair reversed suffix) fst))

private theorem words_exact (w : Bits) (s : Scalar) (xs : List Word)
    (suffix : Scalar.value s (bitCode w) = side xs) :
    Scalar.value (loadWords s) (bitCode w) = side (inputWords w ++ xs) := by
  have reversed : ((Scalar.value peelBit)^[w.length]) (Nat.pair (bitsValue w) 0) =
      Nat.pair 0 (side (inputWords w).reverse) := by
    simpa only [List.append_nil, show side [] = 0 by rfl] using peel_value w []
  have forward : ((Scalar.value turn)^[w.length])
      (Nat.pair (side (inputWords w).reverse) (side xs)) =
      Nat.pair 0 (side (inputWords w ++ xs)) := by
    simpa [inputWords] using turn_value (inputWords w).reverse xs
  simp only [loadWords, comp, pair, snd, fst, lit, repeatStep, bitCode, Nat.unpair_pair, reversed]
  rw [show Scalar.value s (Nat.pair w.length (bitsValue w)) = side xs from suffix]
  rw [forward, Nat.unpair_pair]

private def separators (n : Nat) : Scalar :=
  comp (repeatStep (comp cons (pair (lit 3) arg))) (pair (lit 0) (lit n))

private theorem separators_value (n x : Nat) :
    Scalar.value (separators n) x = side (List.replicate n 3) := by
  simp only [separators, comp, repeatStep, pair, lit, Nat.unpair_pair]
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih, List.replicate_succ]
    exact cons_value (3 : Word) _

private def load (startState : Nat) (format : D5.S0.Rewriting.TypedSKProofAcceptance.InputFormat) :
    Scalar :=
  let tape := match format with
    | .bits => pair (lit 0) (loadWords (lit 0))
    | .registers n =>
      pair (lit (side [0])) (comp cons (pair (lit 3) (loadWords (separators (n + 1)))))
  pair (lit 0) (pair (indexLit 12 startState) tape)

private theorem load_value {states : Nat} (target : Target states) (w : Bits) :
    Scalar.value (load target.program.start.val target.format) (bitCode w) =
      running (target.initial w) := by
  cases target with
  | mk p fmt =>
    have fit : p.start.val < 2 ^ 12 := p.start.isLt.trans_le p.fits
    cases fmt with
    | bits =>
      simp only [load, pair, indexLit_value _ _ _ fit]
      rw [words_exact w (lit 0) [] rfl, List.append_nil]
      rfl
    | registers n =>
      have put (xs : List Word) : Scalar.value cons (Nat.pair 3 (side xs)) =
          side (3 :: xs) := cons_value (3 : Word) xs
      simp only [load, pair, lit, comp, indexLit_value _ _ _ fit,
        words_exact w _ _ (separators_value (n + 1) (bitCode w)),
        put,
        Target.initial, Complexity.StackEncoding.homeTape,
        Complexity.StackEncoding.encodeRegisters_initial,
        running, cells, encodeTape, List.map_cons, List.map_append, List.map_replicate, List.map_map,
        encodeCell, symbolCode]
      have word : w.map (encodeCell ∘ Complexity.Symbol.bit) = inputWords w := by
        apply List.map_congr_left
        intro b _
        cases b <;> rfl
      rw [word]
      rfl

def loader {states : Nat} (target : Target states) : Code :=
  Scalar.code (load target.program.start.val target.format)

theorem loader_exact {states : Nat} (target : Target states) (w : Bits) :
    (loader target).eval (bitCode w) = Part.some (start (target.initial w)) := by
  rw [loader, Scalar.correct, load_value]
  rfl

#print axioms loader_exact
end D5.S0.Rewriting.P4CompactReplay
