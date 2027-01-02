import CompactLoad
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactReplay

open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open TypedSKCodec (Bits)
open D5.S0.Rewriting.TypedSKProofAcceptance (Target readRun)
open D5.S0.Rewriting.TypedSKValueCodec (bitCode packInput packRun)
open Lax51Proofs.RamToTM (bitsValue)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit arg inc comp pair repeatStep
  below below_value dispatch dispatch_value add add_value sub sub_value pred
  from D5.S0.Rewriting.TypedSKRunCode
open private decode_whole from D5.S0.Rewriting.TypedSKRunCode
open private readOutcome from D5.S0.Rewriting.TypedSKProofAcceptance
open private pair_eval comp_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open private head tail from CompactTape
open private cells result head_value tail_value from CompactTick

private theorem side_length (ws : List Word) : (side ws).unpair.1 = ws.length := by
  simp [side]

private def checkCell : Scalar := below (comp head arg) (lit 4) tail arg

private theorem check_value (ws : List Word) (n : Nat) (bound : ws.length ≤ n) :
    ((Scalar.value checkCell)^[n]) (side ws) = 0 ↔ ∀ w ∈ ws, w.val < 4 := by
  induction ws generalizing n with
  | nil =>
    have h : Scalar.value checkCell (side []) = side [] := by
      simp [checkCell, below_value, comp, head_value, arg, tail_value, lit]
    rw [Function.iterate_fixed h]; simp [show side [] = 0 by rfl]
  | cons w ws ih =>
    cases n with
    | zero => simp at bound
    | succ n =>
      have next : Scalar.value checkCell (side (w :: ws)) =
          if w.val < 4 then side ws else side (w :: ws) := by
        simp [checkCell, below_value, comp, head_value, tail_value, arg, lit]
      by_cases ok : w.val < 4
      · rw [Function.iterate_succ_apply, next, ite_eq_left ok, ih n (Nat.le_of_succ_le_succ bound)]
        simp [ok]
      · have fixed := next.trans (ite_eq_right ok)
        have nonzero : side (w :: ws) ≠ 0 := by
          intro h
          have length := side_length (w :: ws)
          rw [h, Nat.unpair_zero] at length
          simp at length
        rw [Function.iterate_fixed fixed]
        simp [nonzero, ok]

private def legalRest : Scalar := comp (repeatStep checkCell) (pair arg fst)

private theorem legal_zero (ws : List Word) :
    Scalar.value legalRest (side ws) = 0 ↔ ∀ w ∈ ws, w.val < 4 := by
  simp only [legalRest, comp, repeatStep, pair, arg, id_eq, fst, Nat.unpair_pair, side_length]
  exact check_value ws ws.length (Nat.le_refl _)

private def reverseBits (xs : List Complexity.Symbol) : Bits :=
  (Complexity.Tape.bits xs).reverse

private def packed : Bits → Nat := bitCode

private def recordBit : Scalar :=
  let old := snd
  let value := comp snd old
  let count := comp fst old
  pair (comp inc count) (add (add value value) (comp pred fst))

private def prefixStep : Scalar :=
  let read := comp head fst
  let keep := pair (comp tail fst) (comp recordBit (pair read snd))
  dispatch read arg (below read (lit 3) keep arg)

private theorem prefix_freeze (ws : List Word) (acc : Bits)
    (stop : (ws.headD 0).val = 0 ∨ 3 ≤ (ws.headD 0).val) :
    Scalar.value prefixStep (Nat.pair (side ws) (packed acc)) =
      Nat.pair (side ws) (packed acc) := by
  rcases stop with low | high
  · simp only [prefixStep, dispatch_value, comp, fst, head_value, Nat.unpair_pair, low, ite_true, arg, id_eq]
  · have notlow : (ws.headD 0).val ≠ 0 := by omega
    have notbit : ¬ (ws.headD 0).val < 3 := by omega
    simp only [prefixStep, dispatch_value, below_value, comp, fst, lit, Nat.unpair_pair,
      head_value, notlow, notbit, ite_false, arg, id_eq]

private theorem prefix_move (b : Bool) (ws : List Word) (acc : Bits) :
    Scalar.value prefixStep (Nat.pair (side (encodeCell (.bit b) :: ws)) (packed acc)) =
      Nat.pair (side ws) (packed (b :: acc)) := by
  cases b <;>
    simp only [prefixStep, dispatch_value, below_value, comp, fst, lit, Nat.unpair_pair, head_value, tail_value,
      pair, snd, recordBit, packed, bitCode, bitsValue, Nat.bit_val, add_value, inc, pred,
      encodeCell, symbolCode, List.headD_cons, List.tail_cons, arg] <;> norm_num <;> omega

private theorem prefix_value (xs : List Complexity.Symbol) (acc : Bits) (n : Nat)
    (enough : xs.length ≤ n) :
    (((Scalar.value prefixStep)^[n]) (Nat.pair (side (xs.map encodeCell)) (packed acc))).unpair.2 =
      packed (reverseBits xs ++ acc) := by
  induction xs generalizing acc n with
  | nil =>
    rw [List.map_nil, Function.iterate_fixed (prefix_freeze [] acc (Or.inl rfl))]
    simp [reverseBits, Complexity.Tape.bits]
  | cons a xs ih =>
    cases a with
    | blank =>
      rw [List.map_cons, Function.iterate_fixed (prefix_freeze _ acc (Or.inl rfl))]
      simp [reverseBits, Complexity.Tape.bits]
    | sep =>
      rw [List.map_cons, Function.iterate_fixed (prefix_freeze _ acc (Or.inr (by exact Nat.le_refl 3)))]
      simp [reverseBits, Complexity.Tape.bits]
    | bit b =>
      cases n with
      | zero => simp at enough
      | succ n =>
        rw [List.map_cons, Function.iterate_succ_apply, prefix_move]
        simpa [reverseBits, Complexity.Tape.bits, List.reverse_cons, List.append_assoc]
          using ih (b :: acc) n (Nat.le_of_succ_le_succ enough)

private def reversedPrefix : Scalar :=
  comp snd (comp (repeatStep prefixStep) (pair (pair arg (lit 0)) fst))

private theorem reversed_exact (xs : List Complexity.Symbol) :
    Scalar.value reversedPrefix (side (xs.map encodeCell)) = packed (reverseBits xs) := by
  simpa [reversedPrefix, comp, snd, repeatStep, pair, arg, lit, fst, side_length, show packed [] = 0 by rfl]
    using prefix_value xs [] xs.length (Nat.le_refl _)

private def reverseStep : Scalar :=
  let quotient := comp P4PairHalf.halve (comp snd fst)
  let input := pair (comp pred (comp fst fst)) (comp fst quotient)
  let output := comp recordBit (pair (comp inc (comp snd quotient)) snd)
  pair input output

private theorem reverse_move (b : Bool) (xs acc : Bits) :
    Scalar.value reverseStep (Nat.pair (packed (b :: xs)) (packed acc)) =
      Nat.pair (packed xs) (packed (b :: acc)) := by
  have split0 (v : Nat) : (2 * v) / 2 = v ∧ (2 * v) % 2 = 0 := by omega
  have split1 (v : Nat) : (2 * v + 1) / 2 = v ∧ (2 * v + 1) % 2 = 1 := by omega
  cases b <;>
    simp [reverseStep, comp, pair, pred, fst, snd, P4PairHalf.halve_value, packed, bitCode,
      bitsValue, Nat.bit_val, recordBit, inc, add_value, split0, split1] <;> omega

private theorem reverse_value (xs acc : Bits) :
    ((Scalar.value reverseStep)^[xs.length]) (Nat.pair (packed xs) (packed acc)) =
      Nat.pair (packed []) (packed (xs.reverse ++ acc)) := by
  induction xs generalizing acc with
  | nil => rfl
  | cons b xs ih =>
    rw [List.length_cons, Function.iterate_succ_apply, reverse_move, List.reverse_cons,
      List.append_assoc, List.singleton_append]
    exact ih (b :: acc)

private def reverseCode : Scalar :=
  comp snd (comp (repeatStep reverseStep) (pair (pair arg (lit 0)) fst))

private theorem reverse_exact (xs : Bits) :
    Scalar.value reverseCode (packed xs) = packed xs.reverse := by
  simp only [reverseCode, comp, snd, repeatStep, pair, arg, lit, fst, Nat.unpair_pair,
    packed, bitCode, id_eq]
  have h := reverse_value xs []
  simp only [packed, bitCode, List.append_nil, show Nat.pair ([] : Bits).length (bitsValue []) = 0 by rfl] at h
  rw [h, Nat.unpair_pair]

private def readPrefix : Scalar := comp reverseCode reversedPrefix

private theorem prefix_exact (xs : List Complexity.Symbol) :
    Scalar.value readPrefix (side (xs.map encodeCell)) = bitCode (Complexity.Tape.bits xs) := by
  simp only [readPrefix, comp]
  rw [reversed_exact, reverse_exact, reverseBits, List.reverse_reverse]
  rfl

private def finish : Scalar :=
  let left := comp fst snd
  let right := comp snd snd
  let unreadable := lit (Nat.pair 3 0)
  let answer := pair fst (comp readPrefix right)
  below fst (lit 3) arg
    (dispatch (comp legalRest left) (dispatch (comp legalRest right) answer unreadable) unreadable)

private theorem finish_error (tag : Nat) (small : tag < 3) :
    Scalar.value finish (Nat.pair tag 0) = Nat.pair tag 0 := by
  simp only [finish, below_value, fst, lit, Nat.unpair_pair, small, ↓reduceIte, arg, id_eq]

private theorem finished (raw : Option (Fault ⊕ (Bool × Tape))) :
    Scalar.value finish (terminal raw) = packRun (readOutcome raw) := by
  cases raw with
  | none => exact finish_error 0 (by decide)
  | some raw =>
    cases raw with
    | inl f =>
      cases f with
      | state => exact finish_error 1 (by decide)
      | symbol => exact finish_error 2 (by decide)
    | inr v =>
      obtain ⟨b,t⟩ := v
      let a := if b then 5 else 4
      have tag : ¬ a < 3 := by cases b <;> decide
      have start : terminal (some (.inr (b,t))) = Nat.pair a (cells t) := by cases b <;> rfl
      rw [start]
      change _ = packRun (match decodeTape t with
        | none => .error .unreadableTape
        | some u => .ok (b, u.output))
      simp only [finish, below_value, fst, lit, Nat.unpair_pair, tag, ↓reduceIte,
        dispatch_value, comp, pair, snd, cells]
      have read := decode_whole t
      cases h : decodeTape t with
      | none =>
        simp only [h, Tape.Valid] at read
        split_ifs with left right
        · exact False.elim (read ⟨(legal_zero _).mp left, (legal_zero _).mp right⟩)
        · rfl
        · rfl
      | some u =>
        simp only [h, Tape.Valid] at read
        rw [ite_eq_left ((legal_zero _).mpr read.1.1), ite_eq_left ((legal_zero _).mpr read.1.2),
          read.2, encodeTape, prefix_exact]
        cases b <;> simp [a, packRun, D5.S0.Rewriting.TypedSKValueCodec.runFields,
          D5.S0.Rewriting.TypedSKValueCodec.packRunFrame, Complexity.Tape.output]

def compileCompact {states : Nat} (target : Target states) : Code :=
  .comp (Scalar.code finish)
    (.comp (bounded target.program) (.pair (.comp (loader target) .left) .right))

theorem compact_exact {states : Nat} (target : Target states) (fuel : Nat) (w : Bits) :
    (compileCompact target).eval (packInput (w,fuel)) =
      Part.some (packRun (readRun target fuel w)) := by
  simp only [compileCompact, comp_eval, pair_eval, left_eval, right_eval, packInput,
    Nat.unpair_pair, loader_exact, Part.bind_some, Part.map_some, bounded_exact,
    Scalar.correct, finished, readRun]

#print axioms compact_exact
end D5.S0.Rewriting.P4CompactReplay
