import ContextPop
import Batteries.Tactic.OpenPrivate
set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ContextBuild
open D5.S0.Rewriting
open P4Radix.LoadCheck
open IndexedWindow.Bounded (enough big dispatchWide)
open TypedSKValueCodec (bitCode)
open TypedSKCodec (Bits)
open Lax51Proofs.RamToTM (bitsValue)
open P4Radix.ImportWord (word bit limit convert convert_value)
open P4WideDigits (readAt read_at shiftIn shift_value)
open P4WideNumeral (assemble assemble_value)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair
  add add_value dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private wideBits from PositiveFrontCapacity
open private addSmall from ScanActionCapacity
open private lessFlag lessFlag_value from PairBoundaryCode
open private width upper advance advance_value prepend prepend_value sizeA sizeB dataA dataB numericalCat
  from BinaryFrameAppend
open private pre_fits concat_value from ReplayWire
open private read_at_budget from ContextWords
open private catFast from FastContextJoin
local notation "budget" => (2^4095 : Nat)

private theorem wordSize (a w b : Nat) (hw : w ≤ 64) :
    B 512 (Nat.pair (word 6 a) (Nat.pair w (word 6 b))) :=
  bound (grow (wideBits 6 (by decide) a) (by decide))
    (bound (show B 128 w from by unfold B; omega) (wideBits 6 (by decide) b))

private theorem advanceStep (i a w b : Nat) (hi : i < 64) (hw : w ≤ 64) :
    let x := Nat.pair (word 6 a) (Nat.pair w (word 6 b))
    Hit budget (comp (shiftIn 6) (pair (comp (readAt 6 i) fst) upper)) x := by
  let x := Nat.pair (word 6 a) (Nat.pair w (word 6 b))
  have enoughK : enough budget := by unfold enough; decide +kernel
  have size := wordSize a w b hw
  have full := big enoughK (grow size (by decide))
  have right := (Nat.unpair_right_le x).trans_lt full
  have up : Hit budget upper x := chain (s full) (s right)
  have digit : Hit budget (comp (readAt 6 i) fst) x := by
    apply chain (f full)
    simp only [fst, Nat.unpair_pair, word]
    exact read_at_budget _ _ _ (fun _ => Nat.le_of_lt_succ (Nat.mod_lt _ (by decide))) le_rfl hi
  apply chain (both digit up)
  simp only [pair, comp, upper, fst, snd, x, Nat.unpair_pair]
  rw [show Scalar.value (readAt 6 i) (word 6 a) = bit a i from read_at 6 i (bit a) hi]
  exact shift_at _ _ _ le_rfl (Nat.le_of_lt_succ (Nat.mod_lt _ (by decide)))

private theorem advanceHit (i a w b : Nat) (hi : i < 64) (hw : w ≤ 64) :
    Hit budget (advance 6 i) (Nat.pair (word 6 a) (Nat.pair w (word 6 b))) := by
  let x := Nat.pair (word 6 a) (Nat.pair w (word 6 b))
  have enoughK : enough budget := by unfold enough; decide +kernel
  have size := wordSize a w b hw
  have full := big enoughK (grow size (by decide))
  have right := (Nat.unpair_right_le x).trans_lt full
  have wh : Hit budget width x := chain (s full) (f right)
  have test : Hit budget (comp lessFlag (pair (lit i) width)) x := by
    apply chain (both (constHit full (by omega)) wh)
    simp only [pair, lit, width, comp, fst, snd, Nat.unpair_pair]
    exact IndexedWindow.Bounded.lessHit enoughK (by omega) (by omega)
  have shifted := advanceStep i a w b hi hw
  rw [advance]
  apply dispatchWide enoughK (grow size (by decide)) test
  · simp only [comp, pair, lit, width, fst, snd, Nat.unpair_pair, lessFlag_value, B]
    split <;> decide
  · intro _
    refine ⟨idHit full, ?_⟩
    simp only [arg, id_eq]
    exact size
  · intro _
    refine ⟨both (f full) (both wh shifted), ?_⟩
    simp only [pair, comp, width, upper, fst, snd, Nat.unpair_pair]
    rw [show Scalar.value (readAt 6 i) (word 6 a) = bit a i from read_at 6 i (bit a) hi,
      shift_value 6 b (bit a i) (Nat.mod_lt _ (by decide))]
    exact wordSize _ _ _ hw

theorem prependHit (n a w b : Nat) (hn : n ≤ 64) (hw : w ≤ 64) :
    Hit budget (prepend 6 n) (Nat.pair (word 6 a) (Nat.pair w (word 6 b))) := by
  induction n generalizing b with
  | zero =>
    have fit : Nat.pair (word 6 a) (Nat.pair w (word 6 b)) < budget :=
      grow (wordSize a w b hw) (by decide : 512 ≤ 4095)
    exact chain (s fit) (s ((Nat.unpair_right_le _).trans_lt fit))
  | succ n ih =>
    rw [prepend]
    apply chain (advanceHit _ _ _ _ (by omega) hw)
    rw [advance_value _ _ _ _ _ (by omega)]
    split <;> exact ih _ (by omega)


#print axioms prependHit
end Roadmap45.ContextBuild
