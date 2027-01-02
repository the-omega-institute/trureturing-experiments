import ContextAdvance
import ContextConvertCut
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
open private cat from ProofTermFrames
local notation "budget" => (2^4095 : Nat)

private theorem dataFit (xs : Bits) (h : xs.length ≤ 64) : bitsValue xs < limit 6 :=
  (pre_fits xs).trans_le (Nat.pow_le_pow_right (by decide : 0 < (2:Nat)) h)

private theorem frameSize (xs : Bits) (h : xs.length ≤ 64) : B 128 (bitCode xs) :=
  bound (p:=64) (by unfold B; omega) (dataFit xs h)

private theorem arithmeticHit (a b : Bits) (h : (a ++ b).length ≤ 64) :
    Hit budget (numericalCat 6) (Nat.pair (bitCode a) (bitCode b)) := by
  let x := Nat.pair (bitCode a) (bitCode b)
  have len : a.length + b.length ≤ 64 := by simpa only [List.length_append] using h
  have fa := dataFit a (by omega)
  have fb := dataFit b (by omega)
  have small : B 256 x := bound (frameSize _ (by omega)) (frameSize _ (by omega))
  have enoughK : enough budget := by unfold enough; decide +kernel
  have full := big enoughK (grow small (by decide))
  have left := (Nat.unpair_left_le x).trans_lt full
  have right := (Nat.unpair_right_le x).trans_lt full
  have lenA : Hit budget sizeA x := chain (f full) (f left)
  have lenB : Hit budget sizeB x := chain (s full) (f right)
  have size : Hit budget (add sizeA sizeB) x := addSmall enoughK lenA lenB
    (by simp only [sizeA, comp, fst, x, bitCode, Nat.unpair_pair]; omega)
    (by simp only [sizeB, comp, fst, snd, x, bitCode, Nat.unpair_pair]; omega)
  rw [numericalCat]
  apply both size
  have cvA : Hit budget (comp (convert 6) dataA) x := by
    apply chain (chain (f full) (s left))
    simp only [x, comp, snd, fst, bitCode, Nat.unpair_pair]
    exact convertBelow _ _ le_rfl fa
  have cvB : Hit budget (comp (convert 6) dataB) x := by
    apply chain (chain (s full) (s right))
    simp only [x, comp, snd, bitCode, Nat.unpair_pair]
    exact convertBelow _ _ le_rfl fb
  have load := both cvA (both lenA cvB)
  apply chain (chain load ?_)
  · simp only [comp, pair, sizeA, dataA, dataB, x, fst, snd, bitCode, Nat.unpair_pair,
      convert_value _ _ fa, convert_value _ _ fb, prepend_value _ _ _ _ _ le_rfl,
      min_eq_right (show a.length ≤ 2^6 by omega), Nat.mod_eq_of_lt (pre_fits a)]
    have same : bitsValue b * 2^a.length + bitsValue a = bitsValue (a ++ b) := by
      simp only [concat_value]; ring
    rw [same]
    exact assemble_at _ _ le_rfl (dataFit _ h)
  · simp only [comp, pair, sizeA, dataA, dataB, x, fst, snd, bitCode, Nat.unpair_pair,
      convert_value _ _ fa, convert_value _ _ fb]
    exact prependHit _ _ _ _ le_rfl (by omega)

private theorem catGate {k x : Nat} {p y z : Scalar} (hk : enough k) (hx : B 1024 x)
    (test : Hit k p x) (flag : Scalar.value p x = 1)
    (run : Hit k z x) (safe : B 512 (Scalar.value z x)) : Hit k (dispatch p y z) x := by
  apply dispatchWide hk hx test (by rw [flag]; unfold B; decide)
  · intro off
    rw [flag] at off
    exact (one_ne_zero off).elim
  · exact fun _ => ⟨run,safe⟩

private theorem catFast_def : catFast =
    dispatch (comp lessFlag (pair (add sizeA sizeB) (lit 65))) cat (numericalCat 6) := by
  rfl

private theorem fastSize (a b : Bits) (h : (a ++ b).length ≤ 64) :
    B 512 (Scalar.value (numericalCat 6) (Nat.pair (bitCode a) (bitCode b))) := by
  have eq := BinaryFrameAppend.append_exact 6 a b h
  rw [BinaryFrameAppend.append, Scalar.correct, Part.some_inj] at eq
  rw [eq]
  exact grow (frameSize _ h) (by decide)

theorem appendHit (a b : Bits) (h : (a ++ b).length ≤ 64) :
    Hit budget catFast (Nat.pair (bitCode a) (bitCode b)) := by
  let x := Nat.pair (bitCode a) (bitCode b)
  have len : a.length + b.length ≤ 64 := by simpa only [List.length_append] using h
  have small : B 256 x := bound (frameSize _ (by omega)) (frameSize _ (by omega))
  have enoughK : enough budget := by unfold enough; decide +kernel
  have full := big enoughK (grow small (by decide))
  have left := (Nat.unpair_left_le x).trans_lt full
  have right := (Nat.unpair_right_le x).trans_lt full
  have lenA : Hit budget sizeA x := chain (f full) (f left)
  have lenB : Hit budget sizeB x := chain (s full) (f right)
  have size : Hit budget (add sizeA sizeB) x := addSmall enoughK lenA lenB
    (by simp only [sizeA, comp, fst, x, bitCode, Nat.unpair_pair]; omega)
    (by simp only [sizeB, comp, fst, snd, x, bitCode, Nat.unpair_pair]; omega)
  have total : Scalar.value (add sizeA sizeB) x = a.length + b.length := by
    simp only [add_value, sizeA, sizeB, comp, fst, snd, x, bitCode, Nat.unpair_pair]
  have test : Hit budget (comp lessFlag (pair (add sizeA sizeB) (lit 65))) x := by
    apply chain (both size (constHit full (by decide +kernel)))
    simp only [pair, lit, total]
    exact IndexedWindow.Bounded.lessHit enoughK (by omega) (by decide)
  have flag : Scalar.value (comp lessFlag (pair (add sizeA sizeB) (lit 65))) x = 1 := by
    simp only [comp, pair, lit, total, lessFlag_value, show a.length+b.length < 65 by omega, ite_true]
  rw [catFast_def]
  refine catGate (x:=Nat.pair (bitCode a) (bitCode b)) (p:=comp lessFlag (pair (add sizeA sizeB) (lit 65)))
    (y:=cat) (z:=numericalCat 6) enoughK (grow small (by decide)) test flag ?_ ?_
  · exact arithmeticHit a b h
  · exact fastSize a b h

#print axioms appendHit
end Roadmap45.ContextBuild
