import WideElimFrame
import RawIngressLink

set_option autoImplicit false
namespace D5.S0.Rewriting.P4BoundedOrderedFields

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (Bits encodeResult)
open TypedSKValueCodec (bitCode)
open Lax51Proofs.RamToTM (bitsValue)
open P4Radix.ImportWord (limit convert_value)
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit inc fst snd comp pair
  divide divide_value from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private branch from AtomSingleTest
open private powerAt power_at from GoalFieldGuarded
open private boot env state scan finish scan_segment scan_outside scan_append fold_stack
  finish_closed from WideElimFrame
open private bitsValue_bound from D5.S0.Rewriting.TypedSKValueCodec
open private typePayload from GoalFrameSequenceFast
open private frame_eq from RawIngressLink
open private shell shell_value from PairHalf
open private validate validate_value from GoalFieldCodeFast

private theorem branch_value (test yes no : Scalar) (n : Nat) :
    Scalar.value (branch test yes no) n =
      if Scalar.value test n = 0 then Scalar.value yes n else Scalar.value no n := rfl

-- Compare the declaration before consulting the power tree. The second
-- branch compares the original integer directly, without scanning its quotient.
private def withinWindow : Scalar := comp lessFlag (pair fst (lit 81))
private def fitsWidth : Scalar := comp lessFlag (pair snd (comp (powerAt 7 0) fst))

private def candidate : Scalar :=
  branch withinWindow (lit 0)
    (branch fitsWidth (lit 0) (comp finish (comp (scan 0 80) boot)))

def reader : Code := Scalar.code candidate

private theorem width_value (n : Nat) :
    Scalar.value withinWindow n = if n.unpair.1 < 81 then 1 else 0 := by
  simp [withinWindow, comp, pair, fst, lit, lessFlag_value]

private theorem fits_value (n : Nat) (window : n.unpair.1 ≤ 80) :
    Scalar.value fitsWidth n = if n.unpair.2 < 2 ^ n.unpair.1 then 1 else 0 := by
  have bound : n.unpair.1 < 0 + 2 ^ 7 := by norm_num; omega
  simp [fitsWidth, comp, pair, fst, snd, lessFlag_value, power_at 7 0 _ (Nat.zero_le _) bound]

/-- In the current width window the new guard and the old numeric
validation have the same accept/reject condition, for every integer. -/
theorem validation_exact (n : Nat) (window : n.unpair.1 ≤ 80) :
    Scalar.value fitsWidth n = 1 ↔ Scalar.value validate n = 0 := by
  rw [fits_value n window, validate_value]
  by_cases valid : n.unpair.2 < 2 ^ n.unpair.1
  · simp [valid, Nat.div_eq_of_lt valid]
  · have nonzero : n.unpair.2 / 2 ^ n.unpair.1 ≠ 0 :=
      Nat.ne_of_gt (Nat.div_pos (Nat.le_of_not_gt valid) (Nat.two_pow_pos _))
    simp [valid, nonzero]

/-- A numeral beyond its declared width is rejected before the digit scan.
Requests exceeding the local window are also rejected. -/
theorem rejects_window_or_numeral (n : Nat)
    (invalid : 80 < n.unpair.1 ∨ 2 ^ n.unpair.1 ≤ n.unpair.2) :
    reader.eval n = Part.some 0 := by
  rw [reader, Scalar.correct]
  by_cases h : n.unpair.1 < 81
  · have small : n.unpair.1 ≤ 80 := by omega
    have bad : ¬ n.unpair.2 < 2 ^ n.unpair.1 :=
      Nat.not_lt.mpr (invalid.resolve_left (by omega))
    simp [candidate, branch_value, width_value, h, fits_value n small, bad, lit]
  · simp [candidate, branch_value, width_value, h, lit]

/-- Preserve each original payload field and its order throughout the bounded
canonical framing domain. This uses the existing single conversion and scan
proof, with a direct width comparison in place of repeated division. -/
theorem exact_frames (xs : List Bits)
    (width : (P4WideElimFrame.frames xs).length ≤ 80)
    (payloads : ∀ field ∈ xs, field.length ≤ 20) :
    reader.eval (bitCode (P4WideElimFrame.frames xs)) =
      Part.some (GoalFrameSequenceFast.pack xs) := by
  let bits := P4WideElimFrame.frames xs
  have small : bits.length ≤ 80 := width
  have inside : bits.length < 81 := by omega
  have fits := bitsValue_bound bits
  have digit : bitsValue bits < limit 7 := fits.trans_le
    (Nat.pow_le_pow_right (by decide : (0:Nat) < 2) (show bits.length ≤ 2^7 from by norm_num; omega))
  have booted : Scalar.value boot (bitCode bits) = Nat.pair (env bits) (state 1 [] 0) := by
    simp only [boot, bitCode, env, state, comp, pair, fst, snd, lit, Nat.unpair_pair,
      List.length_nil, bitsValue, show Nat.pair 0 0 = 0 from rfl]
    rw [convert_value 7 (bitsValue bits) digit]
  have guards : Scalar.value candidate (bitCode bits) =
      Scalar.value finish (Scalar.value (scan 0 80) (Scalar.value boot (bitCode bits))) := by
    have inputWidth : (bitCode bits).unpair.1 ≤ 80 := by simpa [bitCode] using small
    have confirmed := fits_value (bitCode bits) inputWidth
    simp only [bitCode, Nat.unpair_pair, fits, ite_true] at confirmed
    simp only [candidate, branch_value, width_value, bitCode, Nat.unpair_pair, inside,
      confirmed, ite_true, Nat.one_ne_zero, ite_false, comp]
  have runs := scan_segment [] bits [] (state 1 [] 0) (by simpa using digit)
  simp only [List.nil_append, List.append_nil, List.length_nil] at runs
  have span : 80 = bits.length + (80-bits.length) := by omega
  change reader.eval (bitCode bits) = _
  rw [reader, Scalar.correct, guards, booted]
  have partition := scan_append 0 bits.length (80-bits.length)
    (Nat.pair (env bits) (state 1 [] 0))
  rw [← span, Nat.zero_add, runs] at partition
  rw [partition, scan_outside _ _ _ _ (Nat.le_refl _) digit]
  rw [fold_stack xs 0 payloads, finish_closed]
  rfl

theorem goal_input (Γ : List Ty) (goal : Ty) :
    TypedSKGoalCodec.encode Γ goal =
      bitCode (P4WideElimFrame.frames ((goal :: Γ).map typePayload)) := by
  exact frame_eq Γ goal

theorem reader_same_on_goals (Γ : List Ty) (goal : Ty)
    (width : (TypedSKGoalCodec.encode Γ goal).unpair.1 ≤ 80)
    (payloads : ∀ a ∈ goal :: Γ, (encodeResult (.accepted a)).length ≤ 20) :
    reader.eval (TypedSKGoalCodec.encode Γ goal) =
      GoalFrameSequenceFast.reader.eval (TypedSKGoalCodec.encode Γ goal) := by
  have exact := exact_frames ((goal :: Γ).map typePayload)
    (by rw [goal_input Γ goal] at width; simpa [bitCode] using width)
    (by
      intro field mem
      obtain ⟨a, here, rfl⟩ := List.mem_map.mp mem
      exact payloads a here)
  rw [← goal_input Γ goal] at exact
  exact exact.trans (GoalFrameSequenceFast.reader_goal Γ goal).symm

def A : Ty := .atom 0
def B : Ty := .arr A A
def C : Ty := .arr B A
def Γ : List Ty := [B,C]
def raw : Nat := 247804206491168184547999538510119737929423836

theorem raw_exact : raw = TypedSKGoalCodec.encode Γ A := by decide +kernel

theorem actual_shape :
    raw.unpair.1 = 75 ∧ raw.unpair.2 = 15741798070460953049431 ∧
    (typePayload A).length = 5 ∧ (typePayload B).length = 12 ∧ (typePayload C).length = 19 := by
  decide +kernel

theorem original_sample : reader.eval raw = GoalFrameSequenceFast.reader.eval raw := by
  rw [raw_exact]
  apply reader_same_on_goals
  · decide +kernel
  · intro a mem
    simp only [Γ, List.mem_cons, List.not_mem_nil, or_false] at mem
    rcases mem with rfl | rfl | rfl <;> decide +kernel

/-- On this original field the first half's shell is known. The division
of the first shell coordinate by two is required before the multiply. -/
theorem original_first_halving_cost :
    raw.unpair.2 = Nat.pair 78915822406 125466322455 ∧
    Scalar.value shell raw.unpair.2 = Nat.pair 125466322455 78915822406 ∧
    (Nat.pair 125466322455 78915822406).unpair.1 = 125466322455 ∧
    Scalar.value (divide 2) 125466322455 = Nat.pair 62733161227 1 := by
  have rawData : raw.unpair.2 = Nat.pair 78915822406 125466322455 := by decide +kernel
  refine ⟨rawData, ?_, ?_, ?_⟩
  · rw [rawData, shell_value]
    decide +kernel
  · simp only [Nat.unpair_pair]
  · rw [divide_value 2 rfl]

#print axioms validation_exact
#print axioms rejects_window_or_numeral
#print axioms reader_same_on_goals
#print axioms original_sample
#print axioms original_first_halving_cost
end D5.S0.Rewriting.P4BoundedOrderedFields
