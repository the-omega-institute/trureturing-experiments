import EvalLaws
import RawRuleJoin
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4SmallSweep

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypeFieldSequence (pack)
open P4WorldIndices (numberedRule)
open P4RawRuleJoin (fromTable)
open P4AddressCode (all_rows_read)
open private ruleNumber powerOfTwo power_value getBit bit_value slot_sets
  describes Slot.apply from BitmapRoundCode
open private Scalar Scalar.mk Scalar.code Scalar.value Scalar.correct
  arg fst snd comp pair lit inc sub sub_value add add_value choose dispatch dispatch_value
  repeatStep from D5.S0.Rewriting.TypedSKRunCode
open private deduplicated from WorldIndices

/-- Preserve an immutable bitmap of the preceding round. Carry an independent
cursor (world, formula index, absolute address) and a new bitmap. -/
private def controls (raw width old : Nat) : Nat := Nat.pair (Nat.pair raw width) old
private def cur (w i p : Nat) : Nat := Nat.pair (Nat.pair w i) p
private def state (rawWidthOld cursor acc : Nat) : Nat :=
  Nat.pair rawWidthOld (Nat.pair cursor acc)

private def descriptors : Scalar := comp fst fst
private def m : Scalar := comp snd descriptors
private def formulaTable : Scalar := comp fst descriptors
private def oldMarks : Scalar := comp snd fst
private def cursor : Scalar := comp fst snd
private def newMarks : Scalar := comp snd snd
private def index : Scalar := comp snd (comp fst cursor)
private def world : Scalar := comp fst (comp fst cursor)
private def address : Scalar := comp snd cursor

private def inputs : Scalar :=
  pair (pair (pair formulaTable index) m) (pair world oldMarks)


private theorem inputs_actual (u : List Ty) (old w i p acc : Nat) :
    Scalar.value inputs (state (controls (pack u) u.length old) (cur w i p) acc) =
      Nat.pair (Nat.pair (Nat.pair (pack u) i) u.length) (Nat.pair w old) := by
  simp only [inputs, pair, comp, fst, snd, formulaTable, index, m, world, oldMarks,
    descriptors, cursor, state, controls, cur, Nat.unpair_pair]

private def nextI : Scalar := comp inc index
private def wrap : Scalar := sub m nextI
private def moveWorld : Scalar := dispatch wrap (comp inc world) world
private def moveFormula : Scalar := dispatch wrap (lit 0) nextI
private def next : Scalar := pair (pair moveWorld moveFormula) (comp inc address)

private theorem next_actual (raw width old w i p acc : Nat) :
    Scalar.value next (state (controls raw width old) (cur w i p) acc) =
      if width ≤ i+1 then cur (w+1) 0 (p+1) else cur w (i+1) (p+1) := by
  simp only [next, pair, comp, inc, address, cursor, fst, snd, cur, state, Nat.unpair_pair,
    moveWorld, moveFormula, dispatch_value, wrap, sub_value, nextI, index, world, m,
    descriptors, controls, lit]
  by_cases h : width ≤ i+1
  · have z : width - (i+1) = 0 := Nat.sub_eq_zero_of_le h
    simp [z, h]
  · have nz : width - (i+1) ≠ 0 := by omega
    simp [nz, h]

private def updated : Scalar := dispatch (comp getBit (pair newMarks address))
  (add newMarks (comp powerOfTwo address)) newMarks

private theorem updated_actual (fixed w i p acc : Nat) :
    Scalar.value updated (state fixed (cur w i p) acc) = acc ||| 2 ^ p := by
  simp only [updated, dispatch_value, comp, pair, fst, snd, cur, state, Nat.unpair_pair,
    newMarks, address, cursor, bit_value, add_value, power_value]
  cases same : acc.testBit p with
  | false =>
    simp only [Bool.false_eq_true, ite_false, ite_true]
    have eq := slot_sets acc p same
    -- Both expressions above keep the other bits and set this bit.
    exact eq
  | true =>
    simp only [ite_true, ite_false, Nat.one_ne_zero]
    apply Nat.eq_of_testBit_eq
    intro j
    by_cases h : p = j
    · subst j
      simp [Nat.testBit_or, same]
    · simp [Nat.testBit_or, h]

open private finish finish_value from RuleRowProducer
open private pickScalar from FormulaTableReads
open private fromRow joined from RawRuleJoin
open P4CompactRowRead (wire)

private def produce : Scalar := comp finish (pair formulaTable
  (pair (comp pickScalar (pair formulaTable index)) m))
private def observe : Scalar := comp fromRow (pair produce (pair index (pair world oldMarks)))

private theorem observe_exact (u : List Ty) (old w i p acc : Nat)
    (found : i < u.length) (distinct : u.Nodup)
    (bound : w < 2^u.length) (domains : ∀ a b, Ty.arr a b ∈ u → a ∈ u) :
    Scalar.value observe (state (controls (pack u) u.length old) (cur w i p) acc) =
      ruleNumber u (numberedRule u old w u[i]) := by
  let s := state (controls (pack u) u.length old) (cur w i p) acc
  have payload : Scalar.value produce s = wire u u[i] := by
    have read := P4FormulaTableReads.pick_at u i
    rw [P4FormulaTableReads.pick, Scalar.correct, Part.some_inj] at read
    have wireEq := finish_value u u[i]?
    rw [List.getElem?_eq_getElem found] at wireEq
    simp only [Option.map_some, Option.getD_some] at wireEq
    simp only [produce, comp, pair, formulaTable, index, m, descriptors, cursor, s, state,
      controls, cur, fst, snd, Nat.unpair_pair, read, List.getElem?_eq_getElem found]
    exact wireEq
  have rule := P4RawRuleJoin.table_exact u i u.length w old (Nat.le_refl _) found distinct bound domains
  simp only [P4RawRuleJoin.fromTable, joined, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection,
    Nat.unpair_pair, P4RuleRowProducer.table_exact u i u.length (Nat.le_refl _),
    Part.bind_some, Part.map_some, List.getElem?_eq_getElem found, Option.map_some, Option.getD_some,
    Scalar.correct, Part.some_inj] at rule
  simp only [observe, comp]
  have packet : Scalar.value (pair produce (pair index (pair world oldMarks))) s =
      Nat.pair (wire u u[i]) (Nat.pair i (Nat.pair w old)) := by
    rw [show Scalar.value (pair produce (pair index (pair world oldMarks))) s =
      Nat.pair (Scalar.value produce s) (Scalar.value (pair index (pair world oldMarks)) s) from rfl, payload]
    simp only [pair, s, state, controls, cur, index, world, oldMarks, cursor, comp, fst, snd, Nat.unpair_pair]
  rw [packet]
  exact rule

private def step : Scalar := pair fst (pair next (dispatch observe newMarks updated))

private def atPosition (width p : Nat) : Nat := cur (p / width) (p % width) p

private theorem advance_cursor (width p : Nat) (pos : 0 < width) :
    (if width ≤ p % width + 1 then cur (p / width + 1) 0 (p + 1)
     else cur (p / width) (p % width + 1) (p + 1)) = atPosition width (p+1) := by
  have rem := Nat.mod_lt p pos
  have base : p+1 = width * (p/width) + (p%width+1) := by
    have h := Nat.mod_add_div p width
    omega
  unfold atPosition
  by_cases wraps : width ≤ p % width + 1
  · have exactStep : p+1 = width * (p/width + 1) := by
      rw [base, Nat.mul_add, Nat.mul_one]
      omega
    rw [ite_eq_left wraps]
    simp only [exactStep, Nat.mul_div_cancel_left _ pos, Nat.mul_mod_right]
  · rw [ite_eq_right wraps, base, Nat.mul_add_div pos, Nat.mul_add_mod,
        Nat.div_eq_of_lt (by omega : p%width+1 < width), Nat.mod_eq_of_lt (by omega : p%width+1 < width),
        Nat.add_zero]
    simp only [Nat.add_zero]

private def flagged (u : List Ty) (old p : Nat) : Bool :=
  (numberedRule u old (p/u.length) (u[p%u.length]?.getD (.atom 0))).isSome

private theorem step_exact (u : List Ty) (old p acc : Nat) (distinct : u.Nodup)
    (domains : ∀ a b, Ty.arr a b ∈ u → a ∈ u) (bound : p < 2 ^ u.length * u.length) :
    Scalar.value step (state (controls (pack u) u.length old) (atPosition u.length p) acc) =
      state (controls (pack u) u.length old) (atPosition u.length (p+1))
        (if flagged u old p then acc ||| 2^p else acc) := by
  have pos : 0 < u.length := by
    by_contra h
    have z : u.length = 0 := by omega
    simp [z] at bound
  have valid := Nat.mod_lt p pos
  have inside : p/u.length < 2^u.length := Nat.div_lt_of_lt_mul (by rw [Nat.mul_comm]; exact bound)
  have obs := observe_exact u old _ _ p acc valid distinct inside domains
  have cyc := next_actual (pack u) u.length old (p/u.length) (p%u.length) p acc
  rw [advance_cursor _ _ pos] at cyc
  unfold step
  simp only [pair, fst, atPosition, state, Nat.unpair_pair, dispatch_value, newMarks, comp, snd]
  rw [show Scalar.value next (Nat.pair (controls (pack u) u.length old)
          (Nat.pair (cur (p/u.length) (p%u.length) p) acc)) = atPosition u.length (p+1) from cyc,
      show Scalar.value observe (Nat.pair (controls (pack u) u.length old)
          (Nat.pair (cur (p/u.length) (p%u.length) p) acc)) = _ from obs,
      show Scalar.value updated (Nat.pair (controls (pack u) u.length old)
          (Nat.pair (cur (p/u.length) (p%u.length) p) acc)) = _ from updated_actual _ _ _ _ _]
  simp only [flagged, List.getElem?_eq_getElem valid, Option.getD_some]
  cases selected : numberedRule u old (p/u.length) u[p%u.length] with
  | none => simp [ruleNumber, atPosition]
  | some kind => cases kind <;> simp [ruleNumber, atPosition]

private def modelBit (u : List Ty) (old : Nat) (acc p : Nat) : Nat :=
  if flagged u old p then acc ||| 2^p else acc

private theorem run_steps (u : List Ty) (old p n acc : Nat) (distinct : u.Nodup)
    (domains : ∀ a b, Ty.arr a b ∈ u → a ∈ u) (bound : p+n ≤ 2^u.length*u.length) :
    ((Scalar.value step)^[n]) (state (controls (pack u) u.length old) (atPosition u.length p) acc) =
      state (controls (pack u) u.length old) (atPosition u.length (p+n))
        ((List.range' p n).foldl (modelBit u old) acc) := by
  induction n generalizing p acc with
  | zero => simp
  | succ n ih =>
    rw [Function.iterate_succ_apply, step_exact u old p acc distinct domains (by omega)]
    rw [show (if flagged u old p then acc ||| 2^p else acc) = modelBit u old acc p from rfl]
    rw [ih (p+1) (modelBit u old acc p) (by omega)]
    simp only [List.range'_succ, List.foldl_cons, Nat.add_assoc, Nat.add_comm 1 n]

private def seed : Scalar := pair fst (pair (lit 0) (comp snd fst))
private def core : Scalar := comp newMarks (comp (repeatStep step) (pair seed snd))

/-- Input is ((ordered formula table, formula count), old marks), paired
with the size bound. One exact sweep reads the old bitmap throughout. -/
def run : Code := Scalar.code core

private theorem seed_exact (u : List Ty) (old n : Nat) :
    Scalar.value seed (Nat.pair (controls (pack u) u.length old) n) =
      state (controls (pack u) u.length old) (atPosition u.length 0) old := by
  simp [seed, pair, fst, snd, comp, lit, state, atPosition, cur, controls]
  rfl

theorem sweep (u : List Ty) (old n : Nat) (distinct : u.Nodup)
    (domains : ∀ a b, Ty.arr a b ∈ u → a ∈ u)
    (bound : n ≤ 2^u.length*u.length) :
    run.eval (Nat.pair (controls (pack u) u.length old) n) =
      Part.some ((List.range n).foldl (modelBit u old) old) := by
  rw [run, Scalar.correct]
  simp only [core, comp, repeatStep, pair, snd, Nat.unpair_pair, seed_exact]
  rw [run_steps u old 0 n old distinct domains (by simpa only [Nat.zero_add] using bound)]
  simp only [List.range_eq_range', newMarks, comp, snd, state, Nat.unpair_pair]

#print axioms sweep
private theorem marks_by_fold (u : List Ty) (old acc p : Nat) (xs : List Nat) :
    ((xs.foldl (modelBit u old) acc).testBit p) =
      (acc.testBit p || xs.any (fun candidate => candidate == p && flagged u old candidate)) := by
  induction xs generalizing acc with
  | nil => simp
  | cons addr tail ih =>
    simp only [List.foldl_cons, ih, List.any_cons, modelBit]
    by_cases mark : flagged u old addr = true
    · rw [ite_eq_left mark, Nat.testBit_or]
      rw [show (2^addr : Nat).testBit p = (addr == p) by
        by_cases same : addr = p <;> simp [same]]
      simp [mark, Bool.or_assoc]
    · simp [mark]

private theorem foundFlag (u : List Ty) (old p : Nat) :
    ((List.range (2^u.length*u.length)).any
      (fun i => i == p && flagged u old i)) =
      if p < 2^u.length*u.length then flagged u old p else false := by
  apply Bool.eq_iff_iff.mpr
  rw [List.any_eq_true]
  by_cases inTable : p < 2^u.length*u.length
  · simp only [inTable, ite_true]
    constructor
    · rintro ⟨i, _, yes⟩
      obtain ⟨same, value⟩ := Bool.and_eq_true_iff.mp yes
      exact (beq_iff_eq.mp same) ▸ value
    · intro h
      exact ⟨p, List.mem_range.mpr inTable, Bool.and_eq_true_iff.mpr ⟨beq_self_eq_true _, h⟩⟩
  · simp only [inTable, ite_false, Bool.false_eq_true, iff_false]
    rintro ⟨i, inRange, yes⟩
    exact inTable ((beq_iff_eq.mp (Bool.and_eq_true_iff.mp yes).1) ▸ List.mem_range.mp inRange)

/-- The fixed sweep consumes the formula table, with no external list indexed
by worlds. It makes exactly the same bitmap as the original full update. -/
theorem source_round (u : List Ty) (old : Nat) (distinct : u.Nodup)
    (domains : ∀ a b, Ty.arr a b ∈ u → a ∈ u) :
    run.eval (Nat.pair (controls (pack u) u.length old) (2^u.length*u.length)) =
      Part.some ((describes u).foldl (Slot.apply old) old) := by
  rw [sweep u old _ distinct domains (Nat.le_refl _)]
  apply congrArg Part.some
  apply Nat.eq_of_testBit_eq
  intro p
  rw [marks_by_fold, foundFlag, all_rows_read u distinct old p]
  rfl

#print axioms source_round
end D5.S0.Rewriting.P4SmallSweep
