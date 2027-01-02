import PreparedEliminationRoot
import RawFrameExact
import AtomSingleTest
import GoalFieldGuarded
import TypeASTTableIndexed

set_option autoImplicit false
namespace D5.S0.Rewriting.P4OrderedASTTable

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (Bits encodeResult)
open TypedSKValueCodec (bitCode)
open Lax51Proofs.RamToTM (bitsValue)
open P4Radix.ImportWord (word limit convert convert_value)
open P4WideDigits (readAt read_at)
open TypeFieldAST (ast success)
open TypeFieldSequence (pack)
open P4PreparedEliminationRoot (A B C Γ rows raw)
open private Scalar Scalar.value Scalar.code Scalar.correct arg fst snd lit comp pair
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open private bitStep bitStep_value controlNum modeNum stackNum tagged typeResult Control Mode
  nextBit runBits accepted parse_exact finish finish_dead finish_live active wire from TypeFieldAST
open private bitsValue_bound from D5.S0.Rewriting.TypedSKValueCodec
open private bit_eq from WideDigits
open private bitsAt from RawFrameExact
open private powerAt power_at from GoalFieldGuarded
open private comp_value from CheckedCompact
open private pair_value from AbstractWalk
open private lessFlag lessFlag_value from PairBoundaryCode
open private branch from AtomSingleTest
open private push from GoalFrameSequenceFast
open private cons from TypeFieldSequence

private theorem branch_value (test onZero onPositive : Scalar) (n : Nat) :
    Scalar.value (branch test onZero onPositive) n =
      if Scalar.value test n = 0 then Scalar.value onZero n else Scalar.value onPositive n := rfl

private def env (bits : Bits) : Nat := Nat.pair bits.length (word 5 (bitsValue bits))
private def state (bits : Bits) (c : Option Control) : Nat :=
  Nat.pair (env bits) ((c.map tagged).getD 0)

-- Keep the original parser's tagged control. One conversion feeds fixed
-- bit projections, so no instantiated context holds a repeated quotient.
private def start : Scalar :=
  pair (pair fst (comp (convert 5) snd)) (lit 2)

private def tick (i : Nat) : Scalar :=
  let digit := comp (readAt 5 i) (comp snd fst)
  let live := branch (comp fst snd) (lit 0) (comp bitStep (pair digit (comp snd snd)))
  pair fst (branch (comp lessFlag (pair (lit i) (comp fst fst))) snd live)

private def scan (i : Nat) : Nat → Scalar
  | 0 => arg
  | n+1 => comp (scan (i+1) n) (tick i)

private def finishDigit : Scalar :=
  comp finish (comp (pair fst (pair (lit 0) snd)) snd)

private def widthGuard : Scalar := comp lessFlag (pair fst (lit 21))
private def valueGuard : Scalar := comp lessFlag (pair snd (comp (powerAt 5 0) fst))
private def fieldCode : Scalar :=
  branch widthGuard (lit 0)
    (branch valueGuard (lit 0) (comp finishDigit (comp (scan 0 20) start)))

private theorem oneBit (bits : Bits) (i : Nat) (c : Option Control)
    (within : i < bits.length) (room : bits.length ≤ 20) :
    Scalar.value (tick i) (state bits c) = state bits (c.bind fun k => nextBit k (bits.getD i false)) := by
  have pos : i < 2^5 := by norm_num; omega
  have digit (t : Nat) :
      Scalar.value (readAt 5 i) (word 5 (bitsValue bits)) = (bits.getD i false).toNat := by
    rw [word, read_at _ _ _ pos, bit_eq, bitsAt]
  cases c with
  | none =>
    simp [tick, state, env, comp, pair, fst, snd, lit, branch_value, lessFlag_value, within]
  | some c =>
    simp only [tick, state, env, comp, pair, fst, snd, lit, branch_value,
      lessFlag_value, Nat.unpair_pair, within, ite_true, Nat.one_ne_zero, ite_false,
      Option.map_some, Option.getD_some, Option.bind_some]
    rw [show (tagged c).unpair.1 = 1 by simp [tagged], ite_eq_right (by decide : (1:Nat) ≠ 0),
      show (tagged c).unpair.2 = controlNum c by simp [tagged], digit 0, bitStep_value]

private theorem noBit (bits : Bits) (i : Nat) (c : Option Control)
    (past : bits.length ≤ i) :
    Scalar.value (tick i) (state bits c) = state bits c := by
  simp [tick, state, env, comp, pair, fst, snd, lit, branch_value, lessFlag_value,
    Nat.not_lt.mpr past]

private def follow (c : Option Control) (bits : Bits) : Option Control :=
  c.bind fun k => runBits k bits

private theorem scan_segment (before chunk after : Bits) (c : Option Control)
    (room : (before ++ chunk ++ after).length ≤ 20) :
    Scalar.value (scan before.length chunk.length) (state (before ++ chunk ++ after) c) =
      state (before ++ chunk ++ after) (follow c chunk) := by
  induction chunk generalizing before c with
  | nil => cases c <;> rfl
  | cons b rest ih =>
    let all := before ++ (b :: rest) ++ after
    have first : all.getD before.length false = b := by
      unfold all List.getD
      rw [List.append_assoc, List.getElem?_append_right (Nat.le_refl _), Nat.sub_self]
      simp
    have within : before.length < all.length := by simp [all]
    simp only [List.length_cons, scan, comp]
    rw [oneBit all _ _ within room, first]
    have same : (before ++ [b]) ++ rest ++ after = all := by simp [all]
    have next := ih (before ++ [b]) (c.bind fun k => nextBit k b) (by simpa only [same] using room)
    simp only [same, List.length_append, List.length_singleton] at next
    rw [next]
    congr 1
    cases c <;> rfl

private theorem scan_outside (bits : Bits) (startIndex n : Nat) (c : Option Control)
    (past : bits.length ≤ startIndex) :
    Scalar.value (scan startIndex n) (state bits c) = state bits c := by
  induction n generalizing startIndex with
  | zero => rfl
  | succ n ih =>
    simp only [scan, comp, noBit _ _ _ past]
    exact ih _ (by omega)

private theorem scan_append (i a b n : Nat) :
    Scalar.value (scan i (a+b)) n =
      Scalar.value (scan (i+a) b) (Scalar.value (scan i a) n) := by
  induction a generalizing i n with
  | zero => simp [scan, arg]
  | succ a ih =>
    have sum : a+1+b = a+b+1 := by omega
    simp only [sum, scan, comp, ih, show i+1+a = i+(a+1) by omega]

private theorem finish_digit (bits : Bits) (c : Option Control) :
    Scalar.value finishDigit (state bits c) = typeResult (c.bind accepted) := by
  cases c with
  | none => simpa [finishDigit, state, comp, pair, fst, snd, lit, typeResult,
      show Nat.pair 0 0 = 0 from rfl] using finish_dead
  | some c =>
    simpa [finishDigit, state, comp, fst, snd, pair, lit, tagged, active,
      wire, bitCode, bitsValue, show Nat.pair 0 0 = 0 from rfl] using finish_live c 0

theorem field_exact (t : Ty) (room : (encodeResult (.accepted t)).length ≤ 20) :
    (Scalar.code fieldCode).eval (bitCode (encodeResult (.accepted t))) = Part.some (success t) := by
  let bits := encodeResult (.accepted t)
  let initial : Control := (Mode.start, [])
  have lengthBound : bits.length ≤ 20 := room
  have w : bits.length < 21 := by omega
  have fit := bitsValue_bound bits
  have digit : bitsValue bits < limit 5 := fit.trans_le
    (Nat.pow_le_pow_right (by decide : (0:Nat) < 2) (show bits.length ≤ 2^5 from by norm_num; omega))
  have pow : bits.length < 0 + 2^5 := by norm_num; omega
  have begin : Scalar.value start (bitCode bits) = state bits (some initial) := by
    simp [start, state, env, comp, pair, fst, snd, lit, bitCode, convert_value _ _ digit,
      initial, tagged, controlNum, modeNum, stackNum]
    rfl
  have powValue := power_at 5 0 bits.length (Nat.zero_le _) pow
  have valid : Scalar.value fieldCode (bitCode bits) =
      Scalar.value finishDigit (Scalar.value (scan 0 20) (Scalar.value start (bitCode bits))) := by
    simp only [fieldCode, widthGuard, valueGuard, branch_value, comp, pair, fst, snd, lit,
      bitCode, Nat.unpair_pair, lessFlag_value, w, powValue, fit, ite_true, Nat.one_ne_zero, ite_false]
  have scanned := scan_segment [] bits [] (some initial) (by simpa using room)
  simp only [List.nil_append, List.append_nil, List.length_nil] at scanned
  have total : 20 = bits.length + (20-bits.length) := by omega
  have consumed := scan_append 0 bits.length (20-bits.length) (state bits (some initial))
  rw [← total, Nat.zero_add, scanned, scan_outside _ _ _ _ (Nat.le_refl _)] at consumed
  have acceptedField := (parse_exact bits t).mpr rfl
  change (runBits initial bits).bind accepted = some t at acceptedField
  rw [Scalar.correct, valid, begin, consumed, finish_digit]
  simp [follow, acceptedField, typeResult]

-- The input is only the observed field stack. By popping in reverse, the
-- target and both assumptions retain their original positions in the AST list.
private def popFields : Scalar :=
  let p := P4PairPredecessor.fast
  let two := comp (pair fst (comp p snd)) p
  comp (pair fst (comp two snd)) p

private def decodeFields : Code :=
  let decoder := Scalar.code fieldCode
  .pair (.comp decoder .left)
    (.comp (.pair (.comp decoder .left) (.comp (.pair (.comp decoder .left) .right) .right)) .right)

private def tailGuard : Scalar := comp snd (comp snd snd)
private def cField : Scalar := fst
private def bField : Scalar := comp fst snd
private def aField : Scalar := comp fst (comp snd snd)

private def assembleFields : Scalar :=
  let prepend := fun (value tail : Scalar) => pair (lit 1) (pair (comp snd value) tail)
  let values := prepend aField (prepend bField (prepend cField (lit 0)))
  let live := fun (field : Scalar) (read : Scalar) => branch (comp fst field) (lit 0) read
  branch tailGuard (live cField (live bField (live aField values))) (lit 0)

private def orderedFields : Code :=
  .comp (Scalar.code assembleFields) (.comp decodeFields (Scalar.code popFields))

private def bitsOf (t : Ty) : Bits := encodeResult (.accepted t)
def observed : Nat := 310699703917355132077877845

theorem observed_input : observed = GoalFrameSequenceFast.pack ([A,B,C].map bitsOf) := by
  decide +kernel

private def rawTriple : Nat :=
  Nat.pair (bitCode (bitsOf C))
    (Nat.pair (bitCode (bitsOf B)) (Nat.pair (bitCode (bitsOf A)) 0))

private def astTriple : Nat :=
  Nat.pair (success C) (Nat.pair (success B) (Nat.pair (success A) 0))

private theorem pop_exact :
    (Scalar.code popFields).eval observed = Part.some rawTriple := by
  have rawShape : observed =
      push (push (push 0 (bitsOf A)) (bitsOf B)) (bitsOf C) := by
    rw [observed_input]
    rfl
  rw [Scalar.correct]
  simp only [rawShape, popFields, comp_value, pair_value, fst, snd, push,
    P4PairPredecessor.fast_value, Nat.add_sub_cancel, Nat.unpair_pair, rawTriple]

private theorem decoded_exact :
    decodeFields.eval rawTriple = Part.some astTriple := by
  have ca := field_exact C (by decide +kernel)
  have ba := field_exact B (by decide +kernel)
  have aa := field_exact A (by decide +kernel)
  simp only [decodeFields, rawTriple, astTriple, bitsOf, comp_eval, pair_eval, left_eval, right_eval,
    Nat.unpair_pair, Part.bind_some, Part.map_some, ca, ba, aa]

private theorem assembled_exact :
    (Scalar.code assembleFields).eval astTriple = Part.some (pack [A,B,C]) := by
  rw [Scalar.correct]
  simp only [assembleFields, astTriple, branch_value, tailGuard, cField, bField, aField,
    comp_value, fst, snd, lit, success, Nat.unpair_pair, ite_true, Nat.one_ne_zero, ite_false,
    pair_value, pack, cons]

private theorem stack_exact :
    orderedFields.eval observed = Part.some (pack [A,B,C]) := by
  rw [orderedFields, comp_eval, comp_eval, pop_exact, Part.bind_some,
    decoded_exact, Part.bind_some, assembled_exact]

-- Reuse the actual forest/first-occurrence table producer. Nine is a node
-- budget for this local stage, not an externally supplied number of formulas.
def produce : Code :=
  .comp (.pair (.comp TypeASTTableIndexed.table (.pair .id (Code.const 9)))
    (.comp .right .right)) orderedFields

theorem original_fields_table :
    produce.eval observed = Part.some (Nat.pair (pack rows) (pack Γ)) := by
  simp only [produce, comp_eval, pair_eval, stack_exact, Part.bind_some, Part.map_some,
    Code.eval_id, Code.eval_const, right_eval]
  have budget : (TypeASTTableIndexed.forest [A,B,C]).length ≤ 9 := by decide +kernel
  rw [TypeASTTableIndexed.table_exact [A,B,C] 9 budget, Part.bind_some]
  simp only [pack, cons, Nat.unpair_pair]
  rfl

#print axioms field_exact
#print axioms observed_input
#print axioms original_fields_table
end D5.S0.Rewriting.P4OrderedASTTable
