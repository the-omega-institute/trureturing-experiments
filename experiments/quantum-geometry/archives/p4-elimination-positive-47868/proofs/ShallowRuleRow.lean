import ShallowOrdinal
import FormulaDimensions
import RawFormulaReader
import CompactRowRead
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4ShallowRuleRow

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4CompactFields (packed)
open P4FactoredRules (row)
open P4CompactRowRead (wire)
open private cons from TypeFieldSequence
open private ranked from FactoredRules
open private scalar from ShallowOrdinal
open private got from FormulaTableReads
open private formula_bound from FormulaDimensions
open private powerOfTwo power_value multiply from BitmapRoundCode
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit inc fst snd comp pair
  dispatch dispatch_value repeatStep add add_value comp_eval pair_eval left_eval right_eval
  from D5.S0.Rewriting.TypedSKRunCode

private def arrow : Scalar := pair (lit 1) arg

/-- The executable constructor agrees with the AST representation of
the actual TypedSK implication constructor. -/
theorem arrow_exact (a b : Ty) :
    (Scalar.code arrow).eval (Nat.pair (ast a) (ast b)) = Part.some (ast (.arr a b)) := by
  rw [Scalar.correct]
  rfl

-- Keep the table at the outer pair and the traversal suffix directly below it.
-- Packing the complete table inside the loop state would square it repeatedly.
private def cursor (rows rest : List Ty) (goal : Ty) (data weight : Nat) : Nat :=
  Nat.pair (pack rows) (Nat.pair (pack rest)
    (Nat.pair (ast goal) (Nat.pair rows.length (Nat.pair data weight))))

private def tailState : Scalar := comp snd snd
private def remaining : Scalar := comp fst snd
private def current : Scalar := comp fst (comp snd remaining)
private def next : Scalar := comp snd (comp snd remaining)
private def table : Scalar := fst
private def target : Scalar := comp fst tailState
private def countAndPayload : Scalar := comp snd tailState
private def width : Scalar := comp fst countAndPayload
private def radix : Scalar := comp powerOfTwo width
private def payloadState : Scalar := comp snd countAndPayload
private def data : Scalar := comp fst payloadState
private def weight : Scalar := comp snd payloadState

private def rank (needle : Scalar) : Scalar := comp scalar (pair table (pair needle width))
private def ordinal : Scalar := rank (comp arrow (pair current target))

-- All stored digits have the parent consumer's little-endian order.
private def advance : Scalar :=
  dispatch remaining arg <|
    pair table (pair next (pair target (pair width (pair
      (add data (comp multiply (pair weight ordinal)))
      (comp multiply (pair weight radix))))))

private theorem advance_empty (rows : List Ty) (goal : Ty) (acc pow : Nat) :
    Scalar.value advance (cursor rows [] goal acc pow) = cursor rows [] goal acc pow := by
  simp [advance, cursor, remaining, comp, fst, snd, pack, dispatch_value, arg]

private theorem advance_cons (rows rest : List Ty) (goal domain : Ty) (acc pow : Nat) :
    Scalar.value advance (cursor rows (domain :: rest) goal acc pow) =
      cursor rows rest goal (acc + pow * ranked rows (.arr domain goal)) (pow * 2 ^ rows.length) := by
  have live : Nat.pair 1 (Nat.pair (ast domain) (pack rest)) ≠ 0 :=
    TypeFieldSequence.pack_nonempty domain rest
  have exactOrdinal : Scalar.value ordinal (cursor rows (domain :: rest) goal acc pow) =
      ranked rows (.arr domain goal) := by
    simp only [ordinal, rank, arrow, cursor, current, target, table, width, tailState, remaining, countAndPayload,
      pack, cons, Nat.unpair_pair, comp, pair, fst, snd, lit, arg]
    exact P4ShallowOrdinal.rank_value rows (.arr domain goal) _ le_rfl
  have ord := exactOrdinal
  simp only [cursor, pack, cons] at ord
  simp [advance, dispatch_value, cursor, pack, cons, live, add_value, data, next, weight,
    radix, tailState, remaining, target, table, width, countAndPayload, payloadState,
    power_value, comp, pair, fst, snd, multiply, ord]

private theorem scan (rows rest : List Ty) (goal : Ty) (acc pow fuel : Nat)
    (enough : rest.length ≤ fuel) :
    Scalar.value data (((Scalar.value advance)^[fuel]) (cursor rows rest goal acc pow)) =
      acc + pow * packed rows.length (rest.map (fun a => ranked rows (.arr a goal))) := by
  induction rest generalizing acc pow fuel with
  | nil =>
    rw [Function.iterate_fixed (advance_empty _ _ _ _)]
    simp [data, payloadState, countAndPayload, tailState, comp, fst, snd, cursor, packed]
  | cons domain rest ih =>
    cases fuel with
    | zero => simp at enough
    | succ k =>
      rw [Function.iterate_succ_apply, advance_cons, ih _ _ _ (by simpa using enough)]
      simp only [List.map_cons, packed, Nat.mul_add, Nat.mul_assoc, Nat.add_assoc]

-- Input is the actual table paired with the target AST and the actual count.
private def initial : Scalar :=
  pair fst (pair fst (pair (comp fst snd) (pair (comp snd snd) (pair (lit 0) (lit 1)))))

private def fixedScan (step : Scalar) : Nat → Scalar
  | 0 => arg
  | n+1 => comp step (fixedScan step n)

private theorem fixed_value (step : Scalar) (k x : Nat) :
    Scalar.value (fixedScan step k) x = (Scalar.value step)^[k] x := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [fixedScan, comp]
    rw [ih, Function.iterate_succ_apply']

open private lessFlag lessFlag_value from PairBoundaryCode

private def countInput : Scalar := comp snd snd
private def fitsFixed : Scalar := comp lessFlag (pair countInput (lit 9))

private def run : Scalar :=
  comp data (dispatch fitsFixed
    (comp (repeatStep advance) (pair initial countInput))
    (comp (fixedScan advance 8) initial))

private theorem run_value (rows : List Ty) (goal : Ty) :
    Scalar.value run (Nat.pair (pack rows) (Nat.pair (ast goal) rows.length)) =
      packed rows.length (rows.map (fun a => ranked rows (.arr a goal))) := by
  simp only [run, comp, dispatch_value, fitsFixed, countInput, initial, pair, fst, snd, lit,
    Nat.unpair_pair, lessFlag_value, repeatStep, fixed_value]
  change Scalar.value data
    (if (if rows.length < 9 then 1 else 0) = 0 then
      (Scalar.value advance)^[rows.length] (cursor rows rows goal 0 1) else
      (Scalar.value advance)^[8] (cursor rows rows goal 0 1)) = _
  by_cases room : rows.length < 9
  · simp only [room, ite_true, Nat.one_ne_zero, ite_false]
    simpa using scan rows rows goal 0 1 8 (by omega)
  · simp only [room, ite_false, ite_true]
    simpa using scan rows rows goal 0 1 rows.length le_rfl

private def selected : Scalar := comp fst snd
private def selectedTag : Scalar := comp fst selected
private def selectedBranch : Scalar := comp snd selected
private def goalWidth : Scalar := comp snd snd
private def forChild (child : Scalar) : Scalar :=
  comp scalar (pair fst (pair child goalWidth))
private def intro : Scalar :=
  dispatch selectedTag (lit 0) (pair
    (forChild (comp fst selectedBranch)) (forChild (comp snd selectedBranch)))

private theorem intro_value (rows : List Ty) (goal : Ty) :
    Scalar.value intro (Nat.pair (pack rows) (Nat.pair (ast goal) rows.length)) =
      (match goal with
      | .atom _ => Nat.pair 0 0
      | .arr a b => Nat.pair (ranked rows a) (ranked rows b)) := by
  cases goal with
  | atom n =>
    simp only [intro, dispatch_value, selectedTag, selected, comp, fst, snd, lit, ast,
      Nat.unpair_pair, ite_true]
    decide
  | arr a b =>
    simp only [intro, dispatch_value, selectedTag, selectedBranch, selected, goalWidth,
      forChild, comp, fst, snd, pair, ast, Nat.unpair_pair, Nat.one_ne_zero, ite_false]
    rw [P4ShallowOrdinal.rank_value _ _ _ le_rfl, P4ShallowOrdinal.rank_value _ _ _ le_rfl]

private def payload : Scalar :=
  let base := comp powerOfTwo goalWidth
  add (comp fst intro) (comp multiply (pair
    (add (comp snd intro) (comp multiply (pair run base))) base))

private def produce : Scalar :=
  pair (pair goalWidth (comp inc (comp inc goalWidth))) payload

private theorem produce_value (rows : List Ty) (goal : Ty) :
    Scalar.value produce (Nat.pair (pack rows) (Nat.pair (ast goal) rows.length)) =
      wire rows goal := by
  cases goal <;>
    simp [produce, payload, add_value, pair, inc, comp, fst, snd, goalWidth, multiply,
      intro_value, run_value, power_value, wire, row, packed, Nat.mul_comm]

-- Input is (table,(tagged selected AST,count)); zero means no row.
private def finish : Scalar :=
  dispatch selected (lit 0) (comp produce (pair fst (pair selectedBranch goalWidth)))

private theorem finish_value (rows : List Ty) (goal : Option Ty) :
    Scalar.value finish (Nat.pair (pack rows) (Nat.pair (got goal) rows.length)) =
      (goal.map (wire rows)).getD 0 := by
  cases goal with
  | none => simp [finish, dispatch_value, selected, fst, snd, comp, lit, got]
  | some a =>
    have present : Nat.pair 1 (ast a) ≠ 0 := by
      intro h
      have impossible := congrArg (fun n => n.unpair.1) h
      simp at impossible
    simp only [finish, dispatch_value, selectedBranch, selected, goalWidth, comp, fst,
      snd, pair, got, Nat.unpair_pair, present, ite_false, Option.map_some, Option.getD_some]
    exact produce_value rows a

-- Input is ((tagged ordered table,index),visit budget).
private def prepare : Code :=
  .pair (.comp .left .left) (.pair (.comp P4FormulaTableReads.pick .left)
    (.comp P4FormulaDimensions.formulaWidth (.pair (.comp .left .left) .right)))

def fromTable : Code := .comp (Scalar.code finish) prepare

/-- Exact CompactRowRead.wire on every well-formed table, including
repetitions, empty tables and missing rows. Fuel only bounds the table count. -/
theorem table_exact (rows : List Ty) (index fuel : Nat) (enough : rows.length ≤ fuel) :
    fromTable.eval (Nat.pair (Nat.pair (pack rows) index) fuel) =
      Part.some ((rows[index]?.map (wire rows)).getD 0) := by
  simp only [fromTable, prepare, comp_eval, pair_eval, left_eval, right_eval, Nat.unpair_pair,
    P4FormulaTableReads.pick_at, P4FormulaDimensions.formula_width _ _ enough,
    Part.bind_some, Part.map_some]
  rw [Scalar.correct, finish_value]

private def requestArgs : Code :=
  .pair (.pair (.comp P4RawFormulaReader.reader .left) .right) (.comp .left .left)

/-- Input is the original raw GoalCodec frame paired with a zero-based
formula index. The producer returns the exact counted row or zero. -/
def reader : Code := .comp fromTable requestArgs

theorem original_exact (Γ : List Ty) (goal : Ty) (index : Nat) :
    reader.eval (Nat.pair (TypedSKGoalCodec.encode Γ goal) index) =
      Part.some (((TypedSKProofSearch.formulas Γ goal)[index]?.map
        (wire (TypedSKProofSearch.formulas Γ goal))).getD 0) := by
  simp only [reader, requestArgs, comp_eval, pair_eval, left_eval, right_eval,
    Nat.unpair_pair, P4RawFormulaReader.reader_formulas, Part.bind_some, Part.map_some]
  exact table_exact _ _ _ (formula_bound Γ goal)

/-- Composition with the existing object consumer reads the real row
column on the original frame. Both out-of-range cases give zero. -/
def readCell : Code :=
  .comp P4CompactRowRead.read (.pair (.comp reader .left) .right)

theorem cell_original (Γ : List Ty) (goal : Ty) (index column : Nat) :
    readCell.eval (Nat.pair (Nat.pair (TypedSKGoalCodec.encode Γ goal) index) column) =
      Part.some ((TypedSKProofSearch.formulas Γ goal)[index]?.elim 0
        (fun t => (((row (TypedSKProofSearch.formulas Γ goal) t)[column]?.map (· + 1)).getD 0))) := by
  simp only [readCell, comp_eval, pair_eval, left_eval, right_eval, Nat.unpair_pair,
    original_exact, Part.bind_some, Part.map_some]
  cases (TypedSKProofSearch.formulas Γ goal)[index]? with
  | none =>
    have absent := P4CompactRowRead.reads 0 0 0 column
    rw [show Nat.pair (Nat.pair 0 0) 0 = 0 by decide] at absent
    simpa using absent
  | some t => exact P4CompactRowRead.reads_row _ t column

#print axioms arrow_exact
#print axioms table_exact
#print axioms original_exact
#print axioms cell_original
end D5.S0.Rewriting.P4ShallowRuleRow


