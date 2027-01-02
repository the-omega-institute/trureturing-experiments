import EvalLaws
import FormulaOrdinal
import FormulaDimensions
import TypeASTTableIndexed
import CompactRowRead
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4RuleRowProducer

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4CompactFields (packed)
open P4FactoredRules (row)
open P4CompactRowRead (wire)
open private cons from TypeFieldSequence
open private ranked from FactoredRules
open private scalar from FormulaOrdinal
open private got from FormulaTableReads
open private formula_bound from FormulaDimensions
open private powerOfTwo power_value multiply from BitmapRoundCode
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit inc fst snd comp pair
  dispatch dispatch_value repeatStep add add_value
  from D5.S0.Rewriting.TypedSKRunCode

private def arrow : Scalar := pair (lit 1) arg

/-- The executable constructor agrees with the AST representation of
the actual TypedSK implication constructor. -/
theorem arrow_exact (a b : Ty) :
    (Scalar.code arrow).eval (Nat.pair (ast a) (ast b)) = Part.some (ast (.arr a b)) := by
  rw [Scalar.correct]
  rfl

private def environment (rows : List Ty) (goal : Ty) : Nat :=
  Nat.pair (pack rows) (Nat.pair (ast goal) (Nat.pair rows.length (2 ^ rows.length)))

private def cursor (rows rest : List Ty) (goal : Ty) (data weight : Nat) : Nat :=
  Nat.pair (pack rest) (Nat.pair (environment rows goal) (Nat.pair data weight))

private def env : Scalar := comp fst snd
private def current : Scalar := comp fst (comp snd fst)
private def next : Scalar := comp snd (comp snd fst)
private def table : Scalar := comp fst env
private def target : Scalar := comp fst (comp snd env)
private def width : Scalar := comp fst (comp snd (comp snd env))
private def radix : Scalar := comp snd (comp snd (comp snd env))
private def data : Scalar := comp fst (comp snd snd)
private def weight : Scalar := comp snd (comp snd snd)

private def rank (needle : Scalar) : Scalar := comp scalar (pair needle (pair table width))
private def ordinal : Scalar := rank (comp arrow (pair current target))

-- All stored digits have the parent consumer's little-endian order.
private def advance : Scalar :=
  dispatch fst arg <|
    pair next (pair env (pair
      (add data (comp multiply (pair weight ordinal)))
      (comp multiply (pair weight radix))))

private theorem advance_empty (rows : List Ty) (goal : Ty) (acc pow : Nat) :
    Scalar.value advance (cursor rows [] goal acc pow) = cursor rows [] goal acc pow := by
  simp [advance, cursor, fst, pack, dispatch_value, arg]

private theorem advance_cons (rows rest : List Ty) (goal domain : Ty) (acc pow : Nat) :
    Scalar.value advance (cursor rows (domain :: rest) goal acc pow) =
      cursor rows rest goal (acc + pow * ranked rows (.arr domain goal)) (pow * 2 ^ rows.length) := by
  have live : Nat.pair 1 (Nat.pair (ast domain) (pack rest)) ≠ 0 :=
    TypeFieldSequence.pack_nonempty domain rest
  have exactOrdinal : Scalar.value ordinal (cursor rows (domain :: rest) goal acc pow) =
      ranked rows (.arr domain goal) := by
    simp only [ordinal, rank, arrow, cursor, environment, current, target, table, width, env,
      pack, cons, Nat.unpair_pair, comp, pair, fst, snd, lit, arg]
    exact P4FormulaOrdinal.rank_value rows (.arr domain goal) _ le_rfl
  have ord := exactOrdinal
  simp only [cursor, pack, cons, environment] at ord
  simp [advance, dispatch_value, cursor, pack, cons, live, add_value, data, next, env, weight,
    radix, environment, comp, pair, fst, snd, multiply, ord]

private theorem scan (rows rest : List Ty) (goal : Ty) (acc pow fuel : Nat)
    (enough : rest.length ≤ fuel) :
    Scalar.value data (((Scalar.value advance)^[fuel]) (cursor rows rest goal acc pow)) =
      acc + pow * packed rows.length (rest.map (fun a => ranked rows (.arr a goal))) := by
  induction rest generalizing acc pow fuel with
  | nil =>
    rw [Function.iterate_fixed (advance_empty _ _ _ _)]
    simp [data, comp, fst, snd, cursor, packed]
  | cons domain rest ih =>
    cases fuel with
    | zero => simp at enough
    | succ k =>
      rw [Function.iterate_succ_apply, advance_cons, ih _ _ _ (by simpa using enough)]
      simp only [List.map_cons, packed, Nat.mul_add, Nat.mul_assoc, Nat.add_assoc]

-- Input is the actual table paired with the target AST and the actual count.
private def initialEnv : Scalar :=
  pair fst (pair (comp fst snd) (pair (comp snd snd) (comp powerOfTwo (comp snd snd))))

private def run : Scalar :=
  let initial := pair fst (pair initialEnv (pair (lit 0) (lit 1)))
  comp data (comp (repeatStep advance) (pair initial (comp snd snd)))

private theorem run_value (rows : List Ty) (goal : Ty) :
    Scalar.value run (Nat.pair (pack rows) (Nat.pair (ast goal) rows.length)) =
      packed rows.length (rows.map (fun a => ranked rows (.arr a goal))) := by
  simp only [run, initialEnv, comp, pair, fst, snd, lit, repeatStep, power_value, Nat.unpair_pair]
  change Scalar.value data (((Scalar.value advance)^[rows.length]) (cursor rows rows goal 0 1)) = _
  simpa using scan rows rows goal 0 1 rows.length le_rfl

private def selected : Scalar := comp fst snd
private def selectedTag : Scalar := comp fst selected
private def selectedBranch : Scalar := comp snd selected
private def goalWidth : Scalar := comp snd snd
private def forChild (child : Scalar) : Scalar :=
  comp scalar (pair child (pair fst goalWidth))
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
    rw [P4FormulaOrdinal.rank_value _ _ _ le_rfl, P4FormulaOrdinal.rank_value _ _ _ le_rfl]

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
  simp only [fromTable, prepare, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair,
    P4FormulaTableReads.pick_at, P4FormulaDimensions.formula_width _ _ enough,
    Part.bind_some, Part.map_some]
  rw [Scalar.correct, finish_value]

private def requestArgs : Code :=
  .pair (.pair (.comp TypeASTTableIndexed.reader .left) .right) (.comp .left .left)

/-- Input is the original raw GoalCodec frame paired with a zero-based
formula index. The producer returns the exact counted row or zero. -/
def reader : Code := .comp fromTable requestArgs

theorem original_exact (Γ : List Ty) (goal : Ty) (index : Nat) :
    reader.eval (Nat.pair (TypedSKGoalCodec.encode Γ goal) index) =
      Part.some (((TypedSKProofSearch.formulas Γ goal)[index]?.map
        (wire (TypedSKProofSearch.formulas Γ goal))).getD 0) := by
  simp only [reader, requestArgs, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection,
    Nat.unpair_pair, TypeASTTableIndexed.reader_formulas, Part.bind_some, Part.map_some]
  exact table_exact _ _ _ (formula_bound Γ goal)

/-- Composition with the existing object consumer reads the real row
column on the original frame. Both out-of-range cases give zero. -/
def readCell : Code :=
  .comp P4CompactRowRead.read (.pair (.comp reader .left) .right)

theorem cell_original (Γ : List Ty) (goal : Ty) (index column : Nat) :
    readCell.eval (Nat.pair (Nat.pair (TypedSKGoalCodec.encode Γ goal) index) column) =
      Part.some ((TypedSKProofSearch.formulas Γ goal)[index]?.elim 0
        (fun t => (((row (TypedSKProofSearch.formulas Γ goal) t)[column]?.map (· + 1)).getD 0))) := by
  simp only [readCell, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair,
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
end D5.S0.Rewriting.P4RuleRowProducer
