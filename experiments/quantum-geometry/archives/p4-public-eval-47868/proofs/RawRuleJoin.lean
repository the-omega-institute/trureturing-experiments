import EvalLaws
import RuleRowProducer
import CompactRule
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4RawRuleJoin

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKGoalCodec (encode)
open TypedSKProofSearch (formulas)
open TypeFieldSequence (pack)
open P4CompactRowRead (wire)
open P4WorldIndices (numberedRule)
open private formulas_closed from D5.S0.Rewriting.TypedSKProofSearch
open private deduplicated from WorldIndices
open private ruleNumber from BitmapRoundCode
open private ordered request from CompactRule
open private requestArgs from RuleRowProducer
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg fst snd comp pair lit sub sub_value dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode

-- Prepared consumer input is (row,(formula ordinal,(world,old marks))).
private def index : Scalar := comp fst snd
private def wCoord : Scalar := comp fst (comp snd snd)
private def old : Scalar := comp snd (comp snd snd)
private def dimensions : Scalar := comp fst (comp fst fst)
private def goalBit : Scalar := sub (sub dimensions (lit 1)) index
private def packRequest : Scalar :=
  pair (pair wCoord goalBit) (pair old fst)

private def fromRow : Scalar := dispatch fst (lit 0) (comp ordered packRequest)

private theorem wire_present (rows : List Ty) (target : Ty) : wire rows target ≠ 0 := by
  intro zero
  have header := congrArg (fun n : Nat => n.unpair.1.unpair.2) zero
  simp [wire] at header

private theorem from_row (rows : List Ty) (target : Ty) (i w marks : Nat) :
    (Scalar.code fromRow).eval (Nat.pair (wire rows target) (Nat.pair i (Nat.pair w marks))) =
      P4CompactRule.nextRule.eval (request w (rows.length - 1 - i) marks (wire rows target)) := by
  rw [Scalar.correct, P4CompactRule.nextRule, Scalar.correct]
  simp only [fromRow, dispatch_value, fst, Nat.unpair_pair, wire_present, ite_false]
  simp [comp, packRequest,
    request, pair, wCoord, old, goalBit, dimensions, index, sub_value, fst, snd, lit, wire]

private theorem from_missing (i w marks : Nat) :
    (Scalar.code fromRow).eval (Nat.pair 0 (Nat.pair i (Nat.pair w marks))) = Part.some 0 := by
  rw [Scalar.correct]
  simp [fromRow, dispatch_value, fst, lit]

private def joined (rowProducer ordinal : Code) : Code :=
  .comp (Scalar.code fromRow) (.pair (.comp rowProducer .left)
    (.pair (.comp ordinal .left) .right))

/-- Input is (((tagged table, ordinal), visit budget),(world, old marks)).
The producer derives row width and uses the original zero-based ordinal. -/
def fromTable : Code :=
  joined P4RuleRowProducer.fromTable (.comp .right .left)

/-- Input is ((original frame, ordinal),(world, old marks)).
No formula count, world bit position, or packed row is supplied. -/
def reader : Code := joined P4RuleRowProducer.reader .right

theorem table_exact (rows : List Ty) (i fuel w marks : Nat)
    (enough : rows.length ≤ fuel) (found : i < rows.length) (distinct : rows.Nodup)
    (world : w < 2 ^ rows.length)
    (domains : ∀ l r, Ty.arr l r ∈ rows → l ∈ rows) :
    fromTable.eval (Nat.pair (Nat.pair (Nat.pair (pack rows) i) fuel) (Nat.pair w marks)) =
      Part.some (ruleNumber rows (numberedRule rows marks w rows[i])) := by
  simp only [fromTable, joined, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair,
    P4RuleRowProducer.table_exact _ _ _ enough, Part.bind_some, Part.map_some,
    List.getElem?_eq_getElem found, Option.map_some, Option.getD_some]
  rw [from_row]
  have inTable : rows[i] ∈ rows := List.getElem_mem found
  have domainPresent : ∀ l r, rows[i] = Ty.arr l r → l ∈ rows :=
    fun l r h => domains l r (h ▸ inTable)
  simpa only [distinct.idxOf_getElem i found] using
    P4CompactRule.source_rule rows w marks rows[i] distinct world inTable domainPresent

theorem table_missing (rows : List Ty) (i fuel w marks : Nat)
    (enough : rows.length ≤ fuel) (missing : rows.length ≤ i) :
    fromTable.eval (Nat.pair (Nat.pair (Nat.pair (pack rows) i) fuel) (Nat.pair w marks)) =
      Part.some 0 := by
  simp only [fromTable, joined, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair,
    P4RuleRowProducer.table_exact _ _ _ enough, Part.bind_some, Part.map_some,
    List.getElem?_eq_none missing, Option.map_none, Option.getD_none, from_missing]

/-- The same rule number as the original old-bitmap execution on every
original request and every valid world and formula ordinal. -/
theorem original_exact (Γ : List Ty) (goal : Ty) (i w marks : Nat)
    (found : i < (formulas Γ goal).length) (world : w < 2 ^ (formulas Γ goal).length) :
    reader.eval (Nat.pair (Nat.pair (encode Γ goal) i) (Nat.pair w marks)) =
      Part.some (ruleNumber (formulas Γ goal)
        (numberedRule (formulas Γ goal) marks w (formulas Γ goal)[i])) := by
  have unique : (formulas Γ goal).Nodup := deduplicated _
  simp only [reader, joined, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair,
    P4RuleRowProducer.original_exact, Part.bind_some, Part.map_some,
    List.getElem?_eq_getElem found, Option.map_some, Option.getD_some]
  rw [from_row]
  have inTable : (formulas Γ goal)[i] ∈ formulas Γ goal := List.getElem_mem found
  have domainPresent : ∀ l r, (formulas Γ goal)[i] = Ty.arr l r → l ∈ formulas Γ goal :=
    fun _ _ h => (formulas_closed Γ goal (h ▸ inTable)).1
  simpa only [unique.idxOf_getElem i found] using
    P4CompactRule.source_rule (formulas Γ goal) w marks (formulas Γ goal)[i]
      unique world inTable domainPresent

/-- Missing formula ordinals return zero, irrespective of the old marks. -/
theorem original_missing (Γ : List Ty) (goal : Ty) (i w marks : Nat)
    (missing : (formulas Γ goal).length ≤ i) :
    reader.eval (Nat.pair (Nat.pair (encode Γ goal) i) (Nat.pair w marks)) =
      Part.some 0 := by
  simp only [reader, joined, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair,
    P4RuleRowProducer.original_exact, Part.bind_some, Part.map_some,
    List.getElem?_eq_none missing, Option.map_none, Option.getD_none, from_missing]

/-- A raw frame rejected by exact formula-table ingress cannot supply a
rule, even if its supplied world or old marks would enable a premise. -/
theorem rejected_table (raw i w marks : Nat)
    (rejected : TypeASTTableIndexed.reader.eval raw = Part.some 0) :
    reader.eval (Nat.pair (Nat.pair raw i) (Nat.pair w marks)) = Part.some 0 := by
  have wireAbsent : P4RuleRowProducer.reader.eval (Nat.pair raw i) = Part.some 0 := by
    have empty := P4RuleRowProducer.table_exact [] i raw.unpair.1 (Nat.zero_le _)
    simp only [P4RuleRowProducer.reader, requestArgs, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection,
      Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair, rejected, Part.bind_some, Part.map_some]
    exact empty
  simp only [reader, joined, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection, Nat.unpair_pair,
    wireAbsent, Part.bind_some, Part.map_some, from_missing]

#print axioms table_exact
#print axioms original_exact
#print axioms original_missing
#print axioms rejected_table
end D5.S0.Rewriting.P4RawRuleJoin
