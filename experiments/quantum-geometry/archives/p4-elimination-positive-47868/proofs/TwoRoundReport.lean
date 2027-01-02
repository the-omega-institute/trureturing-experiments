import PreparedEliminationRoot
import ShallowRuleJoin
import FormulaContextMask
import WideNumeral
import UnifiedDispatch
import AtomSingleTest

set_option autoImplicit false
namespace D5.S0.Rewriting.P4TwoRoundReport

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKProofSearch (formulas)
open TypeFieldSequence (pack)
open P4Radix.ImportWord (word limit)
open P4PreparedEliminationRoot (A B C Γ rows raw marks)
open private Scalar Scalar.value Scalar.code Scalar.correct arg fst snd lit comp pair
  add add_value comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open private getBit bit_value ruleNumber numericUpdate from BitmapRoundCode
open private select select_negative select_positive from UnifiedDispatch
open private branch from AtomSingleTest
open private deduplicated from WorldIndices
open private formulas_closed from D5.S0.Rewriting.TypedSKProofSearch

private theorem branch_value (test onZero onPositive : Scalar) (n : Nat) :
    Scalar.value (branch test onZero onPositive) n =
      if Scalar.value test n = 0 then Scalar.value onZero n else Scalar.value onPositive n := rfl

-- With three formulas, round zero only enables hypothesis rules. The
-- physical digit positions below are world-major, in the original order.
private def hypDigit (i : Nat) : Scalar :=
  if i < 24 then comp getBit (pair (lit (i / 3)) (lit (2 - i % 3))) else lit 0

private def initialDigit (i : Nat) : Nat :=
  if i < 24 then ((i / 3).testBit (2 - i % 3)).toNat else 0

private theorem digit_value (i input : Nat) :
    Scalar.value (hypDigit i) input = initialDigit i := by
  by_cases present : i < 24
  · simp only [hypDigit, initialDigit, present, ite_true, comp, pair, lit, bit_value]
    cases (i / 3).testBit (2 - i % 3) <;> rfl
  · simp [hypDigit, initialDigit, present, lit]

private def bitTree (start : Nat) : Nat → Scalar
  | 0 => hypDigit start
  | d+1 => pair (bitTree start d) (bitTree (start + 2^d) d)

private theorem tree_value (d start n : Nat) :
    Scalar.value (bitTree start d) n =
      P4Radix.Digits.block d (fun i => initialDigit (start + i)) := by
  induction d generalizing start with
  | zero => simp [bitTree, P4Radix.Digits.block, digit_value]
  | succ d ih =>
    simp only [bitTree, P4Radix.Digits.block, pair, ih, Nat.add_assoc]

private def initialBitmap : Scalar := comp (P4WideNumeral.assemble 5) (bitTree 0 5)

theorem bitmap_is_original (input : Nat) :
    Scalar.value initialBitmap input = numericUpdate rows 0 := by
  have shape : P4Radix.Digits.block 5 initialDigit = word 5 marks := by decide +kernel
  have fits : marks < limit 5 := by decide +kernel
  have tree : Scalar.value (bitTree 0 5) input = word 5 marks := by
    simpa only [tree_value, Nat.zero_add] using shape
  simp only [initialBitmap, comp, tree, P4WideNumeral.assemble_value _ _ fits]
  exact P4PreparedEliminationRoot.round_facts.1.symm

private def reverseBits : Scalar :=
  let lo := comp getBit (pair arg (lit 0))
  let mid := comp getBit (pair arg (lit 1))
  let hi := comp getBit (pair arg (lit 2))
  let twiceLo := add lo lo
  add (add twiceLo twiceLo) (add (add mid mid) hi)

def relativeMarks (w : Nat) : Nat :=
  4 * (w.testBit 0).toNat + 2 * (w.testBit 1).toNat + (w.testBit 2).toNat

theorem relative_exact (w : Nat) : Scalar.value reverseBits w = relativeMarks w := by
  simp only [reverseBits, comp, pair, lit, arg, id_eq, add_value, bit_value, relativeMarks]
  cases w.testBit 0 <;> cases w.testBit 1 <;> cases w.testBit 2 <;> decide

-- Input is (original ordered table, projected original world).
-- Use the same selector in the empty world, with only the three marks of
-- the original world, ordered by formula ordinal.
private def relativeRule : Code :=
  .comp P4ShallowRuleJoin.fromTable
    (.pair (.pair (.pair .left .zero) (Code.const 3))
      (.pair .zero (.comp (Scalar.code reverseBits) .right)))

theorem local_rule (u : List Ty) (w : Nat) (len : u.length = 3) (unique : u.Nodup)
    (domains : ∀ a b, Ty.arr a b ∈ u → a ∈ u) :
    relativeRule.eval (Nat.pair (pack u) w) =
      Part.some (ruleNumber u (P4WorldIndices.numberedRule u (relativeMarks w) 0
        (u[0]'(by omega)))) := by
  simp only [relativeRule, comp_eval, pair_eval, left_eval, right_eval, Nat.unpair_pair,
    Code.eval_const, Part.bind_some, Part.map_some, Scalar.correct, relative_exact]
  rw [show Code.zero.eval (Nat.pair (pack u) w) = Part.some 0 from rfl]
  simp only [Part.bind_some, Part.map_some]
  exact P4ShallowRuleJoin.table_exact u 0 3 0 (relativeMarks w) (by omega) (by omega)
    unique (Nat.two_pow_pos _) domains

private def finishReport : Scalar := branch arg (lit 0) (pair (pair (lit 2) initialBitmap) arg)
private theorem finish_value (number : Nat) (found : number ≠ 0) :
    Scalar.value finishReport number = Nat.pair (Nat.pair 2 (numericUpdate rows 0)) number := by
  simp only [finishReport, branch_value, arg, id_eq, found, ite_false, pair, lit, bitmap_is_original]

private def second : Code := .comp (Scalar.code finishReport) relativeRule

private def hyp : Scalar := comp getBit (pair arg (lit 2))
def fromWorld : Code :=
  .comp (select (Code.const (Nat.pair (Nat.pair 1 0) 1)) second)
    (.pair Code.id (.comp (Scalar.code hyp) .right))

-- Input is (ordered formula table, (ordered context AST, actual raw)).
-- The formula bound is three. The context traversal uses the original
-- declaration in the request, and the world mask is computed by the object.
def input (u context : List Ty) (request : Nat) : Nat :=
  Nat.pair (pack u) (Nat.pair (pack context) request)

private def worldArgs : Code :=
  .pair .left (.pair (.pair (.comp .left .right) (.comp .left (.comp .right .right))) (Code.const 3))

private def worldOf : Code := .comp P4FormulaContextMask.projectMask worldArgs

def produce : Code := .comp fromWorld (.pair .left worldOf)

theorem world_exact (u context : List Ty) (request : Nat)
    (len : u.length ≤ 3) (enough : context.length ≤ request.unpair.1) :
    worldOf.eval (input u context request) = Part.some (P4WorldIndices.mask u context) := by
  simp only [worldOf, worldArgs, input, comp_eval, pair_eval, left_eval, right_eval,
    Nat.unpair_pair, Code.eval_const, Part.bind_some, Part.map_some]
  exact P4FormulaContextMask.project_exact u context request.unpair.1 3 enough len

private theorem local_original :
    relativeRule.eval (Nat.pair (pack rows) 3) =
      Part.some (ruleNumber rows (P4WorldIndices.numberedRule rows (numericUpdate rows 0) 3 A)) := by
  have len : rows.length = 3 := rfl
  have unique : rows.Nodup := by decide +kernel
  have domains : ∀ a b, Ty.arr a b ∈ rows → a ∈ rows :=
    fun _ _ member => (formulas_closed Γ A member).1
  rw [local_rule rows 3 len unique domains, P4PreparedEliminationRoot.round_facts.1,
    P4PreparedEliminationRoot.selected_rules.2.1]
  have root : rows[0] = A := rfl
  rw [root]
  apply congrArg Part.some
  decide +kernel

theorem original_report :
    produce.eval (input rows Γ raw) =
      Part.some (Nat.pair (Nat.pair 2 (numericUpdate rows 0))
        (ruleNumber rows (P4WorldIndices.numberedRule rows (numericUpdate rows 0)
          (P4WorldIndices.mask rows Γ) A))) := by
  have len : rows.length ≤ 3 := by decide +kernel
  have enough : Γ.length ≤ raw.unpair.1 := by decide +kernel
  have projected := world_exact rows Γ raw len enough
  rw [P4PreparedEliminationRoot.coordinates.1] at projected ⊢
  simp only [produce, comp_eval, pair_eval, left_eval, projected, Part.bind_some, Part.map_some]
  have handoff : (Nat.pair (input rows Γ raw).unpair.1 3) = Nat.pair (pack rows) 3 := by
    simp only [input, Nat.unpair_pair]
  rw [handoff]
  have notHyp : (Scalar.code hyp).eval 3 = Part.some 0 := by
    rw [Scalar.correct]
    simp only [hyp, comp, pair, lit, arg, id_eq, bit_value]
    rfl
  simp only [fromWorld, comp_eval, pair_eval, right_eval, Nat.unpair_pair, Code.eval_id,
    notHyp, Part.bind_some, Part.map_some]
  have found : ruleNumber rows (P4WorldIndices.numberedRule rows (numericUpdate rows 0) 3 A) ≠ 0 := by
    rw [P4PreparedEliminationRoot.round_facts.1, P4PreparedEliminationRoot.selected_rules.2.1]
    decide
  rw [select_negative, second, comp_eval, local_original, Part.bind_some, Scalar.correct, finish_value _ found]

theorem donor_agreement :
    produce.eval (input rows Γ raw) = P4FirstRule.preparedReader.eval P4PreparedEliminationRoot.selection := by
  rw [original_report, P4PreparedEliminationRoot.actual_selection,
    P4PreparedEliminationRoot.coordinates.1, P4PreparedEliminationRoot.round_facts.1,
    P4PreparedEliminationRoot.selected_rules.2.1]

theorem numeric_report :
    produce.eval (input rows Γ raw) = Part.some 59798117134137131615447479306 := by
  rw [original_report, P4PreparedEliminationRoot.coordinates.1,
    P4PreparedEliminationRoot.round_facts.1, P4PreparedEliminationRoot.selected_rules.2.1]
  rfl

#print axioms bitmap_is_original
#print axioms world_exact
#print axioms original_report
#print axioms donor_agreement
#print axioms numeric_report
end D5.S0.Rewriting.P4TwoRoundReport
