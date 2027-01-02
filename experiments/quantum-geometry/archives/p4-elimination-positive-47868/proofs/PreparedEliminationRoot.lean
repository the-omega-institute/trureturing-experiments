import PremiseDiscovery
import ProofTermAST
import Join
import FormulaTableReads
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4PreparedEliminationRoot

open Nat.Partrec (Code)
open TypedSK (Ty Term HasType)
open TypedSKProofSearch (formulas Rule)
open TypedSKGoalCodec (encode)
open TypedSKCodec (encodeInput putTokens termTokens)
open TypedSKValueCodec (bitCode)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open private got from FormulaTableReads
open private numericUpdate ruleNumber from BitmapRoundCode
open private firstFrom from FirstMark
open private reportForPacket report_exact useReport use_exact from FirstRule
open private formulas_closed states from D5.S0.Rewriting.TypedSKProofSearch
open private discoveredEarlier from PremiseDiscovery
open private TermTable lookup recover from D5.S0.Rewriting.TypedSKProofEvidence
open private Scalar Scalar.code Scalar.correct fst snd sub sub_value lit
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

-- Prepared input is (ordered formula table, ((ordered context, fuel), rule)).
private def ordinal : Code :=
  .comp (Scalar.code (sub snd (lit 3))) .right

private def row (index : Code) : Code :=
  .comp .right (.comp P4FormulaTableReads.pick (.pair .left index))

private def types : Code :=
  .pair (.comp (.pair (Code.const 1) Code.id) (.pair (row ordinal) (row (Code.const 0))))
    (row ordinal)

private def hypFrame : Code :=
  .comp P4ProofTermFrames.variableFrame
    (.comp (.comp .right .right) P4ProofTermAST.hypothesis)

def payload : Code :=
  .comp (.comp P4ProofTermFrames.application
    (.pair (.comp hypFrame (.pair (.comp .left .left) .right))
      (.comp hypFrame (.pair (.comp .right .left) .right))))
    (.pair types (.comp .left .right))

def input (rows Γ : List Ty) (fuel number : Nat) : Nat :=
  Nat.pair (pack rows) (Nat.pair (Nat.pair (pack Γ) fuel) number)

def applicationTerm (Γ : List Ty) (domain goal : Ty) : Term :=
  .app (.var (Γ.idxOf (.arr domain goal))) (.var (Γ.idxOf domain))

private theorem selected_row (rows Γ : List Ty) (fuel j : Nat) (b : Ty) (index : Code)
    (selected : index.eval (input rows Γ fuel (j+3)) = Part.some j)
    (found : rows[j]? = some b) :
    (row index).eval (input rows Γ fuel (j+3)) = Part.some (ast b) := by
  simp only [input] at selected
  simp only [row, comp_eval, pair_eval, left_eval, input, Nat.unpair_pair, Part.bind_some,
    selected, Part.map_some, P4FormulaTableReads.pick_at, found, got, right_eval]

private theorem selected_type_pair (rows Γ : List Ty) (fuel j : Nat) (b a : Ty)
    (domain : rows[j]? = some b) (goal : rows[0]? = some a) :
    types.eval (input rows Γ fuel (j+3)) =
      Part.some (Nat.pair (ast (.arr b a)) (ast b)) := by
  have c : ordinal.eval (input rows Γ fuel (j+3)) = Part.some j := by
    simp [ordinal, comp_eval, right_eval, input, Scalar.correct, sub_value, snd, lit]
  have d := selected_row rows Γ fuel j b ordinal c domain
  have g : (row (Code.const 0)).eval (input rows Γ fuel (j+3)) = Part.some (ast a) := by
    simp only [row, comp_eval, pair_eval, left_eval, input, Nat.unpair_pair, Part.bind_some,
      Code.eval_const, Part.map_some, P4FormulaTableReads.pick_at, goal, got, right_eval]
  simp only [types, pair_eval, comp_eval, d, g, Part.bind_some, Part.map_some,
    Code.eval_const, Code.eval_id, ast]

private theorem hyp_frame (Γ : List Ty) (a : Ty) (fuel : Nat) (enough : Γ.length ≤ fuel)
    (present : a ∈ Γ) :
    hypFrame.eval (Nat.pair (ast a) (Nat.pair (pack Γ) fuel)) =
      Part.some (bitCode (putTokens (termTokens (.var (Γ.idxOf a))))) := by
  simp only [hypFrame, comp_eval, P4ProofTermAST.hypothesis_exact Γ a fuel enough, present,
    ite_true, Part.bind_some, right_eval, Nat.unpair_pair, P4ProofTermAST.term,
    P4ProofTermFrames.var_frame]

/-- Select the domain from the original rule number, find the two hypothesis
positions in original order, then emit their postfix application. -/
theorem payload_exact (rows Γ : List Ty) (fuel j : Nat) (b a : Ty)
    (domain : rows[j]? = some b) (goal : rows[0]? = some a) (enough : Γ.length ≤ fuel)
    (fn : Ty.arr b a ∈ Γ) (arg : b ∈ Γ) :
    payload.eval (input rows Γ fuel (j+3)) =
      Part.some (bitCode (putTokens (termTokens (applicationTerm Γ b a)))) := by
  have picked := selected_type_pair rows Γ fuel j b a domain goal
  simp only [input] at picked
  simp only [payload, comp_eval, pair_eval, picked,
    Part.bind_some, Part.map_some, input, Nat.unpair_pair, left_eval, right_eval,
    hyp_frame Γ _ fuel enough fn, hyp_frame Γ _ fuel enough arg, applicationTerm,
    P4ProofTermFrames.app_frame]

def contextual : Code :=
  .comp P4PositiveEndpoint.attach (.pair .left (.comp payload .right))

/-- Attach the already verified ordered context using the original raw input
and the original Join theorem. This is an unbounded Code.eval equation. -/
theorem contextual_exact (rows Γ : List Ty) (fuel j : Nat) (b a : Ty)
    (domain : rows[j]? = some b) (goal : rows[0]? = some a) (enough : Γ.length ≤ fuel)
    (fn : Ty.arr b a ∈ Γ) (arg : b ∈ Γ) :
    contextual.eval (Nat.pair (encode Γ a) (input rows Γ fuel (j+3))) =
      Part.some (bitCode (encodeInput Γ (applicationTerm Γ b a))) := by
  simp only [contextual, comp_eval, pair_eval, left_eval, right_eval, Nat.unpair_pair,
    payload_exact rows Γ fuel j b a domain goal enough fn arg, Part.bind_some, Part.map_some]
  exact P4PositiveEndpoint.full_frame _ _ _

theorem recover_application (rows Γ : List Ty) (table : TermTable) (a b : Ty) (f x : Term)
    (fn : lookup table (Γ, .arr b a) = some f) (arg : lookup table (Γ, b) = some x) :
    recover rows table ((Γ, a), .elim b) = some (.app f x) := by
  simp [recover, fn, arg]

def A := Ty.atom 0
def B := Ty.arr A A
def C := Ty.arr B A
def Γ := [B, C]
def rows := formulas Γ A
def root : Term := .app (.var 1) (.var 0)
def raw : Nat := 247804206491168184547999538510119737929423836
def marks : Nat := 2^5+2^7+2^10+2^11+2^12+2^15+2^17+2^18+2^19+2^21+2^22+2^23

theorem raw_request : encode Γ A = raw := by decide +kernel
theorem formula_order : rows = [A,B,C] := rfl
theorem coordinates :
    P4WorldIndices.mask rows Γ = 3 ∧ P4WorldIndices.world rows 3 = Γ ∧
    rows.idxOf A = 0 ∧ rows.idxOf B = 1 ∧ rows.idxOf C = 2 := by decide +kernel

theorem selected_rules :
    P4WorldIndices.numberedRule rows marks 3 A = some (.elim B) ∧
    ruleNumber rows (P4WorldIndices.numberedRule rows marks 3 A) = 4 ∧
    P4WorldIndices.numberedRule rows 0 3 B = some .hyp ∧
    P4WorldIndices.numberedRule rows 0 3 C = some .hyp := ⟨rfl, rfl, rfl, rfl⟩

private theorem unique : rows.Nodup := by decide +kernel

theorem round_facts :
    numericUpdate rows 0 = marks ∧
    marks.testBit 9 = false ∧ marks.testBit 10 = true ∧ marks.testBit 11 = true ∧
    (numericUpdate rows marks).testBit 9 = true := by
  have h := P4AddressCode.update_exact rows unique [] (by simp)
  have empty : P4WorldIndices.markedStates rows [] = 0 := rfl
  rw [empty] at h
  refine ⟨h.trans (by decide +kernel), rfl, rfl, rfl, ?_⟩
  unfold numericUpdate
  rw [P4AddressCode.all_rows_read rows unique]
  change (false || (P4WorldIndices.numberedRule rows marks 3 A).isSome) = true
  rw [selected_rules.1]
  rfl

theorem first_rows (fuel : Nat) :
    firstFrom rows 9 (fuel+2) 0 0 = Nat.pair 2 marks ∧
    firstFrom rows 10 (fuel+1) 0 0 = Nat.pair 1 0 ∧
    firstFrom rows 11 (fuel+1) 0 0 = Nat.pair 1 0 := by
  rcases round_facts with ⟨bitmap, root0, arg1, fn1, root2⟩
  have firstArg : (numericUpdate rows 0).testBit 10 = true := bitmap ▸ arg1
  have firstFn : (numericUpdate rows 0).testBit 11 = true := bitmap ▸ fn1
  constructor
  · rw [firstFrom, bitmap, root0]
    simp only [Bool.false_eq_true, ite_false]
    rw [firstFrom, root2]
    rfl
  · constructor
    · rw [firstFrom, firstArg]; rfl
    · rw [firstFrom, firstFn]; rfl

theorem original_recovery :
    recover rows [] ((Γ,B), .hyp) = some (.var 0) ∧
    recover rows [] ((Γ,C), .hyp) = some (.var 1) ∧
    recover rows [((Γ,C), .var 1), ((Γ,B), .var 0)] ((Γ,A), .elim B) = some root := by
  refine ⟨rfl, rfl, ?_⟩
  exact recover_application _ _ _ _ _ _ _ rfl rfl

theorem extracted_term : TypedSKProofEvidence.extractTerm Γ A = some root := rfl

theorem encoded_root :
    payload.eval (input rows Γ raw.unpair.1 4) =
        Part.some (bitCode (putTokens (termTokens root))) ∧
    contextual.eval (Nat.pair raw (input rows Γ raw.unpair.1 4)) = Part.some (bitCode (encodeInput Γ root)) ∧
    (encodeInput Γ root).length = 50 := by
  have domain : rows[1]? = some B := rfl
  have goal : rows[0]? = some A := rfl
  have enough : Γ.length ≤ raw.unpair.1 := by decide +kernel
  have fn : Ty.arr B A ∈ Γ := by decide +kernel
  have arg : B ∈ Γ := by decide +kernel
  have term : applicationTerm Γ B A = root := rfl
  refine ⟨?_, ?_, by decide +kernel⟩
  · rw [payload_exact rows Γ raw.unpair.1 1 B A domain goal enough fn arg, term]
  · rw [← raw_request]
    have exactFrame := contextual_exact rows Γ (encode Γ A).unpair.1 1 B A domain goal
      (by rw [raw_request]; exact enough) fn arg
    rwa [term] at exactFrame

/-- Input to the existing first-discovery reader. This is prepared data from
the original ordered table, with the original search world. -/
def selection : Nat := Nat.pair (pack rows) (Nat.pair rows.length 3)

theorem actual_selection :
    P4FirstRule.preparedReader.eval selection = Part.some (Nat.pair (Nat.pair 2 marks) 4) := by
  have width : 0 < rows.length := by decide +kernel
  have valid : 3 < 2 ^ rows.length := by decide +kernel
  have domains : ∀ a b, Ty.arr a b ∈ rows → a ∈ rows :=
    fun _ _ member => (formulas_closed Γ A member).1
  have report : reportForPacket.eval selection = Part.some (Nat.pair 2 marks) := by
    have original := report_exact Γ A
    change reportForPacket.eval
      (Nat.pair (pack rows) (Nat.pair rows.length (P4WorldIndices.mask rows Γ))) =
      Part.some (firstFrom rows (P4WorldIndices.mask rows Γ * rows.length + rows.idxOf A)
        (2^rows.length * rows.length) 0 0) at original
    rw [coordinates.1] at original
    change reportForPacket.eval selection = Part.some (firstFrom rows 9 24 0 0) at original
    exact original.trans (congrArg Part.some ((first_rows 22).1))
  have present : Nat.pair 2 marks ≠ 0 := by decide +kernel
  have first : rows[0] = A := rfl
  rw [P4FirstRule.preparedReader, comp_eval, pair_eval, report, Code.eval_id,
    Part.bind_some, Part.map_some, Part.bind_some, Scalar.correct]
  unfold selection
  rw [use_exact rows 3 _ width unique valid domains]
  simp only [present, ite_false, Nat.unpair_pair, first, selected_rules.2.1]

-- Input: (original raw, (original prepared selection, ordered context AST)).
-- The selected rule is produced internally, while the width comes from raw.
private def selectInput : Code :=
  .pair (.comp .left (.comp .left .right))
    (.pair (.pair (.comp .right .right) (.comp .left .left))
      (.comp .right (.comp P4FirstRule.preparedReader (.comp .left .right))))

def prepared : Nat := Nat.pair raw (Nat.pair selection (pack Γ))

private theorem prepared_left : prepared.unpair.1 = raw := by
  simp only [prepared, Nat.unpair_pair]

private theorem selects_input :
    selectInput.eval prepared = Part.some (input rows Γ raw.unpair.1 4) := by
  have picked := actual_selection
  simp only [selection] at picked
  simp only [selectInput, prepared, comp_eval, pair_eval, left_eval, right_eval,
    Nat.unpair_pair, Part.bind_some, Part.map_some, picked, selection, input]

def preparedFrame : Code := .comp contextual (.pair .left selectInput)

theorem prepared_frame :
    preparedFrame.eval prepared = Part.some (bitCode (encodeInput Γ root)) := by
  simp only [preparedFrame, comp_eval, pair_eval, selects_input, left_eval, Part.bind_some,
    Part.map_some, prepared_left]
  exact encoded_root.2.1

def positive : Code :=
  .comp P4PositiveEndpoint.endpoint (.pair .left (.comp payload selectInput))

/-- The original positive-wire theorem and L3 acceptance apply to the same
term. Its inner evidence is obtained by the original P2 extract theorem. -/
theorem positive_acceptance :
    ∃ e, TypedSKProofEvidence.extract Γ A = some (root, e) ∧
      positive.eval prepared = Part.some (TypedSKProofWire.encode Γ A root e) ∧
      TypedSKExecutableAcceptance.accept Γ root A e = .ok () := by
  have typed := TypedSKProofEvidence.extractTerm_typed Γ A root extracted_term
  have yes := (TypedSKProofSearch.search_iff_derives Γ A).mpr
    ((TypedSK.derives_iff Γ A).mpr ⟨root, (TypedSK.infer_iff Γ root A).mpr typed⟩)
  obtain ⟨⟨t, e⟩, found⟩ := (TypedSKProofEvidence.extract_iff_search Γ A).mpr yes
  have actual := P4Positive.extracted_term Γ A t e found
  have same := Option.some.inj (actual.symm.trans extracted_term)
  subst t
  refine ⟨e, found, ?_, (TypedSKProofEvidence.extract_valid Γ A root e found).1⟩
  simp only [positive, comp_eval, pair_eval, selects_input, Part.bind_some, encoded_root.1,
    left_eval, Part.map_some, prepared_left]
  have wire : P4PositiveEndpoint.endpoint.eval
      (Nat.pair (encode Γ A) (bitCode (putTokens (termTokens root)))) =
      Part.some (TypedSKProofWire.encode Γ A root e) :=
    (P4PositiveEndpoint.endpoint_exact Γ A root e found).1
  rwa [raw_request] at wire

-- Input: (original raw, (ordered formula table, (ordered context AST, report))).
-- The caller already has the report. No saturation pass is needed here.
private def takeReport : Code :=
  .pair (.comp .left .right)
    (.pair (.pair (.comp .left (.comp .right .right)) (.comp .left .left))
      (.comp .right (.comp .right (.comp .right .right))))

def fromReport : Code := .comp contextual (.pair .left takeReport)

def reportInput (raw : Nat) (rows Γ : List Ty) (report : Nat) : Nat :=
  Nat.pair raw (Nat.pair (pack rows) (Nat.pair (pack Γ) report))

theorem from_report_exact (rows Γ : List Ty) (r j : Nat) (b a : Ty)
    (domain : rows[j]? = some b) (goal : rows[0]? = some a)
    (enough : Γ.length ≤ (encode Γ a).unpair.1)
    (fn : Ty.arr b a ∈ Γ) (arg : b ∈ Γ) :
    fromReport.eval (reportInput (encode Γ a) rows Γ (Nat.pair r (j+3))) =
      Part.some (bitCode (encodeInput Γ (applicationTerm Γ b a))) := by
  simp only [fromReport, takeReport, reportInput, comp_eval, pair_eval, left_eval, right_eval,
    Part.bind_some, Part.map_some, Nat.unpair_pair]
  exact contextual_exact rows Γ _ j b a domain goal enough fn arg

theorem original_report_frame :
    fromReport.eval (reportInput raw rows Γ (Nat.pair (Nat.pair 2 marks) 4)) =
      Part.some (bitCode (encodeInput Γ root)) := by
  rw [← raw_request]
  have h := from_report_exact rows Γ (Nat.pair 2 marks) 1 B A rfl rfl
    (by rw [raw_request]; decide +kernel) (by decide +kernel) (by decide +kernel)
  exact h

/-- The legacy first-discovery packet would cross the object evaluator's
numerical limit if constructed again for this request. -/
theorem report_rescan_input_too_wide :
    2^4096 ≤ Nat.pair (Nat.pair (Nat.pair (Nat.pair (pack rows) rows.length)
      (2^rows.length * rows.length)) 9) 24 := by decide +kernel

theorem fixed_input_data :
    raw.unpair.1 = 75 ∧ marks = 15637664 ∧ Nat.pair (Nat.pair 2 marks) 4 =
    59798117134137131615447479306 := by decide +kernel

#print axioms payload_exact
#print axioms contextual_exact
#print axioms recover_application
#print axioms first_rows
#print axioms selected_rules
#print axioms original_recovery
#print axioms extracted_term
#print axioms encoded_root
#print axioms actual_selection
#print axioms prepared_frame
#print axioms positive_acceptance
#print axioms from_report_exact
#print axioms original_report_frame
#print axioms report_rescan_input_too_wide
#print axioms fixed_input_data
end D5.S0.Rewriting.P4PreparedEliminationRoot
