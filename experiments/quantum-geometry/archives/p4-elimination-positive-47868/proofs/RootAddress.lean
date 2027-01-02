import FormulaDimensions
import FormulaTableReads
import ReaderEquivalence
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4RootAddress

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKProofSearch (formulas project)
open TypeFieldSequence (pack)
open TypedSKGoalCodec (encode)
open TypeASTTableIndexed (forest table table_exact)
open P4WorldIndices (mask decode_mask mask_fits state_reads_original)
open P4FormulaDimensions (formulaWidth formula_width)
open P4FormulaContextMask (projectMask project_exact)
open private field contextFields from D5.S0.Rewriting.TypedSKGoalCodec
open private subformulas states state_count from D5.S0.Rewriting.TypedSKProofSearch
open private cons from TypeFieldSequence
open private context_width from TypeFieldSequenceShell
open private context_width from TypeASTTableIndexed
open private formula_bound card card_value from FormulaDimensions
open private field_width type_width from TypeASTTableIndexed
open private multiply from BitmapRoundCode
open private got readSourceScalar from FormulaTableReads
open private Scalar Scalar.value Scalar.code Scalar.correct
  fst snd comp pair comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open TypedSKValueCodec (bitCode)
open TypedSKCodec (encodeResult)

private theorem formulas_cons (Γ : List Ty) (goal : Ty) :
    ∃ tail, formulas Γ goal = goal :: tail := by
  cases goal with
  | atom n =>
    simp only [formulas, List.flatMap_cons, subformulas, List.singleton_append, List.eraseDups_cons]
    exact ⟨_, rfl⟩
  | arr a b =>
    simp only [formulas, List.flatMap_cons, subformulas, List.cons_append, List.eraseDups_cons]
    exact ⟨_, rfl⟩

theorem first_formula (Γ : List Ty) (goal : Ty) : (formulas Γ goal)[0]? = some goal := by
  obtain ⟨tail, first⟩ := formulas_cons Γ goal
  simp [first]

theorem goal_index (Γ : List Ty) (goal : Ty) : (formulas Γ goal).idxOf goal = 0 := by
  obtain ⟨tail, first⟩ := formulas_cons Γ goal
  simp [first]

theorem first_object_read (Γ : List Ty) (goal : Ty) :
    P4FormulaTableReads.readSource.eval (Nat.pair (encode Γ goal) 0) =
      Part.some (TypeFieldAST.success goal) := by
  simpa [readSourceScalar, first_formula, got, TypeFieldAST.success] using
    P4FormulaTableReads.reads_original Γ goal 0

theorem raw_loop_bounds (Γ : List Ty) (goal : Ty) :
    Γ.length ≤ (encode Γ goal).unpair.1 ∧
      (formulas Γ goal).length ≤ (encode Γ goal).unpair.1 := by
  refine ⟨?_, formula_bound Γ goal⟩
  have rest : Γ.length ≤ (contextFields Γ).length := context_width Γ
  have frame := field_width (encodeResult (.accepted goal)) (contextFields Γ)
  change Γ.length ≤
    (bitCode (field (encodeResult (.accepted goal)) (contextFields Γ))).unpair.1
  simp only [bitCode, Nat.unpair_pair]
  omega

/-- A preparsed packet is the ordered AST list paired with the original
frame width. The initial AST is the goal, so both projections of its tail
give the actual context. The last two copies of width bound the loops. -/
private def withFormulas : Code := .pair table Code.id

private def originalWidth : Scalar := comp snd snd
private def contextTail : Scalar := comp snd (comp snd (comp fst snd))

private def dimensionsArg : Scalar := pair fst originalWidth

private def maskArg : Scalar :=
  pair fst (pair (pair contextTail originalWidth) originalWidth)

private def measure : Code :=
  .pair (.comp formulaWidth (Scalar.code dimensionsArg)) (.comp projectMask (Scalar.code maskArg))

-- The first column is the requested formula by goal_index.
private def assemble : Scalar :=
  pair (pair fst (comp card fst)) (comp multiply (pair snd fst))

/-- Return ((formula count, total state count), root address). -/
def fromFields : Code := .comp (Scalar.code assemble) (.comp measure withFormulas)

private def outcome (Γ : List Ty) (goal : Ty) : Nat :=
  let u := formulas Γ goal
  let m := u.length
  Nat.pair (Nat.pair m (2 ^ m * m)) (mask u Γ * m + u.idxOf goal)

theorem fields_exact (Γ : List Ty) (goal : Ty) (width : Nat)
    (nodes : (forest (goal :: Γ)).length ≤ width)
    (context : Γ.length ≤ width) (formulae : (formulas Γ goal).length ≤ width) :
    fromFields.eval (Nat.pair (pack (goal :: Γ)) width) = Part.some (outcome Γ goal) := by
  rw [fromFields, comp_eval, comp_eval, withFormulas, pair_eval, table_exact _ _ nodes, Code.eval_id]
  simp only [Part.bind_some, Part.map_some]
  rw [measure, pair_eval, comp_eval, comp_eval, Scalar.correct dimensionsArg, Scalar.correct maskArg]
  simp only [dimensionsArg, maskArg, originalWidth, contextTail, pair, comp, fst, snd, Nat.unpair_pair,
    Part.bind_some, pack, cons]
  rw [show (forest (goal :: Γ)).eraseDups = formulas Γ goal from rfl]
  rw [formula_width _ _ formulae, project_exact _ _ _ _ context formulae]
  simp only [Part.bind_some, Part.map_some]
  rw [Scalar.correct]
  simp [assemble, pair, comp, fst, snd, card_value, multiply, outcome, goal_index, Nat.unpair_pair]

private def fromRequest (decode : Code) : Code := .comp fromFields (.pair decode .left)

def reader : Code := fromRequest TypeFieldSequence.reader

/-- Drop-in faster ingress with the same meaning on every numeric input. -/
def fastReader : Code := fromRequest TypeFieldSequenceShell.reader

theorem fast_same (input : Nat) : fastReader.eval input = reader.eval input := by
  simp only [fastReader, reader, fromRequest, comp_eval, pair_eval, P4ReaderEquivalence.sequence_eval]

theorem original_exact (Γ : List Ty) (goal : Ty) :
    reader.eval (encode Γ goal) =
      Part.some (Nat.pair (Nat.pair (formulas Γ goal).length
        ((formulas Γ goal).length * 2 ^ (formulas Γ goal).length))
        (mask (formulas Γ goal) Γ * (formulas Γ goal).length + (formulas Γ goal).idxOf goal)) := by
  rw [reader, fromRequest, comp_eval, pair_eval, TypeFieldSequence.reader_goal, left_eval]
  simp only [Part.bind_some, Part.map_some]
  have bound := raw_loop_bounds Γ goal
  have forestWidth (ctx : List Ty) : (forest ctx).length ≤ (contextFields ctx).length := context_width ctx
  have nodes : (forest (goal :: Γ)).length ≤ (encode Γ goal).unpair.1 := by
    have root := type_width goal
    have rest := forestWidth Γ
    have frame := field_width (encodeResult (.accepted goal)) (contextFields Γ)
    change (subformulas goal ++ forest Γ).length ≤
      (bitCode (field (encodeResult (.accepted goal)) (contextFields Γ))).unpair.1
    simp only [List.length_append, bitCode, Nat.unpair_pair]
    omega
  rw [fields_exact _ _ _ nodes bound.1 bound.2]
  simp [outcome, Nat.mul_comm (2 ^ (formulas Γ goal).length)]

/-- First output coordinate agrees with the separately verified dimension reader. -/
theorem dimensions_exact (Γ : List Ty) (goal : Ty) :
    (.comp .left reader : Code).eval (encode Γ goal) =
      P4FormulaDimensions.dimensions.eval (encode Γ goal) := by
  rw [comp_eval, original_exact, P4FormulaDimensions.original_dimensions]
  simp [Part.bind_some, left_eval, Nat.mul_comm]

def rootOnly : Code := .comp .right fastReader

theorem root_exact (Γ : List Ty) (goal : Ty) :
    rootOnly.eval (encode Γ goal) = Part.some
      (mask (formulas Γ goal) Γ * (formulas Γ goal).length + (formulas Γ goal).idxOf goal) := by
  rw [rootOnly, comp_eval, fast_same, original_exact, Part.bind_some, right_eval, Nat.unpair_pair]

/-- At this precise address the actual P1 state table contains the compressed
root context and the original goal. -/
theorem root_state (Γ : List Ty) (goal : Ty) :
    let u := formulas Γ goal
    let address := mask u Γ * u.length + u.idxOf goal
    ∃ h : address < (states u).length, (states u)[address] = (project u Γ, goal) := by
  let u := formulas Γ goal
  obtain ⟨tail, first⟩ := formulas_cons Γ goal
  have positive : 0 < u.length := by simp [u, first]
  have atZero : u.get ⟨0, positive⟩ = goal := by simp [u, first]
  obtain ⟨found, actual⟩ := state_reads_original u (mask u Γ) ⟨0, positive⟩ (mask_fits u Γ)
  change ∃ h : mask u Γ * u.length + u.idxOf goal < (states u).length,
    (states u)[mask u Γ * u.length + u.idxOf goal] = _
  rw [show u.idxOf goal = 0 from goal_index Γ goal]
  exact ⟨found, by simpa only [decode_mask, atZero] using actual⟩

theorem root_below_limit (Γ : List Ty) (goal : Ty) :
    let u := formulas Γ goal
    mask u Γ * u.length + u.idxOf goal < u.length * 2 ^ u.length := by
  obtain ⟨bound, _⟩ := root_state Γ goal
  simpa only [state_count, Nat.mul_comm (2 ^ (formulas Γ goal).length)] using bound

#print axioms first_formula
#print axioms original_exact
#print axioms root_exact
#print axioms root_state
#print axioms root_below_limit

end D5.S0.Rewriting.P4RootAddress
