import EvalLaws
import TypeASTTableIndexed
import FormulaContextMask
import BitmapRoundCode
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FormulaDimensions

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypeFieldSequence (pack)
open TypedSKGoalCodec (encode)
open P4WorldIndices (mask)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd
  comp pair repeatStep dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private cons from TypeFieldSequence
open TypeASTTableIndexed (forest)
open private type_width field_width context_width from TypeASTTableIndexed
open private field contextFields from D5.S0.Rewriting.TypedSKGoalCodec
open TypedSKCodec (encodeResult)
open TypedSKValueCodec (bitCode)
open private powerOfTwo power_value multiply from BitmapRoundCode

private def widthState (rows : List Ty) (count : Nat) : Nat := Nat.pair (pack rows) count
private def listTail : Scalar := comp snd (comp snd arg)
private def widthStep : Scalar := dispatch fst arg (pair (comp listTail fst) (comp inc snd))
private def width : Scalar :=
  comp snd (comp (repeatStep widthStep) (pair (pair fst (lit 0)) snd))

private theorem length_nil (count bound : Nat) :
    ((Scalar.value widthStep)^[bound]) (widthState [] count) = widthState [] count := by
  induction bound with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih]
    simp [widthStep, dispatch_value, fst, widthState, pack, arg]

private theorem length_cons (a : Ty) (rest : List Ty) (count : Nat) :
    Scalar.value widthStep (widthState (a :: rest) count) = widthState rest (count+1) := by
  have live := TypeFieldSequence.pack_nonempty a rest
  simp only [widthStep, dispatch_value, widthState, fst, Nat.unpair_pair, live, ite_false]
  simp [pair, comp, listTail, snd, arg, inc, pack, cons]

private theorem length_value (rows : List Ty) (count fuel : Nat) (enough : rows.length ≤ fuel) :
    ((Scalar.value widthStep)^[fuel]) (widthState rows count) = widthState [] (count+rows.length) := by
  induction rows generalizing fuel count with
  | nil => simpa using length_nil count fuel
  | cons a rest ih =>
    cases fuel with
    | zero => simp at enough
    | succ k =>
      rw [Function.iterate_succ_apply, length_cons, ih _ _ (by simpa using enough)]
      simp [Nat.add_comm, Nat.add_left_comm]

private theorem width_value (rows : List Ty) (bound : Nat) (enough : rows.length ≤ bound) :
    Scalar.value width (Nat.pair (pack rows) bound) = rows.length := by
  simp only [width, comp, repeatStep, pair, fst, snd, Nat.unpair_pair, lit]
  change (widthState _ _ |> (Scalar.value widthStep)^[bound]).unpair.2 = _
  rw [length_value rows 0 bound enough]
  simp [widthState]

def formulaWidth : Code := Scalar.code width

theorem formula_width (rows : List Ty) (bound : Nat) (enough : rows.length ≤ bound) :
    formulaWidth.eval (Nat.pair (pack rows) bound) = Part.some rows.length :=
  (Scalar.correct width _).trans (congrArg Part.some (width_value rows bound enough))

private def requestedWidth : Code := .comp formulaWidth (.pair TypeASTTableIndexed.reader .left)

/-- The original request contains a field width. That width suffices for a
walk over every retained formula. -/
theorem requested_width (Γ : List Ty) (goal : Ty)
    (enough : (TypedSKProofSearch.formulas Γ goal).length ≤ (encode Γ goal).unpair.1) :
    requestedWidth.eval (encode Γ goal) = Part.some (TypedSKProofSearch.formulas Γ goal).length := by
  rw [requestedWidth, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, TypeASTTableIndexed.reader_formulas, Roadmap45.EvalLaws.firstProjection]
  simp only [Part.map_some, Part.bind_some]
  exact formula_width _ _ enough

private def card : Scalar := comp multiply (pair powerOfTwo arg)

private theorem card_value (n : Nat) : Scalar.value card n = 2^n * n := by
  simp [card, comp, pair, power_value, arg, multiply, Nat.unpair_pair]

def dimensions : Code := .comp (Scalar.code (pair arg card)) requestedWidth

theorem requested_dimensions (Γ : List Ty) (goal : Ty)
    (enough : (TypedSKProofSearch.formulas Γ goal).length ≤ (encode Γ goal).unpair.1) :
    let n := (TypedSKProofSearch.formulas Γ goal).length
    dimensions.eval (encode Γ goal) = Part.some (Nat.pair n (2^n * n)) := by
  rw [dimensions, Roadmap45.EvalLaws.composition, requested_width Γ goal enough, Part.bind_some]
  exact (Scalar.correct (pair arg card) _).trans (congrArg Part.some (by simp [pair, arg, card_value]))

private theorem dedup_length (xs acc : List Ty) :
    (List.eraseDupsBy.loop (· == ·) xs acc).length ≤ xs.length + acc.length := by
  induction xs generalizing acc with
  | nil => simp [List.eraseDupsBy.loop]
  | cons a rest ih =>
    rw [List.eraseDupsBy.loop]
    split
    · have old := ih acc; simp only [List.length_cons]; omega
    · have fresh := ih (a :: acc); simp only [List.length_cons] at fresh ⊢; omega

open private subformulas from D5.S0.Rewriting.TypedSKProofSearch

private theorem formula_bound (Γ : List Ty) (goal : Ty) :
    (TypedSKProofSearch.formulas Γ goal).length ≤ (encode Γ goal).unpair.1 := by
  have all : (forest (goal :: Γ)).length ≤ (encode Γ goal).unpair.1 := by
    have root := type_width goal
    have rest := context_width Γ
    have frame := field_width (encodeResult (.accepted goal)) (contextFields Γ)
    change (subformulas goal ++ forest Γ).length ≤
      (bitCode (field (encodeResult (.accepted goal)) (contextFields Γ))).unpair.1
    simp only [List.length_append, bitCode, Nat.unpair_pair]
    omega
  exact (show (TypedSKProofSearch.formulas Γ goal).length ≤ (forest (goal :: Γ)).length from by
    simpa only [TypedSKProofSearch.formulas, forest, List.eraseDups, List.eraseDupsBy, List.length_nil, Nat.add_zero]
      using dedup_length (forest (goal :: Γ)) []).trans all

theorem original_dimensions (Γ : List Ty) (goal : Ty) :
    let n := (TypedSKProofSearch.formulas Γ goal).length
    dimensions.eval (encode Γ goal) = Part.some (Nat.pair n (2^n * n)) :=
  requested_dimensions Γ goal (formula_bound Γ goal)

#print axioms original_dimensions
#print axioms requested_dimensions

end D5.S0.Rewriting.P4FormulaDimensions
