import EvalLaws
import SharedSaturationIngress
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FirstMark
open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKProofSearch (formulas)
open TypedSKGoalCodec (encode)
open P4WorldIndices (mask)
open TypeFieldSequence (pack)
open private carry iterate round_step from CompactSaturation
open private getBit bit_value numericUpdate from BitmapRoundCode
open private rootPosition size stateCount from SharedSaturationIngress
open private formulas_closed from D5.S0.Rewriting.TypedSKProofSearch
open private deduplicated from WorldIndices
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit inc fst snd comp pair repeatStep dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode

private def scanState (pos state round report : Nat) : Nat :=
  Nat.pair pos (Nat.pair state (Nat.pair round report))

private def oneState : Scalar := comp fst snd
private def roundReport : Scalar := comp snd snd
private def report : Scalar := comp snd roundReport
private def roundNew : Scalar := comp inc (comp fst roundReport)
private def after : Scalar := comp iterate oneState
private def newBit : Scalar := comp getBit (pair (comp snd after) fst)
private def answer : Scalar := pair roundNew (comp snd oneState)
private def writeReport : Scalar := dispatch newBit (lit 0) answer
private def active : Scalar := pair fst (pair after (pair roundNew writeReport))
private def step : Scalar := dispatch report active arg

private def firstFrom (u : List Ty) (pos : Nat) : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | fuel+1, marks, r =>
    let updated := numericUpdate u marks
    if updated.testBit pos then Nat.pair (r+1) marks
    else firstFrom u pos fuel updated (r+1)

private theorem positive_report (r marks : Nat) : Nat.pair (r+1) marks ≠ 0 := by
  intro z
  have contradiction := congrArg (fun v : Nat => v.unpair.1) z
  simp at contradiction

private theorem next_exact (u : List Ty) (pos marks r : Nat) (unique : u.Nodup)
    (children : ∀ a b, Ty.arr a b ∈ u → a ∈ u) :
    Scalar.value step (scanState pos (carry (pack u) u.length (2^u.length*u.length) marks) r 0) =
      scanState pos (carry (pack u) u.length (2^u.length*u.length) (numericUpdate u marks))
        (r+1) (if (numericUpdate u marks).testBit pos then Nat.pair (r+1) marks else 0) := by
  have update := round_step u marks unique children
  let x := scanState pos (carry (pack u) u.length (2^u.length*u.length) marks) r 0
  have a : Scalar.value after x = carry (pack u) u.length (2^u.length*u.length) (numericUpdate u marks) := by
    simp only [after, comp, oneState, fst, snd, x, scanState, Nat.unpair_pair]
    exact update
  have b : Scalar.value newBit x = if (numericUpdate u marks).testBit pos then 1 else 0 := by
    have ax := a
    dsimp only [x, scanState, carry] at ax
    simp only [newBit, comp, pair, bit_value, x, scanState, fst, snd, Nat.unpair_pair, ax, carry]
  have c : Scalar.value writeReport x =
      if (numericUpdate u marks).testBit pos then Nat.pair (r+1) marks else 0 := by
    simp only [writeReport, dispatch_value, b]
    cases (numericUpdate u marks).testBit pos <;>
      simp [lit, answer, roundNew, roundReport, comp, pair, fst, snd, oneState, inc, x, scanState, carry]
  have zeroReport : Scalar.value report x = 0 := by
    simp [report, roundReport, comp, snd, x, scanState]
  change Scalar.value step x = _
  simp only [step, dispatch_value, zeroReport, ite_true, active, pair, a, c]
  simp [x, roundNew, roundReport, comp, fst, snd, inc, scanState]

private theorem stopped (pos packet r found fuel : Nat) (present : found ≠ 0) :
    ((Scalar.value step)^[fuel]) (scanState pos packet r found) =
      scanState pos packet r found := by
  induction fuel with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih]
    simp [step, dispatch_value, report, roundReport, comp, snd, scanState, present, arg]

private theorem first_exact (u : List Ty) (pos fuel marks r : Nat) (unique : u.Nodup)
    (children : ∀ a b, Ty.arr a b ∈ u → a ∈ u) :
    Scalar.value report
      (((Scalar.value step)^[fuel]) (scanState pos (carry (pack u) u.length (2^u.length*u.length) marks) r 0)) =
      firstFrom u pos fuel marks r := by
  induction fuel generalizing marks r with
  | zero => simp [firstFrom, report, roundReport, scanState, comp, snd]
  | succ n ih =>
    rw [Function.iterate_succ_apply, next_exact u pos marks r unique children, firstFrom]
    cases got : (numericUpdate u marks).testBit pos
    · simp only [Bool.false_eq_true, ite_false]
      exact ih _ _
    · simp only [ite_true]
      rw [stopped _ _ _ _ _ (positive_report r marks)]
      simp [report, roundReport, scanState, comp, snd]

private def prep : Scalar := pair (comp snd fst) (pair (pair (comp fst fst) (lit 0)) (lit 0))
private def locate : Scalar := comp report (comp (repeatStep step) (pair prep snd))

/-- Returns zero when absent, else a positive pair of first enabled round
and the exact previous bitmap. No proof term is taken from numerical input. -/
def locateFirst : Code := Scalar.code locate

theorem prepared_first (u : List Ty) (pos fuel : Nat) (unique : u.Nodup)
    (children : ∀ a b, Ty.arr a b ∈ u → a ∈ u) :
    locateFirst.eval (Nat.pair (Nat.pair (Nat.pair (Nat.pair (pack u) u.length) (2^u.length*u.length))
      pos) fuel) = Part.some (firstFrom u pos fuel 0 0) := by
  rw [locateFirst, Scalar.correct]
  simp only [locate, comp, repeatStep, pair, prep, fst, snd, lit, Nat.unpair_pair]
  exact congrArg Part.some (first_exact u pos fuel 0 0 unique children)

private def data : Code := .pair (.pair (.pair (.pair .right size) stateCount) rootPosition) stateCount

def original : Code := .comp locateFirst (.comp data P4SharedSaturationIngress.prepare)

theorem original_first (Γ : List Ty) (a : Ty) :
    let u := formulas Γ a
    original.eval (encode Γ a) = Part.some
      (firstFrom u (mask u Γ * u.length + u.idxOf a) (2^u.length*u.length) 0 0) := by
  intro u
  simp only [original, data, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection,
    P4SharedSaturationIngress.prepares, Part.bind_some, Part.map_some, Nat.unpair_pair,
    size, stateCount, rootPosition]
  apply prepared_first u
  · unfold u formulas
    exact deduplicated _
  · intro p q h
    exact (formulas_closed Γ a h).1

#print axioms original_first
end D5.S0.Rewriting.P4FirstMark
