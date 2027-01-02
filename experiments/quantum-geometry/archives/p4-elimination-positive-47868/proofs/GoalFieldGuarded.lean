import GoalFieldBalanced

set_option autoImplicit false
namespace D5.S0.Rewriting.GoalFieldGuarded

open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair
  repeatStep pred below below_value choose dispatch dispatch_value divide divide_value
  from D5.S0.Rewriting.TypedSKRunCode
open private comp_value from CheckedCompact
open private pair_value choice_value from AbstractWalk
open private lessFlag lessFlag_value from PairBoundaryCode
open private literal literal_value from StreamJoin
open private new_validate new_parse new_step new_width new_numeral new_terminate
  new_proceed new_settled new_finish new_beginState from GoalFieldBalanced
open private new_quotientTwo new_residueTwo half_value from GoalFieldBalanced

/-- Deciding whether the value fits depends only on its width and value, and
does not need to repeatedly decode the same leading bits. -/

private def powerAt : Nat → Nat → Scalar
  | 0, low => literal 5 (2^low)
  | d+1, low =>
    let mid := low + 2^d
    dispatch (comp lessFlag (pair arg (lit mid))) (powerAt d mid) (powerAt d low)

private theorem power_at (d low n : Nat) (ge : low ≤ n) (lt : n < low + 2^d) :
    Scalar.value (powerAt d low) n = 2^n := by
  induction d generalizing low with
  | zero =>
    have h : low = n := by simp at lt; omega
    simp [powerAt, literal_value, h]
  | succ d ih =>
    simp only [powerAt, dispatch_value, comp_value, pair_value, lessFlag_value, arg, lit, id_eq]
    by_cases part : n < low+2^d
    · simp [part, ih low ge part]
    · have hi : n < low+2^d+2^d := by rw [pow_succ] at lt; omega
      simp [part, ih (low+2^d) (Nat.le_of_not_gt part) hi]

private def compactValidation : Scalar :=
  let smallWidth := comp lessFlag (pair fst (lit 32))
  let smallValue := comp lessFlag (pair snd (literal 5 (2^32)))
  let fits := comp lessFlag (pair snd (comp (powerAt 5 0) fst))
  let inversion := dispatch fits (lit 1) (lit 0)
  dispatch smallValue new_validate (dispatch smallWidth (lit 0) inversion)

private theorem zero_validation (n : Nat) :
    Scalar.value compactValidation n = 0 ↔ Scalar.value new_validate n = 0 := by
  have h := Nat.pair_unpair n
  generalize n.unpair.1 = w at h
  generalize n.unpair.2 = x at h
  subst n
  have div_loop (w x : Nat) :
      ((fun k : Nat => k/2)^[w]) x = x / 2^w := by
    induction w generalizing x with
    | zero => simp
    | succ w ih =>
      rw [Function.iterate_succ_apply', ih, Nat.div_div_eq_div_mul, pow_succ]
  have base : Scalar.value new_validate (Nat.pair w x) = x / 2^w := by
    simp only [new_validate, comp_value, pair_value, repeatStep, fst, snd, Nat.unpair_pair]
    have step : Scalar.value (new_quotientTwo arg) = fun k => k/2 := by
      funext k
      simp [half_value, arg]
    rw [step, div_loop]
  simp only [compactValidation, dispatch_value, comp_value, pair_value, lessFlag_value, fst, snd,
    lit, literal_value, Nat.unpair_pair, base, Nat.div_eq_zero_iff, Nat.ne_of_gt (Nat.two_pow_pos _), false_or]
  by_cases sx : x < 4294967296
  · by_cases sw : w < 32
    · simp [sx, sw, power_at 5 0 w (Nat.zero_le _) (by simpa using sw)]
    · have fit : x < 2^w := sx.trans_le (Nat.pow_le_pow_right (by decide : (0 : Nat) < 2) (Nat.le_of_not_gt sw))
      simp [sx, sw, fit]
  · simp [sx]

-- Once the delimiter settles the frame, every remaining iteration is a no-op.
private def skipSettled : Scalar :=
  dispatch fst
    (dispatch new_width (lit (new_settled 0))
      (dispatch (comp snd (comp P4FastGoalHalving.halve new_numeral)) new_terminate
        (below (lit 1) new_width new_proceed (lit (new_settled 0)))))
    arg

private theorem skip_same : Scalar.value skipSettled = Scalar.value new_step := by
  funext n
  simp [skipSettled, new_step, new_residueTwo, dispatch_value, choice_value]

private def parseCompact : Scalar :=
  comp new_finish (comp (repeatStep skipSettled) (pair new_beginState (comp inc fst)))

def reader : Code := Scalar.code (dispatch compactValidation parseCompact (lit 0))

theorem reader_same (n : Nat) : reader.eval n = GoalFieldBalanced.reader.eval n := by
  rw [reader, GoalFieldBalanced.reader, Scalar.correct, Scalar.correct]
  simp only [dispatch_value, choice_value, zero_validation, parseCompact, new_parse, comp_value, repeatStep, skip_same]

#print axioms reader_same
end D5.S0.Rewriting.GoalFieldGuarded
