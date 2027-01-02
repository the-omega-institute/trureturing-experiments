import ConeModel
import PairBoundaryCode

set_option autoImplicit false
namespace D5.S0.Rewriting.P4NegativeConeCode

open Nat.Partrec (Code)
open private Scalar Scalar.mk Scalar.code Scalar.value Scalar.correct
  arg lit fst snd comp pair inc add add_value dispatch dispatch_value
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open private getBit bit_value powerOfTwo power_value from BitmapRoundCode
open private pred from D5.S0.Rewriting.TypedSKRunCode
open private equalFlag equalFlag_value from PairBoundaryCode

/-- Keep the original parameter available during a bounded indexed fold. -/
def indexedFold (base step : Scalar) : Scalar := Scalar.mk
  (.prec (Scalar.code base) (Scalar.code step))
  (fun input =>
    let env := input.unpair.1
    let count := input.unpair.2
    Nat.rec (Scalar.value base env) (fun i old => Scalar.value step (Nat.pair env (Nat.pair i old))) count)
  (fun input => by
    obtain ⟨env, count, rfl⟩ : ∃ env count, Nat.pair env count = input := ⟨input.unpair.1, input.unpair.2, Nat.pair_unpair input⟩
    rw [Nat.unpair_pair]
    induction count with
    | zero => rw [Code.eval_prec_zero, Scalar.correct]; rfl
    | succ count ih =>
      rw [Code.eval_prec_succ, ih]
      simp only [Part.bind_eq_bind, Part.bind_some, Scalar.correct])

theorem indexedFold_value (base step : Scalar) (env count : Nat) :
    Scalar.value (indexedFold base step) (Nat.pair env count) =
      Nat.rec (Scalar.value base env) (fun i old => Scalar.value step (Nat.pair env (Nat.pair i old))) count := by
  simp only [indexedFold, Nat.unpair_pair]

def env : Scalar := fst
def index : Scalar := comp fst snd
def previous : Scalar := comp snd snd

-- Input to the inner fold is ((source mask, target mask), (index, old flag)).
private def leftSet : Scalar := comp getBit (pair (comp fst env) index)
private def rightSet : Scalar := comp getBit (pair (comp snd env) index)
private def subsetStep : Scalar := dispatch leftSet previous (dispatch rightSet (lit 0) previous)

/-- Input is ((source mask, target mask), number of positions to read). -/
def subset : Scalar := indexedFold (lit 1) subsetStep

theorem subset_prefix (w v width : Nat) :
    Scalar.value subset (Nat.pair (Nat.pair w v) width) =
      if ∀ i < width, w.testBit i = true → v.testBit i = true then 1 else 0 := by
  -- State the selective finite predicate as a Boolean-free induction invariant.
  classical
  induction width with
  | zero => simp [subset, indexedFold_value, lit]
  | succ n ih =>
    rw [subset, indexedFold_value] at ih ⊢
    change Scalar.value subsetStep (Nat.pair (Nat.pair w v) (Nat.pair n _)) = _
    rw [ih]
    have splitPrefix :
        (∀ i < n + 1, w.testBit i = true → v.testBit i = true) ↔
          (∀ i < n, w.testBit i = true → v.testBit i = true) ∧
            (w.testBit n = true → v.testBit n = true) := by
      constructor
      · intro h
        exact ⟨fun i hi => h i (by omega), h n (by omega)⟩
      · rintro ⟨h, last⟩ i hi
        by_cases p : i = n
        · simpa only [p] using last
        · exact h i (by omega)
    simp only [splitPrefix]
    cases lw : w.testBit n <;> cases rv : v.testBit n <;>
      simp [subsetStep, leftSet, rightSet, env, index, previous, dispatch_value,
        comp, fst, snd, pair, lit, bit_value, lw, rv]

theorem subset_value (w v width : Nat) (bound : w < 2 ^ width) :
    Scalar.value subset (Nat.pair (Nat.pair w v) width) =
      if P4ConeModel.maskLe w v then 1 else 0 := by
  classical
  rw [subset_prefix]
  apply if_congr
  · rw [P4ConeModel.maskLe_iff_bits]
    constructor
    · intro prior i bitSet
      by_cases hi : i < width
      · exact prior i hi bitSet
      · have lt : w < 2^i := lt_of_lt_of_le bound (Nat.pow_le_pow_right (by decide) (by omega))
        simp [Nat.testBit_lt_two_pow lt] at bitSet
    · intro all i _ h
      exact all i h
  · rfl
  · rfl

/-- The list length is independent of its payload, so zero is an ordinary element.
The suffix payload is passed around without re-encoding it. -/
def push (value rest : Nat) : Nat := Nat.pair (rest.unpair.1 + 1) (Nat.pair value rest.unpair.2)

def pack : List Nat → Nat
  | [] => 0
  | first :: rest => push first (pack rest)

def pushCode : Scalar := pair (comp inc (comp fst snd)) (pair fst (comp snd snd))

theorem push_value (value rest : Nat) :
    Scalar.value pushCode (Nat.pair value rest) = push value rest := by
  simp [pushCode, push, comp, pair, fst, snd, inc]

theorem packed_length (xs : List Nat) : (pack xs).unpair.1 = xs.length := by
  induction xs with
  | nil => decide
  | cons x xs ih => simp [pack, push, ih]

-- Input to the cone scan is ((width, root), (absolute world, old reverse list)).
private def belongs : Scalar := comp subset (pair (pair (comp snd env) index) (comp fst env))
private def coneStep : Scalar := dispatch belongs previous (comp pushCode (pair index previous))

/-- Complete reverse list of absolute cone worlds. Its length gives the number of dense labels. -/
def conePlan : Scalar := comp (indexedFold (lit 0) coneStep)
  (pair arg (comp powerOfTwo fst))

private theorem cone_step_value (m root i : Nat) (xs : List Nat) (hr : root < 2 ^ m) :
    Scalar.value coneStep (Nat.pair (Nat.pair m root) (Nat.pair i (pack xs))) =
      pack (if P4ConeModel.maskLe root i then i :: xs else xs) := by
  simp only [coneStep, dispatch_value, belongs, env, index, previous, comp, pair, fst, snd,
    Nat.unpair_pair, subset_value _ _ _ hr, push_value]
  cases P4ConeModel.maskLe root i <;> simp [pack]

private theorem cone_loop (m root k : Nat) (hr : root < 2 ^ m) :
    Nat.rec 0 (fun i state => Scalar.value coneStep (Nat.pair (Nat.pair m root) (Nat.pair i state))) k =
      pack (((List.range k).filter (P4ConeModel.maskLe root)).reverse) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    change Scalar.value coneStep (Nat.pair (Nat.pair m root) (Nat.pair k _)) = _
    rw [ih, cone_step_value _ _ _ _ hr, List.range_succ, List.filter_append, List.reverse_append]
    cases choice : P4ConeModel.maskLe root k <;> simp [choice]

theorem cone_plan_value (m root : Nat) (hr : root < 2 ^ m) :
    Scalar.value conePlan (Nat.pair m root) = pack (P4ConeModel.coneMasks m root).reverse := by
  simp only [conePlan, comp, pair, arg, id_eq, power_value, fst, Nat.unpair_pair, indexedFold_value, lit]
  exact cone_loop m root _ hr

def makePlan : Code := Scalar.code conePlan

theorem plan_exact (m root : Nat) (hr : root < 2 ^ m) :
    makePlan.eval (Nat.pair m root) = Part.some (pack (P4ConeModel.coneMasks m root).reverse) := by
  rw [makePlan, Scalar.correct, cone_plan_value _ _ hr]

#print axioms subset_value
#print axioms plan_exact
end D5.S0.Rewriting.P4NegativeConeCode
