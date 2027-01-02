import CompactFinish
import Sweep
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactReplay

open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open TypedSKCodec (Bits)
open TypedSKProofAcceptance (Target readRun)
open TypedSKValueCodec (bitCode packInput packRun)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit arg inc comp pair repeatStep
  choose dispatch dispatch_value comp_eval pair_eval right_eval left_eval zero_eval
  from D5.S0.Rewriting.TypedSKRunCode
open private isFuel tag_zero eval_search from FirstReplay
open private powerOfTwo power_value from BitmapRoundCode
open private run_retains_result readOutcome from D5.S0.Rewriting.TypedSKProofAcceptance
open private outcome from Sweep
open private running result advance from CompactTick
open private load load_value from CompactLoad
open private after_step after_terminal from CompactRun
open private finished finish from CompactFinish

private abbrev OutcomeData := Fault ⊕ (Bool × Tape)

private def counted {states : Nat} (p : Program states) : Scalar :=
  dispatch (comp fst snd) (pair (comp inc fst) (comp (advance p) snd)) arg

private theorem tick_counted {states : Nat} (p : Program states) (c : Config) (k : Nat) :
    Scalar.value (counted p) (Nat.pair k (running c)) =
      Nat.pair (k + 1) (result (tick p c)) := by
  have tag : (running c).unpair.1 = 0 := by simp only [running, Nat.unpair_pair]
  simp only [counted, dispatch_value, comp, fst, snd, Nat.unpair_pair, tag,
    ite_true, pair, inc, after_step]

private theorem end_counted {states : Nat} (p : Program states) (out : OutcomeData) (k : Nat) :
    Scalar.value (counted p) (Nat.pair k (terminal (some out))) =
      Nat.pair k (terminal (some out)) := by
  have notActive : (terminal (some out)).unpair.1 ≠ 0 := by
    cases out with
    | inl f => cases f <;> simp [terminal, result]
    | inr a => rcases a with ⟨b,t⟩; cases b <;> simp [terminal, result]
  simp only [counted, dispatch_value, comp, fst, snd, Nat.unpair_pair, notActive,
    ite_false, arg, id_eq]

private theorem first_count {states : Nat} (p : Program states) (c : Config) (f k cap : Nat)
    (out : OutcomeData) (stop : run p f c = some out) (early : ∀ j < f, run p j c = none)
    (enough : f ≤ cap) :
    ((Scalar.value (counted p))^[cap]) (Nat.pair k (running c)) =
      Nat.pair (k + f) (terminal (some out)) := by
  induction f generalizing c k cap with
  | zero => cases stop
  | succ f ih =>
    cases cap with
    | zero => omega
    | succ cap =>
      rw [Function.iterate_succ_apply, tick_counted]
      cases h : tick p c with
      | next next =>
        rw [run,h] at stop
        have short (j : Nat) (lt : j < f) : run p j next = none := by
          have seen := early (j + 1) (by omega)
          rwa [run,h] at seen
        rw [show k + (f+1) = k+1+f by omega]
        exact ih next _ _ stop short (by omega)
      | invalid e =>
        have single : f = 0 := by
          by_contra bad
          have seen := early 1 (by omega)
          rw [run,h] at seen
          cases seen
        subst f
        rw [run,h] at stop
        cases stop
        exact Function.iterate_fixed (end_counted p (.inl e) _) cap
      | halt b t =>
        have single : f = 0 := by
          by_contra bad
          have seen := early 1 (by omega)
          rw [run,h] at seen
          cases seen
        subst f
        rw [run,h] at stop
        cases stop
        exact Function.iterate_fixed (end_counted p (.inr (b,t)) _) cap

private def sweep {states : Nat} (target : Target states) : Scalar :=
  let initial := pair (lit 0) (comp (load target.program.start.val target.format) fst)
  let trace := comp (repeatStep (counted target.program)) (pair initial snd)
  comp (pair fst (comp finish snd)) trace

private theorem sweep_exact {states : Nat} (target : Target states) (w : Bits) (f cap : Nat)
    (stop : isFuel (readRun target f w) = false)
    (early : ∀ j < f, readRun target j w = .error .fuel) (enough : f ≤ cap) :
    (Scalar.code (sweep target)).eval (Nat.pair (bitCode w) cap) =
      Part.some (Nat.pair f (packRun (readRun target f w))) := by
  obtain ⟨out,hit,before⟩ := outcome target w f stop early
  rw [Scalar.correct]
  simp only [sweep, comp, pair, repeatStep, lit, fst, snd, Nat.unpair_pair,
    load_value, first_count _ _ _ _ _ out hit before enough, Nat.zero_add, finished, readRun, hit]

private def check {states : Nat} (target : Target states) : Code :=
  .comp (Scalar.code (choose fst (lit 1) (lit 0))) (compileCompact target)

private theorem check_exact {states : Nat} (target : Target states) (w : Bits) (n : Nat) :
    (check target).eval (packInput (w,n)) =
      Part.some (if isFuel (readRun target n w) then 1 else 0) := by
  rw [check, comp_eval, compact_exact, Part.bind_some, Scalar.correct]
  simp only [choose, fst, lit, tag_zero]

private def test {states : Nat} (target : Target states) : Code :=
  .comp (check target) (.pair .left (.comp (Scalar.code powerOfTwo) .right))

private def boundCode {states : Nat} (target : Target states) : Code :=
  .comp (Scalar.code powerOfTwo) (.comp (.rfind' (test target)) (.pair Code.id .zero))

def first {states : Nat} (target : Target states) : Code :=
  .comp (Scalar.code (sweep target)) (.pair Code.id (boundCode target))

private theorem test_exact {states : Nat} (target : Target states) (w : Bits) (j : Nat) :
    (test target).eval (Nat.pair (bitCode w) j) =
      Part.some (if isFuel (readRun target (2^j) w) then 1 else 0) := by
  simp only [test, comp_eval, pair_eval, left_eval, right_eval, Nat.unpair_pair, Scalar.correct,
    power_value, Part.bind_some, Part.map_some]
  exact check_exact target w (2^j)

private theorem bound_exact {states : Nat} (target : Target states) (w : Bits) (f : Nat)
    (stop : isFuel (readRun target f w) = false)
    (early : ∀ j < f, readRun target j w = .error .fuel)
    (i : Nat) (hit : f ≤ 2^i) (before : ∀ j < i, 2^j < f) :
    (boundCode target).eval (bitCode w) = Part.some (2^i) := by
  obtain ⟨out,seen,_⟩ := outcome target w f stop early
  have stable : readRun target (2^i) w = readRun target f w := by
    unfold readRun
    have preserved := run_retains_result target.program f (2^i-f) (target.initial w) out seen
    rw [Nat.add_sub_of_le hit] at preserved
    rw [preserved, seen]
  let predicate : Nat → Part Bool := fun j =>
    (fun m : Nat => decide (m = 0)) <$> (test target).eval (Nat.pair (bitCode w) j)
  have least : i ∈ Nat.rfind predicate := by
    apply Nat.mem_rfind.mpr
    constructor
    · simp [predicate, test_exact, stable, stop]
    · intro j h
      simp [predicate, test_exact, early _ (before _ h), isFuel]
  rw [boundCode, comp_eval, comp_eval, pair_eval, Code.eval_id, zero_eval, Part.bind_some,
    Part.map_some, Part.bind_some, eval_search]
  change (Nat.rfind predicate).bind _ = _
  rw [Part.eq_some_iff.mpr least, Part.bind_some, Scalar.correct, power_value]

theorem first_exact {states : Nat} (target : Target states) (w : Bits) (f : Nat)
    (stop : isFuel (readRun target f w) = false)
    (early : ∀ j < f, readRun target j w = .error .fuel) :
    (first target).eval (bitCode w) = Part.some (Nat.pair f (packRun (readRun target f w))) := by
  have existsBound : ∃ i, f ≤ 2^i := ⟨f,Nat.lt_two_pow_self.le⟩
  let i := Nat.find existsBound
  have hit : f ≤ 2^i := Nat.find_spec existsBound
  have before : ∀ j < i, 2^j < f := fun j h => Nat.lt_of_not_ge (Nat.find_min existsBound h)
  rw [first, comp_eval, pair_eval, Code.eval_id, bound_exact target w f stop early i hit before,
    Part.bind_some, Part.map_some, Part.bind_some]
  exact sweep_exact _ _ _ _ stop early hit

#print axioms first_exact
end D5.S0.Rewriting.P4CompactReplay
