import FirstReplay
import BitmapRoundCode
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4PositiveEndpoint
open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open TypedSKCodec (Bits)
open TypedSKProofAcceptance (Target ReadError readRun)
open TypedSKValueCodec (bitCode packInput packRun)
open TypedSKRunCode (compile compile_eval)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd inc comp pair
  repeatStep dispatch dispatch_value
  running tickNum advanceNumeric advance_running outcomeNum
  loadInput loadInput_value finish bounded_value
  from D5.S0.Rewriting.TypedSKRunCode
open private isFuel test test_run eval_search from FirstReplay
open private powerOfTwo power_value from BitmapRoundCode

private abbrev Result := Fault ⊕ (Bool × Tape)

private def step {states : Nat} (p : Program states) : Scalar :=
  dispatch (comp fst snd) (pair (comp inc fst) (comp (advanceNumeric p) snd)) arg

private theorem step_running {states : Nat} (p : Program states) (c : Config) (n : Nat) :
    Scalar.value (step p) (Nat.pair n (running c)) = Nat.pair (n+1) (tickNum (tick p c)) := by
  simp only [step, dispatch_value, comp, fst, snd, Nat.unpair_pair, show (running c).unpair.1 = 0 by
    simp only [running, Nat.unpair_pair], ite_true, pair, inc, advance_running]

private theorem step_terminal {states : Nat} (p : Program states) (out : Result) (n : Nat) :
    Scalar.value (step p) (Nat.pair n (outcomeNum (some out))) =
      Nat.pair n (outcomeNum (some out)) := by
  have h : (outcomeNum (some out)).unpair.1 ≠ 0 := by
    cases out with
    | inl e => cases e <;> simp [outcomeNum, tickNum]
    | inr v => cases v with | mk b t => cases b <;> simp [outcomeNum, tickNum]
  simp only [step, dispatch_value, comp, fst, snd, Nat.unpair_pair, h, ite_false, arg, id_eq]

private theorem stopped {states : Nat} (p : Program states) (c : Config) (f n cap : Nat)
    (out : Result) (done : run p f c = some out) (early : ∀ j < f, run p j c = none)
    (enough : f ≤ cap) :
    ((Scalar.value (step p))^[cap]) (Nat.pair n (running c)) =
      Nat.pair (n + f) (outcomeNum (some out)) := by
  induction f generalizing c n cap with
  | zero => cases done
  | succ f ih =>
    cases cap with
    | zero => omega
    | succ cap =>
      rw [Function.iterate_succ_apply, step_running]
      cases h : tick p c with
      | next c' =>
        rw [run,h] at done
        have short (j : Nat) (lt : j < f) : run p j c' = none := by
          have old := early (j+1) (by omega)
          rwa [run,h] at old
        rw [show n + (f+1) = n+1+f by omega]
        exact ih c' _ _ done short (by omega)
      | invalid fault =>
        have single : f = 0 := by
          by_contra bad
          have old := early 1 (by omega)
          rw [run,h] at old
          cases old
        subst f
        rw [run,h] at done
        cases done
        exact Function.iterate_fixed (step_terminal p (.inl fault) _) cap
      | halt b t =>
        have single : f = 0 := by
          by_contra bad
          have old := early 1 (by omega)
          rw [run,h] at old
          cases old
        subst f
        rw [run,h] at done
        cases done
        exact Function.iterate_fixed (step_terminal p (.inr (b,t)) _) cap

private def sweep {states : Nat} (target : Target states) : Scalar :=
  let initial := pair (lit 0) (comp (loadInput target) fst)
  let walk := comp (repeatStep (step target.program)) (pair initial snd)
  comp (pair fst (comp finish snd)) walk

private theorem outcome {states : Nat} (target : Target states) (w : Bits) (f : Nat)
    (done : isFuel (readRun target f w) = false)
    (short : ∀ j < f, readRun target j w = .error .fuel) :
    ∃ out, run target.program f (target.initial w) = some out ∧
      ∀ j < f, run target.program j (target.initial w) = none := by
  unfold readRun at done short
  cases h : run target.program f (target.initial w) with
  | none => rw [h] at done; cases done
  | some out =>
    refine ⟨out,rfl,?_⟩
    intro j lt
    have earlier := short _ lt
    cases step : run target.program j (target.initial w) with
    | none => rfl
    | some value =>
      rw [step] at earlier
      cases value with
      | inl e => cases earlier
      | inr answer =>
        cases answer with
        | mk b tape =>
          change (match decodeTape tape with
            | none => (.error .unreadableTape : Except ReadError (Bool × Bits))
            | some output => .ok (b, output.output)) = .error .fuel at earlier
          cases t : decodeTape tape <;> rw [t] at earlier <;> cases earlier

theorem sweep_exact {states : Nat} (target : Target states) (w : Bits) (f cap : Nat)
    (done : isFuel (readRun target f w) = false)
    (short : ∀ j < f, readRun target j w = .error .fuel)
    (enough : f ≤ cap) :
    (Scalar.code (sweep target)).eval (Nat.pair (bitCode w) cap) =
      Part.some (Nat.pair f (packRun (readRun target f w))) := by
  obtain ⟨out,hit,earlier⟩ := outcome target w f done short
  have last := compile_eval target w f
  rw [TypedSKRunCode.compile, Scalar.correct, bounded_value, hit, Part.some_inj] at last
  rw [Scalar.correct]
  simp only [sweep, comp, pair, repeatStep, lit, fst, snd, Nat.unpair_pair, loadInput_value,
    stopped _ _ _ _ _ out hit earlier enough, Nat.zero_add, last]

/-- Only the probes seek a bound. The final sweep carries the actual
configuration and a first-stop counter and never restarts within a sweep. -/
private def probe {states : Nat} (target : Target states) : Code :=
  .comp (test target) (.pair .left (.comp (Scalar.code powerOfTwo) .right))

private def boundCode {states : Nat} (target : Target states) : Code :=
  .comp (Scalar.code powerOfTwo) (.comp (.rfind' (probe target)) (.pair Code.id .zero))

def first {states : Nat} (target : Target states) : Code :=
  .comp (Scalar.code (sweep target)) (.pair Code.id (boundCode target))

private theorem probe_exact {states : Nat} (target : Target states) (w : Bits) (j : Nat) :
    (probe target).eval (Nat.pair (bitCode w) j) =
      Part.some (if isFuel (readRun target (2^j) w) then 1 else 0) := by
  simp only [probe, Code.eval.eq_6, Code.eval.eq_5, Code.eval.eq_3, Code.eval.eq_4,
    PFun.coe_val, Seq.seq, Part.map_eq_map, Nat.unpair_pair,
    show ∀ (v : Part Nat) (c : Code), v >>= c.eval = v.bind (fun x => c.eval x)
      from fun _ _ => rfl, Scalar.correct, power_value, Part.bind_some, Part.map_some]
  exact test_run target w (2^j)

theorem bound_exact {states : Nat} (target : Target states) (w : Bits) (f : Nat)
    (done : isFuel (readRun target f w) = false)
    (short : ∀ j < f, readRun target j w = .error .fuel)
    (i : Nat) (reached : f ≤ 2^i) (earlier : ∀ j < i, 2^j < f) :
    (boundCode target).eval (bitCode w) = Part.some (2^i) := by
  obtain ⟨out,hit,_⟩ := outcome target w f done short
  have seen : readRun target (2^i) w = readRun target f w := by
    unfold readRun
    obtain ⟨extra, h⟩ := Nat.exists_eq_add_of_le reached
    have persists (k : Nat) (c : Config) (got : run target.program k c = some out) :
        run target.program (k + extra) c = some out := by
      induction k generalizing c with
      | zero => cases got
      | succ k ih =>
        simp only [Nat.succ_add, run] at got ⊢
        cases transition : tick target.program c with
        | next c' => exact ih c' (by simpa only [transition] using got)
        | invalid fault => simpa only [transition] using got
        | halt decision tape => simpa only [transition] using got
    have stable := persists f (target.initial w) hit
    rw [← h] at stable
    rw [stable, hit]
  let predicate : Nat → Part Bool := fun j =>
    (fun m : Nat => decide (m = 0)) <$> (probe target).eval (Nat.pair (bitCode w) j)
  have least : i ∈ Nat.rfind predicate := by
    apply Nat.mem_rfind.mpr
    constructor
    · simp [predicate, probe_exact, seen, done]
    · intro j before
      simp [predicate, probe_exact, short _ (earlier j before), isFuel]
  simp only [boundCode, Code.eval.eq_6, Code.eval.eq_5, Code.eval_id, Code.eval.eq_1,
    pure, PFun.pure, Seq.seq, Part.map_eq_map,
    show ∀ (v : Part Nat) (c : Code), v >>= c.eval = v.bind (fun x => c.eval x)
      from fun _ _ => rfl,
    Part.bind_some, Part.map_some, eval_search]
  change (Nat.rfind predicate).bind _ = _
  rw [Part.eq_some_iff.mpr least, Part.bind_some, Scalar.correct, power_value]

theorem first_exact {states : Nat} (target : Target states) (w : Bits) (f : Nat)
    (done : isFuel (readRun target f w) = false)
    (short : ∀ j < f, readRun target j w = .error .fuel) :
    (first target).eval (bitCode w) = Part.some (Nat.pair f (packRun (readRun target f w))) := by
  have existsBound : ∃ i, f ≤ 2^i := ⟨f,Nat.lt_two_pow_self.le⟩
  let i := Nat.find existsBound
  have reached : f ≤ 2^i := Nat.find_spec existsBound
  have early : ∀ j < i, 2^j < f := fun j h => Nat.lt_of_not_ge (Nat.find_min existsBound h)
  simp only [first, Code.eval.eq_6, Code.eval.eq_5, Code.eval_id, Seq.seq, Part.map_eq_map,
    show ∀ (v : Part Nat) (c : Code), v >>= c.eval = v.bind (fun x => c.eval x)
      from fun _ _ => rfl, bound_exact target w f done short i reached early,
    Part.bind_some, Part.map_some]
  exact sweep_exact _ _ _ _ done short reached

#print axioms first_exact
#print axioms sweep_exact
end D5.S0.Rewriting.P4PositiveEndpoint
