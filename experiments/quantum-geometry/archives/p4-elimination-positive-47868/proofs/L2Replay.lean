import L2IndexedStep
import L2IndexedInput
import L2Window

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.L2

open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKCodec (Bits encodeInput)
open TypedSKValueCodec (packInput)
open TypedSKExecutableAcceptance (normalizingTarget)
open TypedSKProofAcceptance (readRun ReadError)
open Roadmap45.RandomAccessTape (Window agreeing normalizing_initial_window)
open private Scalar Scalar.code Scalar.value Scalar.correct repeatStep
  comp_eval comp fst arg from D5.S0.Rewriting.TypedSKRunCode
open private route route_value from WideMove03
open private Roadmap45.IndexedWindow.L2.advance from L2IndexedStep

/-- A chain of live moves in the actual window semantics. Each head move
has room because an exhausted window does not yield a next constructor. -/
inductive LiveTrace (p : Program 3596) :
    Nat → Word → Window → Word → Window → Prop
  | zero (q : Word) (w : Window) : LiveTrace p 0 q w q w
  | more {n : Nat} {q q' last : Word} {w w' final : Window} :
      RandomAccessTape.IndexedProgram.tick p q w = .next q' w' →
      LiveTrace p n q' w' last final →
      LiveTrace p (n+1) q w last final

private theorem next_width {p : Program 3596} {q q' : Word} {w w' : Window}
    (one : RandomAccessTape.IndexedProgram.tick p q w = .next q' w') :
    w'.cells.size = w.cells.size := by
  by_cases hq : q.val < 3596
  · by_cases hs : w.scan.val < 4
    · simp only [RandomAccessTape.IndexedProgram.tick, dite_eq_left hq, dite_eq_left hs] at one
      cases h : p.rom[q.val][w.scan.val] with
      | halt b => rw [h] at one; cases one
      | move s d next =>
        rw [h] at one
        dsimp only at one
        by_cases room : w.Room d
        · rw [ite_eq_left room] at one
          cases one
          exact Window.capacity_exact w s d
        · rw [ite_eq_right room] at one
          cases one
    · simp [RandomAccessTape.IndexedProgram.tick, hq, hs] at one
  · simp [RandomAccessTape.IndexedProgram.tick, hq] at one

def replay (p : Program 3596) : Code := Scalar.code (repeatStep (Roadmap45.IndexedWindow.L2.advance p))

private theorem LiveTrace.exact {p : Program 3596} {n : Nat}
    {q last : Word} {w final : Window}
    (trace : LiveTrace p n q w last final) (inv : w.Invariant) (size : w.cells.size = 256) :
    ((Scalar.value (Roadmap45.IndexedWindow.L2.advance p))^[n]) (frame 0 q.val w) = frame 0 last.val final ∧
      Advances p n ⟨q,w.toTape⟩ ⟨last,final.toTape⟩ ∧
      final.Invariant ∧ final.cells.size = 256 := by
  induction trace with
  | zero q w => exact ⟨Function.iterate_zero_apply _ _, .zero _, inv, size⟩
  | @more n q q' last w w' final one tail ih =>
    have source := RandomAccessTape.IndexedProgram.tick_exact p q w inv
    simp only [one, agreeing] at source
    obtain ⟨sourceStep, nextInvariant⟩ := source
    have numeric := step_exact p q w inv size
    rw [step, Scalar.correct, Part.some_inj, one, encode] at numeric
    obtain ⟨rest, sourceRest, finalInvariant, finalSize⟩ :=
      ih nextInvariant ((next_width one).trans size)
    rw [Function.iterate_succ_apply, numeric, rest]
    exact ⟨rfl, .more sourceStep sourceRest, finalInvariant, finalSize⟩

theorem replay_prefix {p : Program 3596} {n : Nat} {q last : Word} {w final : Window}
    (trace : LiveTrace p n q w last final) (inv : w.Invariant) (size : w.cells.size = 256) :
    (replay p).eval (Nat.pair (frame 0 q.val w) n) =
      Part.some (frame 0 last.val final) := by
  rw [replay, Scalar.correct, Part.some_inj]
  simp only [repeatStep, Nat.unpair_pair]
  exact (trace.exact inv size).1

private theorem latch (test live : Scalar) (x : Nat) (ended : Scalar.value test x ≠ 0) :
    Scalar.value (route test live arg) x = x := by
  rw [route_value, ite_eq_right ended]
  rfl

theorem replay_halt {p : Program 3596} {n : Nat} {q last : Word} {w final : Window}
    (trace : LiveTrace p n q w last final) (inv : w.Invariant) (size : w.cells.size = 256)
    (b : Bool) (halt : RandomAccessTape.IndexedProgram.tick p last final = .halt b final)
    (extra : Nat) :
    (replay p).eval (Nat.pair (frame 0 q.val w) (n+1+extra)) =
      Part.some (frame (if b then 5 else 4) 0 final) := by
  obtain ⟨lastFrame, _, lastInv, lastSize⟩ := trace.exact inv size
  have next := step_exact p last final lastInv lastSize
  rw [step, Scalar.correct, Part.some_inj, halt, encode] at next
  have ended : Scalar.value tag (frame (if b then 5 else 4) 0 final) ≠ 0 := by
    cases b <;> simp [tag, frame, comp, fst]
  have stays : Scalar.value (Roadmap45.IndexedWindow.L2.advance p) (frame (if b then 5 else 4) 0 final) =
      frame (if b then 5 else 4) 0 final := by
    unfold Roadmap45.IndexedWindow.L2.advance
    exact latch tag _ _ ended
  rw [replay, Scalar.correct, Part.some_inj]
  simp only [repeatStep, Nat.unpair_pair]
  induction extra with
  | zero => rw [Nat.add_zero, Function.iterate_succ_apply', lastFrame, next]
  | succ k ih => rw [Nat.add_succ, Function.iterate_succ_apply', ih, stays]

private theorem source_budgets {p : Program 3596}
    {n : Nat} {c last : Config} {b : Bool} {t : Tape}
    (trace : Advances p n c last) (halt : tick p last = .halt b t) :
    (∀ k ≤ n, run p k c = none) ∧
      ∀ extra : Nat, run p (n+1+extra) c = some (.inr (b,t)) := by
  induction trace with
  | zero c =>
    constructor
    · intro k hk
      have eq : k = 0 := by omega
      subst k
      rfl
    · intro extra
      rw [show 0+1+extra = extra+1 by omega, run, halt]
  | @more n c next last one rest ih =>
    obtain ⟨small, enough⟩ := ih halt
    constructor
    · intro k hk
      cases k with
      | zero => rfl
      | succ k =>
        rw [run, one]
        exact small k (Nat.le_of_succ_le_succ hk)
    · intro extra
      rw [show n+1+1+extra = (n+1+extra)+1 by omega, run, one]
      exact enough extra

def initialWindow (bs : Bits) : Window :=
  Window.place (normalizingTarget.initial bs).tape 256 128

def fromOriginal : Code :=
  .comp (replay normalizingTarget.program) L2Input.withFuel

theorem from_original_eq (bs : Bits) (fuel : Nat) (room : bs.length ≤ 58) :
    fromOriginal.eval (packInput (bs,fuel)) =
      (replay normalizingTarget.program).eval
        (Nat.pair (frame 0 (normalizingTarget.initial bs).state.val (initialWindow bs)) fuel) := by
  rw [fromOriginal, comp_eval, L2Input.with_fuel_exact bs fuel room, Part.bind_some]
  rfl

private theorem initial_facts (bs : Bits) (room : bs.length ≤ 58) :
    (initialWindow bs).Invariant ∧ (initialWindow bs).cells.size = 256 ∧
      Config.mk (normalizingTarget.initial bs).state (initialWindow bs).toTape =
        normalizingTarget.initial bs := by
  have ⟨inv, source⟩ := normalizing_initial_window bs 256 128 (by decide) (by omega)
  exact ⟨inv,by simp [initialWindow, Window.place],source⟩

theorem original_prefix {bs : Bits} {n : Nat} {last : Word} {final : Window}
    (room : bs.length ≤ 58)
    (trace : LiveTrace normalizingTarget.program n (normalizingTarget.initial bs).state
      (initialWindow bs) last final) :
    fromOriginal.eval (packInput (bs,n)) = Part.some (frame 0 last.val final) := by
  obtain ⟨inv,size,_⟩ := initial_facts bs room
  rw [from_original_eq bs n room]
  exact replay_prefix trace inv size

/-- From the very same original request, the Code and original L2 run
give the declared terminal window and full tape at every sufficient budget. -/
theorem original_halt {bs : Bits} {n : Nat} {last : Word} {final : Window}
    (room : bs.length ≤ 58)
    (trace : LiveTrace normalizingTarget.program n (normalizingTarget.initial bs).state
      (initialWindow bs) last final)
    (b : Bool) (halt : RandomAccessTape.IndexedProgram.tick normalizingTarget.program last final =
      .halt b final) :
    (∀ k ≤ n, run normalizingTarget.program k (normalizingTarget.initial bs) = none) ∧
      ∀ extra : Nat,
        fromOriginal.eval (packInput (bs,n+1+extra)) =
          Part.some (frame (if b then 5 else 4) 0 final) ∧
        run normalizingTarget.program (n+1+extra) (normalizingTarget.initial bs) =
          some (.inr (b,final.toTape)) ∧
        readRun normalizingTarget (n+1+extra) bs =
          (match decodeTape final.toTape with
           | none => .error .unreadableTape
           | some t => .ok (b,t.output)) := by
  obtain ⟨inv,size,loaded⟩ := initial_facts bs room
  obtain ⟨_, source, lastInv, _⟩ := trace.exact inv size
  have ended := RandomAccessTape.IndexedProgram.tick_exact normalizingTarget.program last final lastInv
  simp only [halt, agreeing] at ended
  rw [loaded] at source
  obtain ⟨small, enough⟩ := source_budgets source ended
  refine ⟨small, fun extra => ⟨?_, enough extra, ?_⟩⟩
  · rw [from_original_eq bs _ room]
    exact replay_halt trace inv size b halt extra
  · rw [readRun, enough extra]
    rfl

def fixture : Bits :=
  let a : TypedSK.Ty := .atom 0
  let b := TypedSK.Ty.arr a a
  encodeInput [b, .arr b a] (.app (.var 1) (.var 0))

theorem fixture_identity :
    fixture.length = 50 ∧ TypedSKValueCodec.bitCode fixture = 524590384588086760116186038331 := by
  decide +kernel

theorem fixture_halt {n : Nat} {last : Word} {final : Window}
    (trace : LiveTrace normalizingTarget.program n (normalizingTarget.initial fixture).state
      (initialWindow fixture) last final)
    (halt : RandomAccessTape.IndexedProgram.tick normalizingTarget.program last final = .halt true final)
    (extra : Nat) :
    fromOriginal.eval (packInput (fixture,n+1+extra)) = Part.some (frame 5 0 final) ∧
      run normalizingTarget.program (n+1+extra) (normalizingTarget.initial fixture) =
        some (.inr (true,final.toTape)) :=
  let result := (original_halt (fixture_identity.1.trans_le (by decide)) trace true halt).2 extra
  ⟨result.1,result.2.1⟩

#print axioms replay_halt
#print axioms original_halt
#print axioms fixture_identity
#print axioms fixture_halt

end Roadmap45.IndexedWindow.L2
