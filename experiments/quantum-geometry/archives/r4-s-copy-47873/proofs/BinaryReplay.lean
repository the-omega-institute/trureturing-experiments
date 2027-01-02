import DirectMachines

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.IdentityCertificate
open D5.S0.Computability
open D5.S0.Rewriting.TypedSKCodec (Bits)

private abbrev Position (m : Complexity.Machine) :=
  (Bool × Complexity.Tape) ⊕ Complexity.Config m

private def moved (m : Complexity.Machine) : Position m → Position m
  | .inl terminal => .inl terminal
  | .inr current => Complexity.step m current

private def advance (m : Complexity.Machine) : Nat → Position m → Position m
  | 0, current => current
  | n+1, current => advance m n (moved m current)

private theorem advances_add (m : Complexity.Machine) (k n : Nat) (c : Position m) :
    advance m (k+n) c = advance m n (advance m k c) := by
  induction k generalizing c with
  | zero => simp only [Nat.zero_add, advance]
  | succ k ih => simp only [Nat.succ_add, advance, ih]

private def terminal (m : Complexity.Machine) : Position m → Option (Bool × Complexity.Tape)
  | .inl value => some value
  | .inr _ => none

private theorem advance_halted (m : Complexity.Machine) (n : Nat) (v : Bool × Complexity.Tape) :
    advance m n (.inl v) = .inl v := by
  induction n with
  | zero => rfl
  | succ n ih => simpa only [advance, moved] using ih

private theorem advance_run (m : Complexity.Machine) (n : Nat) (c : Complexity.Config m) :
    terminal m (advance m n (.inr c)) = Complexity.run m n c := by
  induction n generalizing c with
  | zero => rfl
  | succ n ih =>
    rw [Complexity.run_succ, advance, moved]
    cases h : Complexity.step m c with
    | inl value =>
      obtain ⟨b,t⟩ := value
      rw [advance_halted]
      rfl
    | inr c' => exact ih c'

private def block (m : Complexity.Machine) : Nat → Position m → Position m
  | 0, c => moved m c
  | n+1, c => block m n (block m n c)

private theorem block_eq (m : Complexity.Machine) (b : Nat) (c : Position m) :
    block m b c = advance m (2^b) c := by
  induction b generalizing c with
  | zero => rfl
  | succ b ih => rw [block, ih, ih, Nat.pow_succ, Nat.mul_two, advances_add]

private def batch (m : Complexity.Machine) (blocks : List Nat) (start : Position m) :
    Position m :=
  blocks.foldl (fun c b => block m b c) start

private theorem batch_eq (m : Complexity.Machine) (blocks : List Nat) (start : Position m) :
    batch m blocks start = advance m ((blocks.map (fun b => 2^b)).sum) start := by
  induction blocks generalizing start with
  | nil => rfl
  | cons b rest ih =>
    change batch m rest (block m b start) = _
    rw [ih, block_eq, List.map_cons, List.sum_cons, advances_add]

def replay (m : Complexity.Machine) (blocks : List Nat) (start : Complexity.Config m) :
    Option (Bool × Complexity.Tape) :=
  terminal m (batch m blocks (.inr start))

theorem replay_eq (m : Complexity.Machine) (blocks : List Nat) (start : Complexity.Config m) :
    replay m blocks start = Complexity.run m ((blocks.map (fun b => 2^b)).sum) start := by
  unfold replay
  rw [batch_eq, advance_run]

def atBoundary (m : Complexity.Machine) (blocks : List Nat) (start : Complexity.Config m) :
    Option (Bool × Bits) :=
  match batch m blocks (.inr start) with
  | .inl _ => none
  | .inr c => (terminal m (moved m (.inr c))).map (fun (b,t) => (b,t.output))

theorem boundary (m : Complexity.Machine) (blocks : List Nat) (start : Complexity.Config m)
    (d : Bool) (bits : Bits) (witness : atBoundary m blocks start = some (d,bits)) :
    let n := (blocks.map (fun b => 2^b)).sum
    Complexity.run m n start = none ∧
    readSource (Complexity.run m (n+1) start) = .ok (d,bits) := by
  dsimp only
  unfold atBoundary at witness
  cases h : batch m blocks (.inr start) with
  | inl _ => simp only [h, reduceCtorEq] at witness
  | inr last =>
    have first := replay_eq m blocks start
    unfold replay at first
    rw [h] at first
    refine ⟨first.symm, ?_⟩
    have next := advance_run m ((blocks.map (fun b => 2^b)).sum + 1) start
    rw [advances_add, ← batch_eq, h, show advance m 1 (.inr last) = moved m (.inr last) from rfl] at next
    rw [← next]
    cases step : moved m (.inr last) with
    | inr _ => simp only [h, step, terminal, Option.map_none, reduceCtorEq] at witness
    | inl value =>
      obtain ⟨b,t⟩ := value
      have facts : (b, t.output) = (d, bits) := by
        simpa only [h, step, terminal, Option.map_some, Option.some.injEq] using witness
      exact congrArg Except.ok facts

#print axioms replay_eq
#print axioms boundary

end Roadmap45.IdentityCertificate
