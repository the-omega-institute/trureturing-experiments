import CompactTick
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactReplay

open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit arg comp pair repeatStep
  choose dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private advance cells running result from CompactTick

private def mask : Scalar := choose fst (lit 0) arg

def terminal : Option (Fault ⊕ (Bool × Tape)) → Nat
  | none => 0
  | some (.inl f) => result (.invalid f)
  | some (.inr (b,t)) => result (.halt b t)

private theorem after_step {states : Nat} (p : Program states) (c : Config) :
    Scalar.value (advance p) (running c) = result (tick p c) := by
  simpa only [drive, start, observe, Scalar.correct, Part.some_inj] using drive_exact p c

private theorem after_terminal {states : Nat} (p : Program states) (tag payload : Nat)
    (ne : tag ≠ 0) :
    Scalar.value (advance p) (Nat.pair tag payload) = Nat.pair tag payload := by
  simpa only [drive, Scalar.correct, Part.some_inj] using frozen p tag payload ne

private theorem iterate_exact {states : Nat} (p : Program states) (n : Nat) (c : Config) :
    Scalar.value mask (((Scalar.value (advance p))^[n]) (running c)) =
      terminal (run p n c) := by
  induction n generalizing c with
  | zero => simp [mask, terminal, running, choose, fst, lit, run]
  | succ n ih =>
    have stayed (tag payload : Nat) (h : tag ≠ 0) :
        Scalar.value mask (((Scalar.value (advance p))^[n]) (Nat.pair tag payload)) =
          Nat.pair tag payload := by
      rw [Function.iterate_fixed (after_terminal p tag payload h)]
      simp [mask, choose, fst, arg, h]
    rw [Function.iterate_succ_apply, after_step, run]
    cases h : tick p c with
    | next next => exact ih next
    | invalid e => cases e <;> first | exact stayed 1 0 (by decide) | exact stayed 2 0 (by decide)
    | halt b t => cases b <;> first
        | exact stayed 4 (cells t) (by decide)
        | exact stayed 5 (cells t) (by decide)

def bounded {states : Nat} (p : Program states) : Code :=
  Scalar.code (comp mask (repeatStep (advance p)))

theorem bounded_exact {states : Nat} (p : Program states) (n : Nat) (c : Config) :
    (bounded p).eval (Nat.pair (start c) n) = Part.some (terminal (run p n c)) := by
  rw [bounded, Scalar.correct]
  simp only [comp, repeatStep, Nat.unpair_pair, start, iterate_exact]

#print axioms bounded_exact
end D5.S0.Rewriting.P4CompactReplay
