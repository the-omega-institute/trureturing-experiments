import RightPadding
import D5.S0.Computability.BinaryMachine.StackSimulation
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.SCopyMovement

open Complexity
open Complexity.StackSimulation (controlEncoding main_code finish_code)
open Complexity.StackCompiler (continueInstruction write_read_of_nonempty)
open Complexity.StackEncoding (homeTape)
open private read_pad from RightPadding

/-- A successful macro becomes a continuing path of exactly its first-halt
length when its halt row is redirected. The exact source tape is retained,
including its represented blank suffix. -/
theorem continue_exact (macroMachine host : Machine)
    (rename : Fin (macroMachine.states+1) → Fin (host.states+1))
    (next : Fin (host.states+1))
    (rows : ∀ q a, host.code (rename q) a =
      continueInstruction rename next a (macroMachine.code q a))
    (steps : Nat) (start : Config macroMachine) (out : Tape)
    (short : run macroMachine steps start = none)
    (stop : run macroMachine (steps+1) start = some (true,out))
    (nonempty : out.right ≠ []) (extra : Nat) :
    run host ((steps+1)+extra) ⟨rename start.state,start.tape⟩ =
      run host extra ⟨next,out⟩ := by
  induction steps generalizing start with
  | zero =>
    cases hc : macroMachine.code start.state start.tape.read with
    | step w d q => simp only [run, hc, reduceCtorEq] at stop
    | halt b =>
      cases b
      · simp only [run, hc, Option.some.injEq, Prod.mk.injEq, Bool.false_eq_true,
          false_and] at stop
      · have eq : start.tape = out := by
          simpa only [run, hc, Option.some.injEq, Prod.mk.injEq, true_and] using stop
        have write : start.tape.write start.tape.read = out := by
          rw [write_read_of_nonempty _ (eq ▸ nonempty), eq]
        rw [show (0 : Nat)+1+extra = extra+1 by omega]
        simp only [run, rows, hc, continueInstruction, write, Tape.move]
  | succ steps ih =>
    cases hc : macroMachine.code start.state start.tape.read with
    | halt b => simp only [run, hc, reduceCtorEq] at short
    | step w d q =>
      have early : run macroMachine steps ⟨q,(start.tape.write w).move d⟩ = none := by
        simpa only [run, hc] using short
      have final : run macroMachine (steps+1) ⟨q,(start.tape.write w).move d⟩ =
          some (true,out) := by
        simpa only [run, hc] using stop
      simpa only [Nat.succ_add, run, rows, hc, continueInstruction] using
        ih ⟨q,(start.tape.write w).move d⟩ early final

private theorem home_nonempty (M : StackMachine.Machine)
    (registers : StackMachine.Registers M.stacks) (n : Nat) :
    (pad (homeTape registers) n).right ≠ [] := by
  intro h
  have head : (pad (homeTape registers) n).read = .sep := by
    rw [read_pad]
    simp [homeTape, StackEncoding.encodeRegisters]
    cases (StackEncoding.registersList registers) <;>
      simp [StackCompiler.stackPrefix, Tape.read]
  have blank : (pad (homeTape registers) n).read = .blank := by simp [Tape.read, h]
  rw [head] at blank
  cases blank

/-- The stack goto costs one original controller tick and preserves every
represented cell. -/
theorem goto_home (M : StackMachine.Machine) (q next : Fin (M.states+1))
    (op : M.code q = .goto next) (r : StackMachine.Registers M.stacks)
    (n extra : Nat) :
    run (StackSimulation.compiledController M) (extra+1)
      ⟨(controlEncoding M).encode (.main q),pad (homeTape r) n⟩ =
    run (StackSimulation.compiledController M) extra
      ⟨(controlEncoding M).encode (.main next),pad (homeTape r) n⟩ := by
  have row := main_code M q (pad (homeTape r) n).read
  rw [op] at row
  simp only [run, row, StackSimulation.compileOp, Tape.move,
    write_read_of_nonempty _ (home_nonempty M r n)]

/-- A source stack halt moves right in one continuing tick and scans the
unchanged resulting complete tape on the next tick. -/
theorem stop_home (M : StackMachine.Machine) (q : Fin (M.states+1)) (b : Bool)
    (op : M.code q = .halt b) (r : StackMachine.Registers M.stacks) (n extra : Nat) :
    run (StackSimulation.compiledController M) (extra+1)
      ⟨(controlEncoding M).encode (.main q),pad (homeTape r) n⟩ =
    if extra = 0 then none else some (b,(pad (homeTape r) n).move .right) := by
  have row := main_code M q (pad (homeTape r) n).read
  rw [op] at row
  simp only [run, row, StackSimulation.compileOp,
    write_read_of_nonempty _ (home_nonempty M r n)]
  cases extra <;> simp [run, finish_code]

#print axioms continue_exact
#print axioms goto_home
#print axioms stop_home

end Roadmap45.SCopyMovement
