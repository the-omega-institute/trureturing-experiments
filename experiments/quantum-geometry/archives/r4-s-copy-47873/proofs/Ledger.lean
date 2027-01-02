import ExactEmptyPop
import D5.S0.Rewriting.TypedSKExecutableAcceptance

set_option autoImplicit false

namespace Roadmap45.SCopyMovement

open D5.S0.Computability
open D5.S0.Rewriting.TypedSKSharedLoop (machine original source)
open D5.S0.Rewriting.TypedSKCodec (encodeInput)
open D5.S0.Rewriting.TypedSK (Ty Term identity)
open Complexity (Symbol)
open Complexity.StackSimulation (controlEncoding compiledController)
open Complexity.StackEncoding (homeTape before suffix)
open Complexity.StackCompiler (stackPrefix)

abbrev StackConfig := Complexity.StackMachine.Config machine
abbrev Code := Complexity.StackMachine.Instruction machine.stacks machine.states
abbrev Row := Fin (machine.states+1) → Code

def copyContext := let a := Ty.atom 0
  [a, .arr a (.arr a a), .arr a a]
def copyWord := let a := Ty.atom 0
  encodeInput copyContext (.app (.app (.app (.s a a a) (.var 1)) (.var 2))
    (.app (identity a) (.var 0)))
def finalWord := encodeInput copyContext (.app (.app (.var 1) (.var 0)) (.app (.var 2) (.var 0)))

structure Point where
  c : StackConfig
  padding : Nat
  spent : Nat

def start : Point := ⟨Complexity.StackMachine.initial machine copyWord, 0, 0⟩

def home (p : Point) : Complexity.Config original :=
  ⟨(controlEncoding machine).encode (.main p.c.state),pad (homeTape p.c.registers) p.padding⟩

def transfer (row : Row) (p : Point) : Option Point :=
  let r := p.c.registers
  let set := Complexity.StackMachine.set r
  match row p.c.state with
  | .goto q => some ⟨⟨q,r⟩,p.padding,p.spent+1⟩
  | .push k b q =>
    let width := (stackPrefix (before r k)).length + 1 + (suffix r k).length
    some ⟨⟨q,set k (b::r k)⟩,p.padding-1,p.spent+(2*width+7)⟩
  | .pop k e z o =>
    let width := (stackPrefix (before r k)).length
    match r k with
    | [] => some ⟨⟨e,r⟩,p.padding,p.spent+(2*width+8)⟩
    | b::bits =>
      let size := (suffix r k).tail.length
      some ⟨⟨if b then o else z,set k bits⟩,max 2 (p.padding+1),
        p.spent+(2*width+4*size+13)⟩
  | .halt _ | .peek .. => none

def PushRule : Prop :=
  ∀ (M : Complexity.StackMachine.Machine) (q next : Fin (M.states+1)) (k : Fin (M.stacks+1))
    (b : Bool), M.code q = .push k b next →
    ∀ (r : Complexity.StackMachine.Registers M.stacks) (n extra : Nat),
    Complexity.run (compiledController M)
      ((2*((stackPrefix (before r k)).length + 1 + (suffix r k).length)+7)+extra)
      ⟨(controlEncoding M).encode (.main q),pad (homeTape r) n⟩ =
    Complexity.run (compiledController M) extra
      ⟨(controlEncoding M).encode (.main next),
       pad (homeTape (Complexity.StackMachine.set r k (b::r k))) (n-1)⟩

def Certified (p q : Point) : Prop :=
  p.spent ≤ q.spent ∧ ∀ fuel : Nat,
    Complexity.run original ((q.spent-p.spent)+fuel) (home p) =
      Complexity.run original fuel (home q)

theorem Certified.join {p q t : Point} (a : Certified p q) (b : Certified q t) :
    Certified p t := by
  refine ⟨Nat.le_trans a.1 b.1, fun fuel => ?_⟩
  have hp := a.1
  have hq := b.1
  rw [show t.spent-p.spent+fuel = (q.spent-p.spent)+(t.spent-q.spent+fuel) by omega]
  exact (a.2 _).trans (b.2 fuel)

theorem transfer_certified (push : PushRule) (row : Row) (ok : ∀ q, row q = machine.code q)
    (p q : Point) (step : transfer row p = some q) : Certified p q := by
  unfold transfer at step
  rw [ok] at step
  cases h : machine.code p.c.state with
  | halt b => simp only [h, reduceCtorEq] at step
  | peek k e z o => simp only [h, reduceCtorEq] at step
  | goto next =>
    simp only [h, Option.some.injEq] at step
    subst q
    refine ⟨by simp, fun fuel => ?_⟩
    simp only [Nat.add_sub_cancel_left, Nat.add_comm 1 fuel]
    exact goto_home machine p.c.state next h p.c.registers p.padding fuel
  | push k b next =>
    simp only [h, Option.some.injEq] at step
    subst q
    refine ⟨by simp, fun fuel => ?_⟩
    simp only [Nat.add_sub_cancel_left]
    exact push machine p.c.state next k b h p.c.registers p.padding fuel
  | pop k e z o =>
    cases hr : p.c.registers k with
    | nil =>
      simp only [h,hr,Option.some.injEq] at step
      subst q
      refine ⟨by simp, fun fuel => ?_⟩
      simp only [Nat.add_sub_cancel_left]
      exact pop_empty_home machine p.c.state e z o k h p.c.registers hr p.padding fuel
    | cons b bits =>
      simp only [h,hr,Option.some.injEq] at step
      subst q
      refine ⟨by simp, fun fuel => ?_⟩
      simp only [Nat.add_sub_cancel_left]
      exact pop_bit_home machine p.c.state e z o k h p.c.registers b bits hr p.padding fuel

def block (row : Row) : Nat → Point → Option Point
  | 0, p => transfer row p
  | n+1, p =>
    match block row n p with
    | some mid => block row n mid
    | none => none

theorem block_certified (push : PushRule) (row : Row) (ok : ∀ q, row q = machine.code q)
    (n : Nat) (p q : Point) (step : block row n p = some q) : Certified p q := by
  induction n generalizing p q with
  | zero => exact transfer_certified push row ok p q step
  | succ n ih =>
    unfold block at step
    cases h : block row n p with
    | none => simp only [h,reduceCtorEq] at step
    | some mid =>
      have tail : block row n mid = some q := by simpa only [h] using step
      exact (ih p mid h).join (ih mid q tail)

#print axioms block_certified

end Roadmap45.SCopyMovement
