module
prelude
public import OmegaInit.Data.Nat.Basic

/-! Two noisy readings on the four quarter phases share a hidden phase.
A single reading adds the number of successes in two independent fair bits
modulo four. Each shift is weighted by its natural ticket multiplicity. -/
noncomputable section
@[expose] public section

namespace Omega.SharedQuarterPhase

inductive Phase where
  | zero | one | two | three

def next : Phase → Phase
  | .zero => .one | .one => .two | .two => .three | .three => .zero

def opposite (x : Phase) := next (next x)
def previous (x : Phase) := next (opposite x)

def noise : Phase → _root_.Nat
  | .zero => 1 | .one => 2 | .two => 1 | .three => 0

/-- Counts in the four hidden phases, in the order x, x+2, x+1, x-1. -/
def combine (mass : Phase → _root_.Nat) (x : Phase) (a b c d : _root_.Nat) :=
  ((((mass x).mul a).add ((mass (opposite x)).mul b)).add
    ((mass (next x)).mul c)).add ((mass (previous x)).mul d)

def single (mass : Phase → _root_.Nat) (x : Phase) :=
  combine mass x (noise .zero) (noise .two) (noise .three) (noise .one)

/-- Count ordered pairs of readings (x, x+offset) with independent noises. -/
def shared (mass : Phase → _root_.Nat) (x offset : Phase) :=
  combine mass x ((noise .zero).mul (noise offset))
    ((noise .two).mul (noise (opposite offset)))
    ((noise .three).mul (noise (previous offset)))
    ((noise .one).mul (noise (next offset)))

def evenPhase : Phase → _root_.Nat
  | .zero => 1 | .one => 0 | .two => 1 | .three => 0

def oddPhase : Phase → _root_.Nat
  | .zero => 0 | .one => 1 | .two => 0 | .three => 1

theorem singleParityCollision (x : Phase) : Eq (single evenPhase x) (single oddPhase x) :=
  match x with
  | .zero => rfl | .one => rfl | .two => rfl | .three => rfl

theorem sharedParitySeparation :
    And (Eq (shared evenPhase .zero .zero) 2) (Eq (shared oddPhase .zero .zero) 4) :=
  ⟨rfl, rfl⟩

/-- The diagonal and opposite cells determine four times each hidden count. -/
theorem recoverFour (mass : Phase → _root_.Nat) (x : Phase) :
    Eq ((shared mass x .zero).sub (shared mass x .two)) ((mass (previous x)).mul 4) :=
  Nat.add_sub_cancel_left _ _

private theorem cancelFour (n m : _root_.Nat) :
    Eq ((4 : _root_.Nat).mul n) ((4 : _root_.Nat).mul m) → Eq n m :=
  match n, m with
  | .zero, .zero => fun _ => rfl
  | .succ _, .zero => fun eq => False.elim (Nat.succ_ne_zero _ eq)
  | .zero, .succ _ => fun eq => False.elim (Nat.succ_ne_zero _ eq.symm)
  | .succ a, .succ b => fun eq =>
    congrArg _root_.Nat.succ (cancelFour a b (Nat.add_right_cancel (m := 4) eq))

/-- Equal diagonal and opposite counts suffice for pointwise equality of the
underlying histograms. Each law uses the same units for its input counts. -/
theorem sharedIdentifies (m n : Phase → _root_.Nat)
    (diagonal : ∀ x, Eq (shared m x .zero) (shared n x .zero))
    (opposites : ∀ x, Eq (shared m x .two) (shared n x .two)) (x : Phase) :
    Eq (m x) (n x) :=
  let recovered (q : Phase) : Eq (m (previous q)) (n (previous q)) :=
    let agree := (congrArg (fun a : _root_.Nat => a.sub (shared m q .two)) (diagonal q)).trans
      (congrArg (fun b : _root_.Nat => (shared n q .zero).sub b) (opposites q))
    let scaled := (recoverFour m q).symm.trans (agree.trans (recoverFour n q))
    cancelFour _ _ ((Nat.mul_comm 4 _).trans (scaled.trans (Nat.mul_comm _ 4)))
  match x with
  | .zero => recovered .one | .one => recovered .two
  | .two => recovered .three | .three => recovered .zero

end Omega.SharedQuarterPhase
