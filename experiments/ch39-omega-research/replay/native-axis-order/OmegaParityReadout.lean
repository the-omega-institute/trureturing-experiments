module
prelude
public import OmegaInit.Data.Nat.Basic

noncomputable section
@[expose] public section
namespace Omega.ParityReadout

open _root_.Omega.Bool
set_option autoImplicit false

set_option maxRecDepth 16000
set_option maxHeartbeats 4000000
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Nat.sub

def one : Nat := Nat.zero.succ
def two : Nat := one.succ
def three : Nat := two.succ
def six : Nat := three.add three
def seven : Nat := six.succ
def ten : Nat := seven.add three
def twelve : Nat := six.add six

/-- The ordered signed incidence counts in the real six-prime model. -/
inductive Signature where
  | empty
  | negativeOne
  | positiveOne
  | negativeTwo
  | balancedTwo
  | positiveTwo
  | oneTwo
  | twoOne
  | negativeSix
  | positiveSix
  | threeSix
  | sixThree
  | negativeTwelve
  | positiveTwelve

structure Counts where
  pos : Nat
  neg : Nat

def counts : Signature → Counts :=
  Signature.rec
    ⟨Nat.zero, Nat.zero⟩ ⟨Nat.zero, one⟩ ⟨one, Nat.zero⟩ ⟨Nat.zero, two⟩
    ⟨one, one⟩ ⟨two, Nat.zero⟩ ⟨one, two⟩ ⟨two, one⟩
    ⟨Nat.zero, six⟩ ⟨six, Nat.zero⟩ ⟨three, six⟩ ⟨six, three⟩
    ⟨Nat.zero, twelve⟩ ⟨twelve, Nat.zero⟩

def score (s : Signature) : Nat := (ten.mul (counts s).pos).add (seven.mul (counts s).neg)

def same (a b : Signature) : Bool :=
  (Nat.beq (counts a).pos (counts b).pos).and (Nat.beq (counts a).neg (counts b).neg)

def gap (a b : Signature) : Nat :=
  ((score a).sub (score b)).add ((score b).sub (score a))

def required : Bool → Nat := Bool.rec (motive := fun _ => Nat) three Nat.zero

def lower (a b : Signature) : Nat := required (same a b)

private structure Row (α : Type) where
  empty : α
  negativeOne : α
  positiveOne : α
  negativeTwo : α
  balancedTwo : α
  positiveTwo : α
  oneTwo : α
  twoOne : α
  negativeSix : α
  positiveSix : α
  threeSix : α
  sixThree : α
  negativeTwelve : α
  positiveTwelve : α

private def tabulate {α : Type} (f : Signature → α) : Row α :=
  ⟨f .empty, f .negativeOne, f .positiveOne, f .negativeTwo,
   f .balancedTwo, f .positiveTwo, f .oneTwo, f .twoOne,
   f .negativeSix, f .positiveSix, f .threeSix, f .sixThree,
   f .negativeTwelve, f .positiveTwelve⟩

private theorem atRow {α : Type} {f g : Signature → α}
    (h : Eq (tabulate f) (tabulate g)) (s : Signature) : Eq (f s) (g s) :=
  Signature.rec (motive := fun i => Eq (f i) (g i))
    (congrArg Row.empty h) (congrArg Row.negativeOne h) (congrArg Row.positiveOne h)
    (congrArg Row.negativeTwo h) (congrArg Row.balancedTwo h) (congrArg Row.positiveTwo h)
    (congrArg Row.oneTwo h) (congrArg Row.twoOne h) (congrArg Row.negativeSix h)
    (congrArg Row.positiveSix h) (congrArg Row.threeSix h) (congrArg Row.sixThree h)
    (congrArg Row.negativeTwelve h) (congrArg Row.positiveTwelve h)
    s

private theorem decompose (a b : Signature) :
    Eq (gap a b) ((lower a b).add ((gap a b).sub (lower a b))) :=
  let certificate : Eq (tabulate fun i => tabulate (gap i))
      (tabulate fun i => tabulate fun j => (lower i j).add ((gap i j).sub (lower i j))) := rfl
  atRow (atRow certificate a) b

/-- Different signed counts give readings separated by at least three of 272 units. -/
private theorem separated (a b : Signature) (h : Eq (same a b) false) :
    Nat.le three (gap a b) :=
  let bound : Nat.le (lower a b) (gap a b) :=
    Eq.subst (motive := Nat.le (lower a b)) (decompose a b).symm
      (Nat.le_add_right (lower a b) ((gap a b).sub (lower a b)))
  let rewrite : Eq (lower a b) three :=
    congrArg required h
  Eq.subst (motive := fun n => Nat.le n (gap a b)) rewrite bound

theorem distinct_scores_separated (a b : Signature) (h : Eq (same a b) false) :
    Nat.le three (gap a b) := separated a b h

/-- The two isolated integer rays have opposite single-class signatures. -/
theorem isolated_score_gap : Eq (gap .negativeOne .positiveOne) three := rfl

end Omega.ParityReadout
