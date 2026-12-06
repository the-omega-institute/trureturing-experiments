module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion

noncomputable section
@[expose] public section
namespace Omega.HurwitzTransitions

open _root_.Omega.Bool
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def two : Nat := Nat.zero.succ.succ
def four : Nat := two.add two
def eight : Nat := four.add four

structure Signs where
  x : Bool
  y : Bool
  z : Bool

inductive Axis where
  | scalar | i | j | k

inductive State where
  | axis (coordinate : Axis) (negative : Bool)
  | half (scalarNegative : Bool) (imaginary : Signs)

def signed (negative : Bool) (magnitude : Int) : Int :=
  Bool.rec magnitude magnitude.neg negative

/-- Twice the native positive-scalar unit determined by the imaginary signs. -/
def gate (s : Signs) : Quaternion :=
  ⟨Int.one, signed s.x Int.one, signed s.y Int.one, signed s.z Int.one⟩

def axisRepresentative (a : Axis) (b : Bool) : Quaternion :=
  let v := signed b (Int.ofNat two)
  let o := Int.zero
  Axis.rec ⟨v,o,o,o⟩ ⟨o,v,o,o⟩ ⟨o,o,v,o⟩ ⟨o,o,o,v⟩ a

/-- Every Hurwitz unit is represented in units of one half. -/
def representative (s : State) : Quaternion :=
  State.rec axisRepresentative (fun b signs => {gate signs with w := signed b Int.one}) s

def nextNumerator (s : State) (g : Signs) : Quaternion :=
  (gate g).mul (representative s)

def sizeIs (q : Int) (n : Nat) : Bool := Nat.beq q.natAbs n

/-- A quarter-unit representation of one of the eight coordinate quaternions. -/
def isAxis (q : Quaternion) : Bool :=
  let atOrigin := fun x : Int => sizeIs x Nat.zero
  let axis := fun w x y z : Int =>
    (sizeIs w four).and ((atOrigin x).and ((atOrigin y).and (atOrigin z)))
  ((axis q.w q.x q.y q.z).or (axis q.x q.w q.y q.z)).or
    ((axis q.y q.w q.x q.z).or (axis q.z q.w q.x q.y))

/-- A quarter-unit representation of one of the sixteen half-integer quaternions. -/
def isHalf (q : Quaternion) : Bool :=
  (sizeIs q.w two).and ((sizeIs q.x two).and ((sizeIs q.y two).and (sizeIs q.z two)))

def negative (q : Int) : Bool := Int.rec (fun _ => false) (fun _ => true) q

/-- Decode the denominator-four product into a denominator-two group state. -/
def decode (q : Quaternion) : State :=
  let coordinate := Bool.rec
    (Bool.rec (Bool.rec Axis.k Axis.j (sizeIs q.y four)) Axis.i (sizeIs q.x four))
    Axis.scalar (sizeIs q.w four)
  let sign := Axis.rec (negative q.w) (negative q.x) (negative q.y) (negative q.z) coordinate
  Bool.rec (.axis coordinate sign)
    (.half (negative q.w) ⟨negative q.x,negative q.y,negative q.z⟩) (isHalf q)

def next (s : State) (g : Signs) : State := decode (nextNumerator s g)

def indicator (b : Bool) : Nat := Bool.rec Nat.zero Nat.zero.succ b
def sumBit (f : Bool → Nat) : Nat := (f false).add (f true)

def count (kind : Quaternion → Bool) (s : State) : Nat :=
  sumBit fun x => sumBit fun y => sumBit fun z =>
    indicator (kind (nextNumerator s ⟨x,y,z⟩))

structure Counts where
  axes : Nat
  halves : Nat

def counts (s : State) : Counts := ⟨count isAxis s, count isHalf s⟩

private structure Both (α : Type) where
  off : α
  on : α

private def tabulate {α : Type} (f : Bool → α) : Both α := ⟨f false,f true⟩

private theorem atBit {α : Type} {f g : Bool → α}
    (h : Eq (tabulate f) (tabulate g)) (b : Bool) : Eq (f b) (g b) :=
  Bool.rec (motive := fun b => Eq (f b) (g b)) (congrArg Both.off h) (congrArg Both.on h) b

private def signTable {α : Type} (f : Signs → α) :=
  tabulate fun x => tabulate fun y => tabulate fun z => f ⟨x,y,z⟩

private theorem atSigns {α : Type} {f g : Signs → α}
    (h : Eq (signTable f) (signTable g)) (s : Signs) : Eq (f s) (g s) :=
  atBit (atBit (atBit h s.x) s.y) s.z

private structure Four (α : Type) where
  scalar : α
  i : α
  j : α
  k : α

private def axisTable {α : Type} (f : Axis → α) : Four α := ⟨f .scalar,f .i,f .j,f .k⟩

private theorem atAxis {α : Type} {f g : Axis → α}
    (h : Eq (axisTable f) (axisTable g)) (a : Axis) : Eq (f a) (g a) :=
  Axis.rec (motive := fun a => Eq (f a) (g a))
    (congrArg Four.scalar h) (congrArg Four.i h) (congrArg Four.j h) (congrArg Four.k h) a

private structure StateTable (α β : Type) where
  axes : α
  halves : β

private def states {α : Type} (f : State → α) :=
  StateTable.mk
    (axisTable fun a => tabulate fun b => f (.axis a b))
    (tabulate fun b => signTable fun s => f (.half b s))

private theorem atState {α : Type} {f g : State → α}
    (h : Eq (states f) (states g)) (s : State) : Eq (f s) (g s) :=
  State.rec (motive := fun s => Eq (f s) (g s))
    (fun a b => atBit (f := fun v => f (.axis a v)) (g := fun v => g (.axis a v))
       (atAxis (f := fun coord => tabulate fun v => f (.axis coord v))
               (g := fun coord => tabulate fun v => g (.axis coord v))
               (congrArg StateTable.axes h) a) b)
    (fun b t => atSigns (f := fun v => f (.half b v)) (g := fun v => g (.half b v))
       (atBit (f := fun v => signTable fun c => f (.half v c))
              (g := fun v => signTable fun c => g (.half v c))
              (congrArg StateTable.halves h) b) t) s

/-- Every decoded successor represents the exact ordered Hamilton product. -/
theorem next_represents_product (s : State) (g : Signs) :
    Eq (nextNumerator s g) (Quaternion.scale (Int.ofNat two) (representative (next s g))) :=
  let cert : Eq (states fun s => signTable (nextNumerator s))
                (states fun s => signTable fun t =>
                  Quaternion.scale (Int.ofNat two) (representative (next s t))) := rfl
  atSigns (atState cert s) g

theorem axis_transitions (a : Axis) (b : Bool) :
    Eq (counts (.axis a b)) ⟨Nat.zero,eight⟩ :=
  let proof := Axis.rec (motive := fun coordinate =>
    Eq (tabulate fun n => counts (.axis coordinate n))
       (tabulate fun _ => (⟨Nat.zero,eight⟩ : Counts))) rfl rfl rfl rfl a
  atBit proof b

theorem half_transitions (b : Bool) (s : Signs) :
    Eq (counts (.half b s)) ⟨four,four⟩ :=
  let cert : Eq (tabulate fun n => signTable fun t => counts (.half n t))
                (tabulate fun _ => signTable fun _ => (⟨four,four⟩ : Counts)) := rfl
  atSigns (atBit cert b) s

open Omega.Quaternion.Polynomial

/-- Apply the two proved transition rows to a population of native words. -/
def advance (c : Counts) : Counts :=
  ⟨four.mul c.halves, (eight.mul c.axes).add (four.mul c.halves)⟩

def words (depth : Nat) : Counts :=
  Nat.rec ⟨Nat.zero.succ,Nat.zero⟩ (fun _ previous => advance previous) depth

def mass (c : Counts) : Int := (Int.ofNat c.axes).add (Int.ofNat c.halves)
def bias (c : Counts) : Int := ((Int.ofNat c.axes).add (Int.ofNat c.axes)).sub (Int.ofNat c.halves)
def intPower (base : Int) (n : Nat) : Int := Nat.rec Int.one (fun _ previous => base.mul previous) n

private theorem transfer (c : Counts) :
    And (Eq (mass (advance c)) ((Int.ofNat eight).mul (mass c)))
        (Eq (bias (advance c)) ((Int.ofNat four).neg.mul (bias c))) :=
  let A : Expr := .var Nat.zero
  let H : Expr := .var Nat.zero.succ
  let F := Expr.one.double.double
  let E := F.double
  let axes := F.mul H
  let halves := (E.mul A).add (F.mul H)
  let values := Values.cons (Int.ofNat c.axes) (.cons (Int.ofNat c.halves) .nil)
  ⟨(axes.add halves).sound (E.mul (A.add H)) values rfl,
   (axes.double.sub halves).sound (F.neg.mul (A.double.sub H)) values rfl⟩

/-- At every depth the total count is 8^k and 2A-H is twice (-4)^k. -/
theorem depth_word_counts (n : Nat) :
    And (Eq (mass (words n)) (intPower (Int.ofNat eight) n))
        (Eq (bias (words n)) ((intPower (Int.ofNat four).neg n).mul (Int.ofNat two))) :=
  Nat.rec (motive := fun n =>
      And (Eq (mass (words n)) (intPower (Int.ofNat eight) n))
          (Eq (bias (words n)) ((intPower (Int.ofNat four).neg n).mul (Int.ofNat two))))
    ⟨rfl,rfl⟩
    (fun k previous =>
      let h := transfer (words k)
      ⟨h.left.trans (congrArg (Int.ofNat eight).mul previous.left),
       h.right.trans
         ((congrArg (Int.ofNat four).neg.mul previous.right).trans
          (Int.mul_assoc (Int.ofNat four).neg (intPower (Int.ofNat four).neg k) (Int.ofNat two)).symm)⟩)
    n

end Omega.HurwitzTransitions
