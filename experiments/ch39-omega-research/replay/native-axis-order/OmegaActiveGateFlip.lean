module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion

/-! A sign cut on either side of a depth-two native quaternion word. -/
noncomputable section
@[expose] public section
namespace Omega.ActiveGateFlip

open _root_.Omega.Bool
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

structure Signs where
  x : Bool
  y : Bool
  z : Bool

inductive Axis where
  | x | y | z

def Signs.flip (s : Signs) (a : Axis) : Signs :=
  Axis.rec ⟨s.x.not, s.y, s.z⟩ ⟨s.x, s.y.not, s.z⟩ ⟨s.x, s.y, s.z.not⟩ a

def signedUnit (b : Bool) : Int := Bool.rec Int.one Int.one.neg b

def Signs.gate (s : Signs) : Quaternion :=
  ⟨Int.one, signedUnit s.x, signedUnit s.y, signedUnit s.z⟩

def two : Nat := Nat.succ (Nat.succ Nat.zero)

def activeSide (first second : Signs) : Bool :=
  Nat.beq (second.gate.mul first.gate).w.natAbs two

def mismatch (a b : Bool) : Nat := Bool.rec Nat.zero (Nat.succ Nat.zero) (Bool.beq a b).not

def distance (a b : Signs) : Nat :=
  (mismatch a.x b.x).add ((mismatch a.y b.y).add (mismatch a.z b.z))

private structure Table (α : Type) where
  off : α
  on : α

private def bits {α : Type} (f : Bool → α) : Table α := ⟨f false, f true⟩

private theorem atBit {α : Type} {f g : Bool → α} (h : Eq (bits f) (bits g)) (b : Bool) :
    Eq (f b) (g b) :=
  Bool.rec (motive := fun b => Eq (f b) (g b)) (congrArg Table.off h) (congrArg Table.on h) b

private def allSigns {α : Type} (f : Signs → α) : Table (Table (Table α)) :=
  bits fun x => bits fun y => bits fun z => f ⟨x, y, z⟩

private theorem atSigns {α : Type} {f g : Signs → α} (h : Eq (allSigns f) (allSigns g)) (s : Signs) :
    Eq (f s) (g s) :=
  atBit (atBit (atBit h s.x) s.y) s.z

private def wordTable {α : Type} (f : Signs → Signs → α) :=
  allSigns fun a => allSigns (f a)

private theorem atWord {α : Type} {f g : Signs → Signs → α}
    (h : Eq (wordTable f) (wordTable g)) (a b : Signs) : Eq (f a b) (g a b) :=
  atSigns (atSigns h a) b

theorem scalar_from_distance (first second : Signs) :
    Eq (second.gate.mul first.gate).w
      (((Int.ofNat two).mul (Int.ofNat (distance first second))).sub (Int.ofNat two)) :=
  atWord (f := fun a b => (b.gate.mul a.gate).w)
    (g := fun a b => ((Int.ofNat two).mul (Int.ofNat (distance a b))).sub (Int.ofNat two))
    rfl first second

private def flipFirst (axis : Axis) (a b : Signs) := activeSide (a.flip axis) b
private def flipSecond (axis : Axis) (a b : Signs) := activeSide a (b.flip axis)
private def complement (a b : Signs) := (activeSide a b).not

theorem flip_first (first second : Signs) (axis : Axis) :
    Eq (activeSide (first.flip axis) second) (activeSide first second).not :=
  let cert := Axis.rec (motive := fun i => Eq (wordTable (flipFirst i)) (wordTable complement))
    rfl rfl rfl axis
  atWord cert first second

theorem flip_second (first second : Signs) (axis : Axis) :
    Eq (activeSide first (second.flip axis)) (activeSide first second).not :=
  let cert := Axis.rec (motive := fun i => Eq (wordTable (flipSecond i)) (wordTable complement))
    rfl rfl rfl axis
  atWord cert first second

structure Address where
  leftFirst : Signs
  leftSecond : Signs
  rightFirst : Signs
  rightSecond : Signs

inductive Beat where
  | leftFirst | leftSecond | rightFirst | rightSecond

def Address.active (a : Address) : Bool :=
  (activeSide a.leftFirst a.leftSecond).and (activeSide a.rightFirst a.rightSecond)

def Address.flip (a : Address) (beat : Beat) (axis : Axis) : Address :=
  Beat.rec {a with leftFirst := a.leftFirst.flip axis} {a with leftSecond := a.leftSecond.flip axis}
    {a with rightFirst := a.rightFirst.flip axis} {a with rightSecond := a.rightSecond.flip axis} beat

private theorem leftDies (x y : Bool) : Eq (x.and y) true → Eq (x.not.and y) false :=
  Bool.rec (motive := fun a => Eq (a.and y) true → Eq (a.not.and y) false)
    (fun h => @Eq.rec Bool false (fun b _ => Bool.rec (motive := fun _ => Prop)
      (Eq false false) (Eq (true.and y) false) b) rfl true h)
    (fun _ => rfl) x

private theorem rightDies (x y : Bool) : Eq (x.and y) true → Eq (x.and y.not) false :=
  Bool.rec (motive := fun a => Eq (a.and y) true → Eq (a.and y.not) false)
    (fun _ => rfl) (fun h => congrArg Bool.not h) x

theorem flip_active_address (a : Address) (beat : Beat) (axis : Axis)
    (h : Eq a.active true) : Eq (a.flip beat axis).active false :=
  let l := activeSide a.leftFirst a.leftSecond
  let r := activeSide a.rightFirst a.rightSecond
  Beat.rec (motive := fun i => Eq (a.flip i axis).active false)
    ((congrArg (fun (b : Bool) => b.and r) (flip_first a.leftFirst a.leftSecond axis)).trans (leftDies l r h))
    ((congrArg (fun (b : Bool) => b.and r) (flip_second a.leftFirst a.leftSecond axis)).trans (leftDies l r h))
    ((congrArg (fun (b : Bool) => l.and b) (flip_first a.rightFirst a.rightSecond axis)).trans (rightDies l r h))
    ((congrArg (fun (b : Bool) => l.and b) (flip_second a.rightFirst a.rightSecond axis)).trans (rightDies l r h))
    beat

def Signs.pure (s : Signs) : Quaternion :=
  ⟨Int.zero, signedUnit s.x, signedUnit s.y, signedUnit s.z⟩

def Signs.opposite (s : Signs) : Signs := ⟨s.x.not, s.y.not, s.z.not⟩

def Signs.same (s t : Signs) : Bool :=
  (s.x.beq t.x).and ((s.y.beq t.y).and (s.z.beq t.z))

/-- The reference pair and its simultaneous negative form one class. -/
def inClass (l r s t : Signs) : Bool :=
  ((s.same l).and (t.same r)).or ((s.same l.opposite).and (t.same r.opposite))

/-- The integer numerator of the cube-pair incidence test, with its norm term. -/
def incidenceResidual (x : Quaternion) (s t : Signs) : Int :=
  (((x.conj.mul s.pure).mul x).dot t.pure).add (x.dot x)

private def isZero (a : Nat) : Bool := Nat.rec true (fun _ _ => false) a

private theorem eliminateFalse {P : Prop} (h : Eq false true) : P :=
  @Eq.rec Bool false (fun b _ => Bool.rec (motive := fun _ => Prop) (Eq false false) P b)
    rfl true h

private theorem zeroOfTest (a : Nat) : Eq (isZero a) true → Eq a Nat.zero :=
  Nat.rec (motive := fun n => Eq (isZero n) true → Eq n Nat.zero)
    (fun _ => rfl) (fun _ _ h => eliminateFalse h) a

private theorem exactIncidence (x : Quaternion) (l r : Signs)
    (cert : Eq (wordTable fun s t => isZero (incidenceResidual x s t).natAbs)
               (wordTable (inClass l r))) (s t : Signs) :
    Iff (Eq (incidenceResidual x s t) Int.zero) (Eq (inClass l r s t) true) :=
  let atPair := atWord cert s t
  ⟨fun h => atPair.symm.trans (congrArg (fun (i : Int) => isZero i.natAbs) h),
   fun h => Int.natAbs_eq_zero.mp (zeroOfTest _ (atPair.trans h))⟩

def plusTwo : Int := Int.ofNat two
def minusThree : Int := (Int.one.add plusTwo).neg

def offsetRay : Quaternion := ⟨Int.one, Int.zero, plusTwo, plusTwo⟩
def prefixRateRay : Quaternion := ⟨Int.one, plusTwo, plusTwo, minusThree⟩
def allRateRay : Quaternion := ⟨Int.one, minusThree, plusTwo, plusTwo.neg⟩

theorem isolate_offset (s t : Signs) :
    Iff (Eq (incidenceResidual offsetRay s t) Int.zero)
      (Eq (inClass ⟨true, false, true⟩ ⟨true, true, false⟩ s t) true) :=
  exactIncidence offsetRay ⟨true, false, true⟩ ⟨true, true, false⟩ rfl s t

theorem isolate_prefix_rate (s t : Signs) :
    Iff (Eq (incidenceResidual prefixRateRay s t) Int.zero)
      (Eq (inClass ⟨true, false, false⟩ ⟨true, false, true⟩ s t) true) :=
  exactIncidence prefixRateRay ⟨true, false, false⟩ ⟨true, false, true⟩ rfl s t

theorem isolate_all_rate (s t : Signs) :
    Iff (Eq (incidenceResidual allRateRay s t) Int.zero)
      (Eq (inClass ⟨true, true, true⟩ ⟨false, true, true⟩ s t) true) :=
  exactIncidence allRateRay ⟨true, true, true⟩ ⟨false, true, true⟩ rfl s t


/-- A negative product of the three signs is encoded by true. -/
def Signs.odd (s : Signs) : Bool := (((s.x.beq s.y).not).beq s.z).not

def equalInt (a b : Int) : Bool := Nat.beq (a.sub b).natAbs Nat.zero

/-- The normalized imaginary coordinates are tested by cross multiplication. -/
def wordHasVertex (first second target : Signs) : Bool :=
  let q := second.gate.mul first.gate
  (activeSide first second).and
    ((equalInt q.x (q.w.mul (signedUnit target.x))).and
     ((equalInt q.y (q.w.mul (signedUnit target.y))).and
      (equalInt q.z (q.w.mul (signedUnit target.z)))))

def indicator (b : Bool) : Nat := Bool.rec Nat.zero Nat.zero.succ b

def sumBit (f : Bool → Nat) : Nat := (f false).add (f true)

/-- Number of first sign triples realizing the target at a prescribed second triple. -/
def vertexMultiplicity (second target : Signs) : Nat :=
  sumBit fun x => sumBit fun y => sumBit fun z =>
    indicator (wordHasVertex ⟨x, y, z⟩ second target)

/-- The ordered Hamilton gate reaches each vertex of the opposite sign-product parity once. -/
theorem count_first_signs (second target : Signs) :
    Eq (vertexMultiplicity second target) (indicator ((second.odd.beq target.odd).not)) :=
  atWord (f := vertexMultiplicity)
    (g := fun s t => indicator ((s.odd.beq t.odd).not)) rfl second target


/-- Integer representatives of half and quarter turns about the third axis. -/
def zHalf : Quaternion := ⟨Int.zero, Int.zero, Int.zero, Int.one⟩
def zQuarter : Quaternion := ⟨Int.one, Int.zero, Int.zero, Int.one.neg⟩

private theorem rotateWitness :
    Eq ((zHalf.mul offsetRay).mul zQuarter) prefixRateRay.neg := rfl

theorem turn_offset_to_prefix_ray :
    Eq ((zHalf.mul offsetRay).mul zQuarter) prefixRateRay.neg := rotateWitness

end Omega.ActiveGateFlip
