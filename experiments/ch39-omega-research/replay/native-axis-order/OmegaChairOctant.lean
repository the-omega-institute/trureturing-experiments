module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaHurwitzTransitions

noncomputable section
@[expose] public section
namespace Omega.ChairOctant
open Omega.HurwitzTransitions
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

abbrev Digit := HurwitzTransitions.Signs

def sameBit (a b : Bool) : Bool := Bool.rec b.not b a
def same (a b : Digit) : Bool := (sameBit a.x b.x).and ((sameBit a.y b.y).and (sameBit a.z b.z))
def zeroD : Digit := ⟨Bool.false,Bool.false,Bool.false⟩
def floorD : Digit := ⟨Bool.true,Bool.true,Bool.false⟩
def poleD : Digit := ⟨Bool.false,Bool.false,Bool.true⟩

/-- Certified odd first disagreement at digit 1 or 3; a four-digit equality contributes zero. -/
def oddThroughFour (a b c d : Bool) : Bool :=
  a.and (b.not.or (c.and d.not))

def markedCount (first : Digit) : Nat :=
  sumBit fun x => sumBit fun y => sumBit fun z =>
    indicator (oddThroughFour (same first floorD) (same zeroD zeroD) (same zeroD zeroD)
      (same zeroD ⟨x,y,z⟩))

/-- On the three fixed address digits, seven of eight fourth digits separate the floor and pole. -/
theorem marked_counts :
    And (Eq (markedCount floorD) (four.add (two.add Nat.zero.succ))) (Eq (markedCount poleD) Nat.zero) :=
  ⟨rfl,rfl⟩

def axis1 : Quaternion := ⟨Int.zero,Int.one,Int.zero,Int.zero⟩
def axis2 : Quaternion := ⟨Int.zero,Int.zero,Int.one,Int.zero⟩
def axis3 : Quaternion := ⟨Int.zero,Int.zero,Int.zero,Int.one⟩
def gram (a b c : Quaternion) : Int :=
  let aa := a.dot a
  let bb := b.dot b
  let cc := c.dot c
  let ab := a.dot b
  let ac := a.dot c
  let bc := b.dot c
  let one := aa.mul ((bb.mul cc).sub (bc.mul bc))
  let two := ab.mul ((ab.mul cc).sub (bc.mul ac))
  let three := ac.mul ((ab.mul bc).sub (bb.mul ac))
  (one.sub two).add three

/-- The primitive representatives of the two chapter paths have different Gram determinants. -/
theorem octant_gram :
    And (Eq (gram axis1 (axis1.add axis2) axis2) Int.zero) (Eq (gram axis1 axis3 axis2) Int.one) :=
  ⟨rfl,rfl⟩

end Omega.ChairOctant
