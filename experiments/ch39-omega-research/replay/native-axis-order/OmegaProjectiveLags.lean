module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion

noncomputable section
@[expose] public section
namespace Omega.ProjectiveLags
open Omega.Quaternion.Polynomial
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def fourthCollision (t r u : Int) : Int :=
  (t.mul u).sub ((t.sub r).mul (t.sub (r.add r)))

def fifthCollision (t r u : Int) : Int :=
  ((t.add r).mul u).sub ((t.sub r).mul (t.sub r))

/-- Resultant of the two opposite-sign collisions in homogeneous coordinates. -/
theorem collision_elimination (t r u : Int) :
    Eq ((t.mul (fifthCollision t r u)).sub ((t.add r).mul (fourthCollision t r u)))
      (((r.add r).mul r).neg.mul (t.sub r)) :=
  let X := Coordinates.variables Nat.zero
  let T := X.w
  let R := X.x
  let U := X.y
  let fourth := (T.mul U).sub ((T.sub R).mul (T.sub R.double))
  let fifth := ((T.add R).mul U).sub (T.sub R).sq
  ((T.mul fifth).sub ((T.add R).mul fourth)).sound
    ((R.double.mul R).neg.mul (T.sub R)) (.cons t (.cons r (.cons u .nil))) rfl

def two : Int := Int.one.add Int.one
def three : Int := two.add Int.one
def four : Int := two.add two
def eight : Int := four.add four

/-- For r=1/4 and u=3/8 the fourth collision holds and the fifth residual is −6 at scale eight. -/
theorem four_lag_witness :
    And (Eq (fourthCollision eight two three) Int.zero)
      (Eq (fifthCollision eight two three) (two.mul three).neg) := ⟨rfl,rfl⟩

end Omega.ProjectiveLags
