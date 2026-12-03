module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion

noncomputable section
@[expose] public section
namespace Omega.OrbitDifference
open Omega.Quaternion.Polynomial
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def triple (x : Int) : Int := (x.add x).add x
def six (x : Int) : Int := (triple x).add (triple x)
def cube (x : Int) : Int := (x.mul x).mul x
def delta (a b c d : Int) : Int := ((a.sub (triple b)).add (triple c)).sub d

/-- The four alternating binomial weights integrate constants and the first two powers equally. -/
theorem moment_cancellation (x h : Int) :
    let b := x.sub h
    let c := b.sub h
    let d := c.sub h
    And (Eq (delta Int.one Int.one Int.one Int.one) Int.zero)
      (And (Eq (delta x b c d) Int.zero) (Eq (delta (x.mul x) (b.mul b) (c.mul c) (d.mul d)) Int.zero)) :=
  let X := Coordinates.variables Nat.zero
  let A := X.w
  let H := X.x
  let B := A.sub H
  let C := B.sub H
  let D := C.sub H
  let values := Values.cons x (.cons h .nil)
  let diff := fun a b c d : Expr => ((a.sub (b.double.add b)).add (c.double.add c)).sub d
  ⟨rfl, (diff A B C D).sound Expr.zero values rfl,
    (diff A.sq B.sq C.sq D.sq).sound Expr.zero values rfl⟩

/-- The cubic moment of the same difference of two two-node measures. -/
theorem cubic_separation (x h : Int) :
    let b := x.sub h
    let c := b.sub h
    let d := c.sub h
    Eq (delta (cube x) (cube b) (cube c) (cube d)) (six (cube h)) :=
  let X := Coordinates.variables Nat.zero
  let A := X.w
  let H := X.x
  let B := A.sub H
  let C := B.sub H
  let D := C.sub H
  let power := fun t : Expr => t.sq.mul t
  let timesThree := fun t : Expr => t.double.add t
  let lhs := (((power A).sub (timesThree (power B))).add (timesThree (power C))).sub (power D)
  lhs.sound (timesThree (power H)).double (.cons x (.cons h .nil)) rfl

end Omega.OrbitDifference
