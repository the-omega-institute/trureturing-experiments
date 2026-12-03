module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion

noncomputable section
@[expose] public section
namespace Omega.SquaredOrbitLags
open Omega.Quaternion.Polynomial
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def twice (a : Int) : Int := a.add a
def square (a : Int) : Int := a.mul a

/-- Polarization splits the second harmonic into a constant, two doubled angles and a mixed term. -/
theorem square_polarization (u v x y : Int) :
    let base := (square u).add (square v)
    let first := (square u).mul ((twice (square x)).sub Int.one)
    let second := (square v).mul ((twice (square y)).sub Int.one)
    let cross := twice (twice ((u.mul v).mul (x.mul y)))
    Eq (twice (square ((u.mul x).add (v.mul y)))) (((base.add first).add second).add cross) :=
  let X := Coordinates.variables Nat.zero
  let U := X.w
  let V := X.x
  let A := X.y
  let B := X.z
  let base := U.sq.add V.sq
  let first := U.sq.mul (A.sq.double.sub .one)
  let second := V.sq.mul (B.sq.double.sub .one)
  let cross := ((U.mul V).mul (A.mul B)).double.double
  let rhs := ((base.add first).add second).add cross
  ((U.mul A).add (V.mul B)).sq.double.sound rhs (.cons u (.cons v (.cons x (.cons y .nil)))) rfl

/-- Numerator of lag four in the three signed coordinates. -/
def fourthNumerator (p q r : Int) : Int :=
  let d := (Int.one.add q).sub (twice (square p))
  let t := (r.add p).sub (twice (p.mul q))
  (t.mul ((r.add p).sub (twice (p.mul q)))).add (d.mul ((twice (square q)).sub Int.one))

def collisionValue (p q : Int) : Int :=
  let pos := twice (twice ((square p).mul q))
  let a := pos.sub ((square p).add (twice (square p)))
  let b := a.sub (twice ((square q).mul q))
  (((b.sub (twice (square q))).add q).add Int.one)

/-- Opposite signed fourth lags force the third-lag square after division by the common denominator. -/
theorem fourth_collision_residual (p q r : Int) :
    Eq ((fourthNumerator p q r).add (fourthNumerator p q r.neg))
      (twice ((square r).sub (collisionValue p q))) :=
  let X := Coordinates.variables Nat.zero
  let P := X.w
  let Q := X.x
  let R := X.y
  let d := (Expr.one.add Q).sub P.sq.double
  let numerator := fun a : Expr => (((a.add P).sub (P.mul Q).double).sq).add (d.mul (Q.sq.double.sub .one))
  let pos := (P.sq.mul Q).double.double
  let a := pos.sub (P.sq.add P.sq.double)
  let b := a.sub (Q.sq.mul Q).double
  let value := ((b.sub Q.sq.double).add Q).add .one
  ((numerator R).add (numerator R.neg)).sound ((R.sq.sub value).double) (.cons p (.cons q (.cons r .nil))) rfl

end Omega.SquaredOrbitLags
