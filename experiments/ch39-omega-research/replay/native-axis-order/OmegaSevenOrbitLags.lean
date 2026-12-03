module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaSquaredOrbitLags

noncomputable section
@[expose] public section
namespace Omega.SquaredOrbitLags
open Omega.Quaternion.Polynomial
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

/-- Weighted variance detects whether the observable frequency collapses to one plane. -/
theorem plane_variance (u v x y : Int) :
    let mean := (u.mul x).add (v.mul y)
    let second := (u.mul (square x)).add (v.mul (square y))
    Eq (((u.add v).mul second).sub (square mean)) ((u.mul v).mul (square (x.sub y))) :=
  let X := Coordinates.variables Nat.zero
  let U := X.w
  let V := X.x
  let A := X.y
  let B := X.z
  let first := (U.mul A).add (V.mul B)
  let second := (U.mul A.sq).add (V.mul B.sq)
  (((U.add V).mul second).sub first.sq).sound ((U.mul V).mul (A.sub B).sq)
    (.cons u (.cons v (.cons x (.cons y .nil)))) rfl

/-- The difference of fourth-lag numerators when the sign of the third lag changes. -/
theorem fourth_sign_difference (p q r : Int) :
    Eq ((fourthNumerator p q r).sub (fourthNumerator p q r.neg))
      ((twice (twice (p.mul r))).mul (Int.one.sub (twice q))) :=
  let X := Coordinates.variables Nat.zero
  let P := X.w
  let Q := X.x
  let R := X.y
  let d := (Expr.one.add Q).sub P.sq.double
  let numerator := fun a : Expr => (((a.add P).sub (P.mul Q).double).sq).add (d.mul (Q.sq.double.sub .one))
  ((numerator R).sub (numerator R.neg)).sound
    (((P.mul R).double.double).mul (Expr.one.sub Q.double)) (.cons p (.cons q (.cons r .nil))) rfl

end Omega.SquaredOrbitLags
