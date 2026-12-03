module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion

noncomputable section
@[expose] public section
namespace Omega.NativeWindow
open Omega.Quaternion.Polynomial
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def twice (x : Int) : Int := x.add x
def four (x : Int) : Int := twice (twice x)
def triple (x : Int) : Int := (twice x).add x

/-- The six unordered pair masses decompose the ordered product of the three one-sided classes. -/
theorem class_partition (axes halves : Int) :
    let scalar := axes
    let pure := triple axes
    let half := four halves
    let same := ((scalar.mul scalar).add (pure.mul pure)).add (half.mul half)
    let mixed := twice (((scalar.mul pure).add (scalar.mul half)).add (pure.mul half))
    Eq (same.add mixed) ((four (axes.add halves)).mul (four (axes.add halves))) :=
  let X := Coordinates.variables Nat.zero
  let A := X.w
  let B := X.x
  let P := A.double.add A
  let H := B.double.double
  let same := (A.sq.add P.sq).add H.sq
  let mixed := (((A.mul P).add (A.mul H)).add (P.mul H)).double
  (same.add mixed).sound ((A.add B).double.double.sq) (.cons axes (.cons halves .nil)) rfl

def num (s p a : Int) : Int := four ((s.mul p).mul a)
def den (s p a : Int) : Int := p.add (four (((Int.one.sub p).add (s.mul p)).mul a))

/-- Clearing the two denominators compares the zero-branch fractions at different apertures. -/
theorem aperture_difference (s p a b : Int) :
    Eq (((num s p a).mul (den s p b)).sub ((num s p b).mul (den s p a)))
      ((four (s.mul (p.mul p))).mul (a.sub b)) :=
  let X := Coordinates.variables Nat.zero
  let S := X.w
  let P := X.x
  let A := X.y
  let B := X.z
  let n := fun v : Expr => ((S.mul P).mul v).double.double
  let slope := (Expr.one.sub P).add (S.mul P)
  let d := fun v : Expr => P.add ((slope.mul v).double.double)
  (((n A).mul (d B)).sub ((n B).mul (d A))).sound
    (((S.mul P.sq).double.double).mul (A.sub B)) (.cons s (.cons p (.cons a (.cons b .nil)))) rfl

end Omega.NativeWindow
