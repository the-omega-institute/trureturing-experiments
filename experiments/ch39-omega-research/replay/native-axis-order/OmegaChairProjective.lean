module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion.Polynomial

noncomputable section
@[expose] public section
namespace Omega.ChairProjective
open Omega.Quaternion.Polynomial
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def inc (n : Int) := n.add Int.one
def twice (n : Int) := n.add n
def triple (n : Int) := (twice n).add n
def arcDot (n : Int) := (n.mul (inc n)).add (twice Int.one)

/-- The square of the cross-product length of successive (1,1,n) rays is two. -/
theorem constant_ground_separation (n : Int) :
    Eq (((inc n).sub n).mul ((inc n).sub n) |>.add ((n.sub (inc n)).mul (n.sub (inc n))))
      (twice Int.one) :=
  let z := Expr.var Nat.zero
  let t := z.add .one
  ((t.sub z).sq.add (z.sub t).sq).sound Expr.one.double (.cons n .nil) rfl

/-- The ordered four-point cross-ratio for successive arc dot products, with denominators cleared. -/
theorem arc_cross_ratio (n : Int) :
    let k := inc (inc n)
    let a := arcDot n
    let b := arcDot (inc n)
    let c := arcDot k
    let d := arcDot (inc k)
    Eq ((triple (k.mul k)).mul ((c.sub a).mul (d.sub b)))
      (((twice (twice (k.mul k))).sub Int.one).mul ((c.sub b).mul (d.sub a))) :=
  let z := Expr.var Nat.zero
  let step := fun t : Expr => t.add .one
  let dot := fun t : Expr => (t.mul (step t)).add Expr.one.double
  let k := step (step z)
  let a := dot z
  let b := dot (step z)
  let c := dot k
  let d := dot (step k)
  (((k.sq.double.add k.sq).mul ((c.sub a).mul (d.sub b)))).sound
    ((k.sq.double.double.sub .one).mul ((c.sub b).mul (d.sub a))) (.cons n .nil) rfl

end Omega.ChairProjective
