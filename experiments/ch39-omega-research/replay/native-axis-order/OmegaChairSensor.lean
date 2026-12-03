module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion.Polynomial

noncomputable section
@[expose] public section
namespace Omega.ChairSensor
open Omega.Quaternion.Polynomial
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def conductorFour (a b c : Int) : Int := (a.add b).sub (c.add c)

/-- If a ≥ D-d, b ≥ 0 and c ≤ d, the conductor-four numerator is at least D-3d. -/
theorem four_margin (D d a b c : Int) :
    Eq (conductorFour a b c)
      ((((D.sub ((d.add d).add d)).add (a.sub (D.sub d))).add b).add ((d.sub c).add (d.sub c))) :=
  let vals := Values.cons D (.cons d (.cons a (.cons b (.cons c .nil))))
  let x := Coordinates.variables Nat.zero
  let z := Expr.var Nat.zero.succ.succ.succ.succ
  let t := x.x.sub z
  ((x.y.add x.z).sub z.double).sound
    ((((x.w.sub (x.x.double.add x.x)).add (x.y.sub (x.w.sub x.x))).add x.z).add t.double) vals rfl

/-- If a ≥ D-d and b ≤ d, the common conductor-eight numerator is at least D-2d. -/
theorem eight_margin (D d a b : Int) :
    Eq (a.sub b) (((D.sub (d.add d)).add (a.sub (D.sub d))).add (d.sub b)) :=
  let vals := Values.cons D (.cons d (.cons a (.cons b .nil)))
  let x := Coordinates.variables Nat.zero
  (x.y.sub x.z).sound (((x.w.sub x.x.double).add (x.y.sub (x.w.sub x.x))).add (x.x.sub x.z)) vals rfl

/-- The denominator-three endpoint sensor loses the conductor-four channel exactly. -/
theorem one_third_witness :
    Eq (conductorFour (Int.one.add Int.one) Int.zero Int.one) Int.zero :=
  let two := Int.one.add Int.one
  (congrArg (fun x : Int => x.sub two) (Int.add_zero two)).trans (Int.sub_self two)

end Omega.ChairSensor
