module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Geometry.Cayley3D.Matrix

noncomputable section
@[expose] public section
namespace Omega.TwoPlaneOrthogonality
open Geometry.Cayley3D Quaternion.Polynomial

def blockEnergy (m : Mat3) : Int :=
  ((Int.square m.row1.x).add (Int.square m.row1.y)).add
    ((Int.square m.row2.x).add (Int.square m.row2.y))

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem cayleyBlockEnergy (d : Int) (v : Vec3) :
    let m := cayleyNum d v
    let q : Quaternion := ⟨d, v.x, v.y, v.z⟩
    Eq (blockEnergy m) ((Int.square (q.dot q)).add (Int.square m.row3.z)) :=
  let q := Coordinates.variables Nat.zero
  let values := Values.cons d (.cons v.x (.cons v.y (.cons v.z .nil)))
  let base := q.w.sq.sub (q.x.sq.add (q.y.sq.add q.z.sq))
  let xx := base.add q.x.sq.double
  let xy := ((q.x.mul q.y).sub (q.w.mul q.z)).double
  let yx := ((q.y.mul q.x).add (q.w.mul q.z)).double
  let yy := base.add q.y.sq.double
  let zz := base.add q.z.sq.double
  ((xx.sq.add xy.sq).add (yx.sq.add yy.sq)).sound ((q.dot q).sq.add zz.sq) values rfl

def sumSquares (a b c d : Int) : Int :=
  ((Int.square a).add (Int.square b)).add ((Int.square c).add (Int.square d))

def orientationErrors (a b c d : Int) : Int :=
  sumSquares ((a.add b).add (c.add d)) ((a.sub b).add (c.sub d))
    ((a.add b).sub (c.add d)) ((a.sub b).sub (c.sub d))

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem fourSignedProbes (a b c d : Int) :
    let total := sumSquares a b c d
    Eq (orientationErrors a b c d) ((total.add total).add (total.add total)) :=
  let q := Coordinates.variables Nat.zero
  let values := Values.cons a (.cons b (.cons c (.cons d .nil)))
  let pp := (q.w.add q.x).add (q.y.add q.z)
  let pm := (q.w.sub q.x).add (q.y.sub q.z)
  let mp := (q.w.add q.x).sub (q.y.add q.z)
  let mm := (q.w.sub q.x).sub (q.y.sub q.z)
  let total := (q.w.sq.add q.x.sq).add (q.y.sq.add q.z.sq)
  ((pp.sq.add pm.sq).add (mp.sq.add mm.sq)).sound total.double.double values rfl

def weightedEnergy (a b e f : Int) (m : Mat3) : Int :=
  ((((a.add e).mul (b.add f)).mul (Int.square m.row1.x)).add
    (((a.add e).mul b).mul (Int.square m.row1.y))).add
    (((a.mul (b.add f)).mul (Int.square m.row2.x)).add ((a.mul b).mul (Int.square m.row2.y)))

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
private theorem energyAboveBlock (a b e f : Int) (m : Mat3) :
    Eq ((weightedEnergy a b e f m).sub ((a.mul b).mul (blockEnergy m)))
      (((((e.mul (b.add f)).add (a.mul f)).mul (Int.square m.row1.x)).add
        ((e.mul b).mul (Int.square m.row1.y))).add ((a.mul f).mul (Int.square m.row2.x))) :=
  let weights := Coordinates.variables Nat.zero
  let entries := Coordinates.variables Nat.zero.succ.succ.succ.succ
  let A := weights.w
  let B := weights.x
  let E := weights.y
  let F := weights.z
  let X := entries.w.sq
  let Y := entries.x.sq
  let Z := entries.y.sq
  let W := entries.z.sq
  let sum := ((((A.add E).mul (B.add F)).mul X).add (((A.add E).mul B).mul Y)).add
    (((A.mul (B.add F)).mul Z).add ((A.mul B).mul W))
  let block := (X.add Y).add (Z.add W)
  let rest := (((((E.mul (B.add F)).add (A.mul F)).mul X).add ((E.mul B).mul Y))).add ((A.mul F).mul Z)
  let values := Values.cons a (.cons b (.cons e (.cons f (.cons m.row1.x
    (.cons m.row1.y (.cons m.row2.x (.cons m.row2.y .nil)))))))
  (sum.sub ((A.mul B).mul block)).sound rest values rfl

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
private theorem transferEnergy (s k x y : Int) :
    Eq ((s.sub (k.mul (x.add y))).add (k.mul y)) (s.sub (k.mul x)) :=
  let q := Coordinates.variables Nat.zero
  let values := Values.cons s (.cons k (.cons x (.cons y .nil)))
  ((q.w.sub (q.x.mul (q.y.add q.z))).add (q.x.mul q.z)).sound (q.w.sub (q.x.mul q.y)) values rfl

theorem weightedCayleyFloor (a b e f d : Int) (v : Vec3)
    (ha : Int.NonNeg a) (hb : Int.NonNeg b) (he : Int.NonNeg e) (hf : Int.NonNeg f) :
    let m := cayleyNum d v
    let q : Quaternion := ⟨d, v.x, v.y, v.z⟩
    ((a.mul b).mul (Int.square (q.dot q))).le (weightedEnergy a b e f m) :=
  let m := cayleyNum d v
  let q : Quaternion := ⟨d, v.x, v.y, v.z⟩
  let base := Int.square (q.dot q)
  let tail := Int.square m.row3.z
  let factor := a.mul b
  let energy := weightedEnergy a b e f m
  have rest := Int.nonneg_add
    (Int.nonneg_add (Int.nonneg_mul
      (Int.nonneg_add (Int.nonneg_mul he (Int.nonneg_add hb hf)) (Int.nonneg_mul ha hf))
      (Int.square_nonneg m.row1.x))
      (Int.nonneg_mul (Int.nonneg_mul he hb) (Int.square_nonneg m.row1.y)))
    (Int.nonneg_mul (Int.nonneg_mul ha hf) (Int.square_nonneg m.row2.x))
  have gap := Eq.subst (motive := Int.NonNeg) (energyAboveBlock a b e f m).symm rest
  have normalized := Eq.subst (motive := fun t : Int => Int.NonNeg (energy.sub (factor.mul t)))
    (cayleyBlockEnergy d v) gap
  Eq.subst (motive := Int.NonNeg) (transferEnergy energy factor base tail)
    (Int.nonneg_add normalized (Int.nonneg_mul (Int.nonneg_mul ha hb) (Int.square_nonneg m.row3.z)))

end Omega.TwoPlaneOrthogonality
