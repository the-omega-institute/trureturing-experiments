module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion

noncomputable section
@[expose] public section
namespace Omega.NativePellAxis
open Quaternion.Polynomial

structure Pair where
  x : Int
  y : Int

def norm (a : Int) (t : Pair) : Int :=
  (Int.square t.x).sub (a.mul (Int.square t.y))

def multiply (a : Int) (t unit : Pair) : Pair :=
  ⟨(t.x.mul unit.x).add (a.mul (t.y.mul unit.y)),
    (t.x.mul unit.y).add (t.y.mul unit.x)⟩

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
private theorem multiplyNorm (a : Int) (t unit : Pair) :
    Eq (norm a (multiply a t unit)) ((norm a t).mul (norm a unit)) :=
  let q := Coordinates.variables Nat.zero
  let A := Expr.var Nat.zero.succ.succ.succ.succ
  let values := Values.cons t.x (.cons t.y (.cons unit.x (.cons unit.y (.cons a .nil))))
  let x := (q.w.mul q.y).add (A.mul (q.x.mul q.z))
  let y := (q.w.mul q.z).add (q.x.mul q.y)
  let n := fun (u v : Expr) => u.sq.sub (A.mul v.sq)
  (n x y).sound ((n q.w q.x).mul (n q.y q.z)) values rfl

def iterate (a : Int) (seed unit : Pair) (j : Nat) : Pair :=
  Nat.rec (motive := fun _ => Pair) seed (fun _ t => multiply a t unit) j

theorem orbitNorm (a : Int) (seed unit : Pair) (hu : Eq (norm a unit) Int.one) (j : Nat) :
    Eq (norm a (iterate a seed unit j)) (norm a seed) :=
  Nat.rec (motive := fun k => Eq (norm a (iterate a seed unit k)) (norm a seed))
    rfl (fun k ih =>
      (multiplyNorm a (iterate a seed unit k) unit).trans
        ((Eq.map₂ Int.mul ih hu).trans (Int.mul_one (norm a seed)))) j

def spinAt (n : Int) (q : Quaternion) : Quaternion :=
  ⟨Int.one.add (n.mul q.w), n.mul q.x, n.mul q.y, n.mul q.z⟩

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem spinGram (n : Int) (q : Quaternion) :
    let t := spinAt n q
    Eq (((t.dot t).mul (q.dot q)).sub (Int.square (t.dot q)))
      ((Int.square q.x).add ((Int.square q.y).add (Int.square q.z))) :=
  let p := Coordinates.variables Nat.zero
  let N := Expr.var Nat.zero.succ.succ.succ.succ
  let t : Coordinates := ⟨Expr.one.add (N.mul p.w), N.mul p.x, N.mul p.y, N.mul p.z⟩
  let values := Values.cons q.w (.cons q.x (.cons q.y (.cons q.z (.cons n .nil))))
  (((t.dot t).mul (p.dot p)).sub (t.dot p).sq).sound
    (p.x.sq.add (p.y.sq.add p.z.sq)) values rfl

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem sumOfSquares (n y : Int) (q : Quaternion)
    (hy : Eq (Int.square y) (((((q.dot q).sub Int.one).mul (Int.square n)).add
      ((q.w.add q.w).mul n)).add Int.one)) :
    Eq ((spinAt n q).dot (spinAt n q)) ((Int.square n).add (Int.square y)) :=
  let p := Coordinates.variables Nat.zero
  let N := Expr.var Nat.zero.succ.succ.succ.succ
  let t : Coordinates := ⟨Expr.one.add (N.mul p.w), N.mul p.x, N.mul p.y, N.mul p.z⟩
  let values := Values.cons q.w (.cons q.x (.cons q.y (.cons q.z (.cons n .nil))))
  let required := (((((p.dot p).sub .one).mul N.sq).add (p.w.double.mul N)).add .one)
  ((t.dot t).sound (N.sq.add required) values rfl).trans
    (congrArg (fun x : Int => (Int.square n).add x) hy.symm)

end Omega.NativePellAxis
