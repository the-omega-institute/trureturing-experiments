module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaThirdOrbitOverlap

noncomputable section
@[expose] public section
namespace Omega.OrbitOverlaps
open Omega.Quaternion.Polynomial
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

/-- The scaled variance of the two rotation cosines visible from the starting vector. -/
def varianceNumerator (norm size one two : Int) : Int :=
  (((norm.mul size).mul size).add (two.mul size)).sub ((one.add one).mul one)

def traceNumerator (l r : Quaternion) : Int := (l.w.add l.w).mul (r.w.add r.w)

def prediction (trace norm size one two : Int) : Int :=
  (trace.mul (varianceNumerator norm size one two)).add (one.mul ((two.add two).sub (norm.mul size)))

/-- Three unnormalized integer overlaps obey the division-free trace recovery equation. -/
theorem identify_trace (l r x : Quaternion) :
    let g := step l r
    let norm := (l.dot l).mul (r.dot r)
    let size := x.dot x
    Eq (size.mul (x.dot (g (g (g x))))) (prediction (traceNumerator l r) norm size (x.dot (g x))
      (x.dot (g (g x)))) :=
  let size := x.dot x
  let one := x.dot (step l r x)
  let norm := (l.dot l).mul (r.dot r)
  let tr := traceNumerator l r
  let values := Values.cons l.w (.cons r.w (.cons (l.dot l) (.cons (r.dot r) (.cons size (.cons one .nil)))))
  let v := Coordinates.variables Nat.zero
  let h := Expr.var Nat.zero.succ.succ.succ.succ
  let o := Expr.var Nat.zero.succ.succ.succ.succ.succ
  let a := v.w
  let b := v.x
  let n := v.y
  let m := v.z
  let k := n.mul m
  let trace := a.double.mul b.double
  let coeff2 := (k.sub ((a.double.mul a).mul m)).sub ((b.double.mul b).mul n)
  let second := (trace.mul o).add (coeff2.mul h)
  let shift := (a.mul b).double.double.double.mul ((k.sub (a.sq.mul m)).sub (b.sq.mul n))
  let third := (((a.double.sq.sub n).mul (b.double.sq.sub m)).mul o).add (shift.mul h)
  let variance := (((k.mul h).mul h).add (second.mul h)).sub (o.double.mul o)
  let rhs := (trace.mul variance).add (o.mul (second.double.sub (k.mul h)))
  (congrArg size.mul (third_overlap l r x)).trans
    (((h.mul third).sound rhs values rfl).trans (congrArg (prediction tr norm size one) (endpoint l r x)).symm)

/-- The vector measuring failure of the orbit's two-step recurrence. -/
def recurrenceResidual (size one norm : Int) (x y z : Quaternion) : Quaternion :=
  (Quaternion.scale size (z.add (Quaternion.scale norm x))).sub (Quaternion.scale (one.add one) y)

private def expansion (h p k zz xx yy zx yz xy : Int) : Int :=
  let two := fun a : Int => a.add a
  let u := (zz.add (two (k.mul zx))).add ((k.mul k).mul xx)
  let d := two p
  ((((h.mul h).mul u).add ((d.mul d).mul yy)).sub ((two (h.mul d)).mul (yz.add (k.mul xy))))

private theorem residualExpansion (h p k : Int) (x y z : Quaternion) :
    let w := recurrenceResidual h p k x y z
    Eq (w.dot w) (expansion h p k (z.dot z) (x.dot x) (y.dot y) (x.dot z) (y.dot z) (x.dot y)) :=
  let coords := fun a : Quaternion => fun tail : Values =>
    Values.cons a.w (.cons a.x (.cons a.y (.cons a.z tail)))
  let four := Nat.zero.succ.succ.succ.succ
  let x' := Coordinates.variables Nat.zero
  let y' := Coordinates.variables four
  let z' := Coordinates.variables (four.add four)
  let par := Coordinates.variables (four.add (four.add four))
  let H := par.w
  let P := par.x
  let K := par.y
  let component := fun a b c : Expr => (H.mul (c.add (K.mul a))).sub (P.double.mul b)
  let w : Coordinates := ⟨component x'.w y'.w z'.w,component x'.x y'.x z'.x,
    component x'.y y'.y z'.y,component x'.z y'.z z'.z⟩
  let u := ((z'.dot z').add (K.mul (x'.dot z')).double).add (K.sq.mul (x'.dot x'))
  let rhs := ((H.sq.mul u).add (P.double.sq.mul (y'.dot y'))).sub
    ((H.mul P.double).double.mul ((y'.dot z').add (K.mul (x'.dot y'))))
  (w.dot w).sound rhs (coords x (coords y (coords z (.cons h (.cons p (.cons k .nil)))))) rfl

private theorem permuteScale (l r v : Int) : Eq (r.mul (l.mul v)) ((l.mul r).mul v) :=
  (Int.mul_assoc r l v).symm.trans (congrArg (fun t : Int => t.mul v) (Int.mul_comm r l))

private theorem normStep (l r x : Quaternion) :
    Eq ((step l r x).dot (step l r x)) (((l.dot l).mul (r.dot r)).mul (x.dot x)) :=
  (Quaternion.dot_mul_right r.conj (l.mul x) (l.mul x)).trans
    ((Eq.map₂ Int.mul (Quaternion.dot_conj r r) (Quaternion.dot_mul_left l x x)).trans
      (permuteScale (l.dot l) (r.dot r) (x.dot x)))

private theorem closeResidual (h p k q : Int) :
    Eq (expansion h p k (k.mul (k.mul h)) h (k.mul h) q (k.mul p) p)
      (((k.add k).mul h).mul (varianceNumerator k h p q)) :=
  let v := Coordinates.variables Nat.zero
  let H := v.w
  let P := v.x
  let K := v.y
  let Q := v.z
  let u := ((K.mul (K.mul H)).add (K.mul Q).double).add (K.sq.mul H)
  let left := ((H.sq.mul u).add (P.double.sq.mul (K.mul H))).sub
    ((H.mul P.double).double.mul ((K.mul P).add (K.mul P)))
  let disc := (((K.mul H).mul H).add (Q.mul H)).sub (P.double.mul P)
  left.sound ((K.double.mul H).mul disc) (.cons h (.cons p (.cons k (.cons q .nil)))) rfl

/-- The scaled variance is the squared norm of the two-step recurrence residual. -/
theorem variance_residual (l r x : Quaternion) :
    let g := step l r
    let h := x.dot x
    let p := x.dot (g x)
    let k := (l.dot l).mul (r.dot r)
    let w := recurrenceResidual h p k x (g x) (g (g x))
    Eq (w.dot w) (((k.add k).mul h).mul (varianceNumerator k h p (x.dot (g (g x))))) :=
  let y := step l r x
  let z := step l r y
  let h := x.dot x
  let p := x.dot y
  let q := x.dot z
  let k := (l.dot l).mul (r.dot r)
  let ny := normStep l r x
  let nz := (normStep l r y).trans (congrArg k.mul ny)
  let yz := (adjacent l r x).trans (permuteScale (l.dot l) (r.dot r) p)
  let replace := (congrArg (fun t : Int => expansion h p k t h (y.dot y) q (y.dot z) p) nz).trans
    (Eq.map₂ (fun b e : Int => expansion h p k (k.mul (k.mul h)) h b q e p) ny yz)
  (residualExpansion h p k x y z).trans (replace.trans (closeResidual h p k q))

end Omega.OrbitOverlaps
