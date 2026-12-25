module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaOrbitOverlaps
public import OmegaHurwitzTransitions

noncomputable section
@[expose] public section
namespace Omega.OrbitOverlaps

open Omega.Quaternion.Polynomial
open _root_.Omega.Bool
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

private def valuesOf (q : Quaternion) (tail : Values) : Values :=
  .cons q.w (.cons q.x (.cons q.y (.cons q.z tail)))
private def fourVars : Nat := Nat.zero.succ.succ.succ.succ

private theorem compose (l r m n x : Quaternion) :
    Eq (step l r (step m n x)) (step (l.mul m) (r.mul n) x) :=
  (congrArg (fun a : Quaternion => a.mul r.conj) (Quaternion.mul_assoc l (m.mul x) n.conj).symm).trans
    ((Quaternion.mul_assoc (l.mul (m.mul x)) n.conj r.conj).trans
      (Eq.map₂ Quaternion.mul (Quaternion.mul_assoc l m x).symm (Quaternion.conj_mul r n).symm))

private theorem adjoint (x y r : Quaternion) :
    Eq (x.dot (y.mul r.conj)) (y.dot (x.mul r)) :=
  let values := valuesOf x (valuesOf y (valuesOf r .nil))
  let X := Coordinates.variables Nat.zero
  let Y := Coordinates.variables fourVars
  let R := Coordinates.variables (fourVars.add fourVars)
  (X.dot (Y.mul R.conj)).sound (Y.dot (X.mul R)) values rfl

def cubicFactor (q : Quaternion) : Int :=
  ((q.w.add q.w).mul (q.w.add q.w)).sub (q.dot q)
def cubicShift (q : Quaternion) : Int := (q.w.add q.w).mul (q.dot q)
def cubicConstant (l r : Quaternion) : Int :=
  let uv := l.w.mul r.w
  let two := uv.add uv
  let four := two.add two
  let n := l.dot l
  let m := r.dot r
  (four.add four).mul (((n.mul m).sub ((l.w.mul l.w).mul m)).sub ((r.w.mul r.w).mul n))

private def linear (s t : Int) (a x : Quaternion) : Quaternion :=
  (Quaternion.scale s a).sub (Quaternion.scale t x)

private def abstractLinear (s t : Expr) (a x : Coordinates) : Coordinates :=
  ⟨(s.mul a.w).sub (t.mul x.w),(s.mul a.x).sub (t.mul x.x),
   (s.mul a.y).sub (t.mul x.y),(s.mul a.z).sub (t.mul x.z)⟩

private theorem leftCube (l x : Quaternion) :
    Eq ((l.mul (l.mul l)).mul x) (linear (cubicFactor l) (cubicShift l) (l.mul x) x) :=
  let v := valuesOf l (valuesOf x .nil)
  let L := Coordinates.variables Nat.zero
  let X := Coordinates.variables fourVars
  let n := L.dot L
  let lhs := (L.mul (L.mul L)).mul X
  let rhs := abstractLinear (L.w.double.sq.sub n) (L.w.double.mul n) (L.mul X) X
  Quaternion.ext (lhs.w.sound rhs.w v rfl) (lhs.x.sound rhs.x v rfl)
    (lhs.y.sound rhs.y v rfl) (lhs.z.sound rhs.z v rfl)

private theorem rightCube (r x : Quaternion) :
    Eq (x.mul (r.mul (r.mul r))) (linear (cubicFactor r) (cubicShift r) (x.mul r) x) :=
  let v := valuesOf r (valuesOf x .nil)
  let R := Coordinates.variables Nat.zero
  let X := Coordinates.variables fourVars
  let m := R.dot R
  let lhs := X.mul (R.mul (R.mul R))
  let rhs := abstractLinear (R.w.double.sq.sub m) (R.w.double.mul m) (X.mul R) X
  Quaternion.ext (lhs.w.sound rhs.w v rfl) (lhs.x.sound rhs.x v rfl)
    (lhs.y.sound rhs.y v rfl) (lhs.z.sound rhs.z v rfl)

private theorem dotLinear (a b x : Quaternion) (s m t n : Int) :
    Eq ((linear s m a x).dot (linear t n b x))
      (((s.mul t).mul (a.dot b)).add
        ((((m.mul n).mul (x.dot x)).sub ((s.mul n).mul (a.dot x))).sub ((m.mul t).mul (x.dot b)))) :=
  let v := valuesOf a (valuesOf b (valuesOf x (.cons s (.cons m (.cons t (.cons n .nil))))))
  let A := Coordinates.variables Nat.zero
  let B := Coordinates.variables fourVars
  let X := Coordinates.variables (fourVars.add fourVars)
  let C := Coordinates.variables (fourVars.add (fourVars.add fourVars))
  ((abstractLinear C.w C.x A X).dot (abstractLinear C.y C.z B X)).sound
    (((C.w.mul C.y).mul (A.dot B)).add
      ((((C.x.mul C.z).mul (X.dot X)).sub ((C.w.mul C.z).mul (A.dot X))).sub ((C.x.mul C.y).mul (X.dot B)))) v rfl

private theorem sideDots (l r x : Quaternion) :
    And (Eq ((l.mul x).dot x) (l.w.mul (x.dot x)))
        (Eq (x.dot (x.mul r)) (r.w.mul (x.dot x))) :=
  let v := fun q : Quaternion => valuesOf q (valuesOf x .nil)
  let P := Coordinates.variables Nat.zero
  let X := Coordinates.variables fourVars
  ⟨((P.mul X).dot X).sound (P.w.mul (X.dot X)) (v l) rfl,
   (X.dot (X.mul P)).sound (P.w.mul (X.dot X)) (v r) rfl⟩

private theorem constantPart (l r : Quaternion) (h : Int) :
    Eq (((((cubicShift l).mul (cubicShift r)).mul h).sub
      (((cubicFactor l).mul (cubicShift r)).mul (l.w.mul h))).sub
      (((cubicShift l).mul (cubicFactor r)).mul (r.w.mul h))) ((cubicConstant l r).mul h) :=
  let v := Values.cons l.w (.cons r.w (.cons (l.dot l) (.cons (r.dot r) (.cons h .nil))))
  let P := Coordinates.variables Nat.zero
  let a := P.w
  let b := P.x
  let n := P.y
  let m := P.z
  let H := Expr.var fourVars
  let s := a.double.sq.sub n
  let k := a.double.mul n
  let t := b.double.sq.sub m
  let j := b.double.mul m
  let c := (a.mul b).double.double.double.mul (((n.mul m).sub (a.sq.mul m)).sub (b.sq.mul n))
  ((((k.mul j).mul H).sub ((s.mul j).mul (a.mul H))).sub ((k.mul t).mul (b.mul H))).sound
    (c.mul H) v rfl

theorem third_overlap (l r x : Quaternion) :
    Eq (x.dot (step l r (step l r (step l r x))))
      ((((cubicFactor l).mul (cubicFactor r)).mul (x.dot (step l r x))).add
        ((cubicConstant l r).mul (x.dot x))) :=
  let s := cubicFactor l
  let t := cubicFactor r
  let k := cubicShift l
  let j := cubicShift r
  let p := l.mul x
  let q := x.mul r
  let h := x.dot x
  let stepThree := (congrArg (step l r) (compose l r l r x)).trans (compose l r (l.mul l) (r.mul r) x)
  let separated := (congrArg x.dot stepThree).trans (adjoint x ((l.mul (l.mul l)).mul x) (r.mul (r.mul r)))
  let combine := (Eq.map₂ Quaternion.dot (leftCube l x) (rightCube r x)).trans (dotLinear p q x s k t j)
  let side := sideDots l r x
  let tail := (Eq.map₂ (fun e f : Int =>
    (((k.mul j).mul h).sub ((s.mul j).mul e)).sub ((k.mul t).mul f)) side.left side.right).trans
    (constantPart l r h)
  separated.trans (combine.trans (Eq.map₂ Int.add (congrArg (s.mul t).mul (adjoint x p r).symm) tail))

private structure Cases (α : Type) where
  no : α
  yes : α

private def both {α : Type} (f : Bool → α) : Cases α := ⟨f false,f true⟩
private theorem select {α : Type} {f g : Bool → α}
    (h : Eq (both f) (both g)) (b : Bool) : Eq (f b) (g b) :=
  Bool.rec (motive := fun z => Eq (f z) (g z)) (congrArg Cases.no h) (congrArg Cases.yes h) b

def halfRotor (b : Bool) (s : HurwitzTransitions.Signs) : Quaternion :=
  HurwitzTransitions.representative (.half b s)

def cubeScalar (b : Bool) : Int :=
  (HurwitzTransitions.signed b (Int.ofNat HurwitzTransitions.eight)).neg

private def allHalf {α : Type} (f : Bool → HurwitzTransitions.Signs → α) :=
  both fun b => both fun i => both fun j => both fun k => f b ⟨i,j,k⟩

private theorem halfCube (b : Bool) (s : HurwitzTransitions.Signs) :
    let q := halfRotor b s
    Eq (q.mul (q.mul q)) (Quaternion.scalar (cubeScalar b)) :=
  let certificate : Eq (allHalf fun c t => let q := halfRotor c t; q.mul (q.mul q))
    (allHalf fun c _ => Quaternion.scalar (cubeScalar c)) := rfl
  select (select (select (select certificate b) s.x) s.y) s.z

private theorem scalarStep (l r : Int) (x : Quaternion) :
    Eq (step (Quaternion.scalar l) (Quaternion.scalar r) x) (Quaternion.scale (l.mul r) x) :=
  let v := valuesOf x (.cons l (.cons r .nil))
  let X := Coordinates.variables Nat.zero
  let L := Expr.var fourVars
  let R := Expr.var fourVars.succ
  let lhs := ((Coordinates.scalar L).mul X).mul (Coordinates.scalar R).conj
  let rhs := Coordinates.scale (L.mul R) X
  Quaternion.ext (lhs.w.sound rhs.w v rfl) (lhs.x.sound rhs.x v rfl)
    (lhs.y.sound rhs.y v rfl) (lhs.z.sound rhs.z v rfl)

/-- Half-integer left and right rotors return every projective input after three steps. -/
theorem half_gate_third_return (b c : Bool) (s t : HurwitzTransitions.Signs) (x : Quaternion) :
    let l := halfRotor b s
    let r := halfRotor c t
    Eq (step l r (step l r (step l r x))) (Quaternion.scale ((cubeScalar b).mul (cubeScalar c)) x) :=
  let l := halfRotor b s
  let r := halfRotor c t
  let fold := (congrArg (step l r) (compose l r l r x)).trans (compose l r (l.mul l) (r.mul r) x)
  fold.trans ((Eq.map₂ (fun p q => step p q x) (halfCube b s) (halfCube c t)).trans
    (scalarStep (cubeScalar b) (cubeScalar c) x))

def rightQuarter : Quaternion := ⟨Int.one,Int.zero,Int.one,Int.zero⟩

/-- Four orthogonal integer representatives followed by a signed return to the first. -/
theorem four_state_example :
    let x := Quaternion.scalar Int.one
    let y := step pureI rightQuarter x
    let z := step pureI rightQuarter y
    let w := step pureI rightQuarter z
    let t := Int.one.add Int.one
    And (Eq y ⟨Int.zero,Int.one,Int.zero,Int.one.neg⟩)
      (And (Eq z ⟨Int.zero,Int.zero,t,Int.zero⟩)
        (And (Eq w ⟨Int.zero,t,Int.zero,t⟩)
          (Eq (step pureI rightQuarter w) (Quaternion.scalar (t.add t).neg)))) :=
  ⟨rfl,⟨rfl,⟨rfl,rfl⟩⟩⟩

end Omega.OrbitOverlaps
