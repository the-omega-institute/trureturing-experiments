module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion

noncomputable section
@[expose] public section
namespace Omega.OrbitOverlaps

open Omega.Quaternion.Polynomial
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def step (l r x : Quaternion) : Quaternion := (l.mul x).mul r.conj

/-- After a common bilateral step, every overlap acquires the same norm factor. -/
theorem adjacent (l r x : Quaternion) :
    Eq ((step l r x).dot (step l r (step l r x)))
      ((r.dot r).mul ((l.dot l).mul (x.dot (step l r x)))) :=
  (Quaternion.dot_mul_right r.conj (l.mul x) (l.mul (step l r x))).trans
    (Eq.map₂ Int.mul (Quaternion.dot_conj r r) (Quaternion.dot_mul_left l x (step l r x)))

private def inputs (q : Quaternion) (tail : Values) : Values :=
  .cons q.w (.cons q.x (.cons q.y (.cons q.z tail)))

private def four : Nat := Nat.zero.succ.succ.succ.succ

def endpointCoefficient (l r : Quaternion) : Int :=
  let n := l.dot l
  let m := r.dot r
  ((n.mul m).sub (((l.w.add l.w).mul l.w).mul m)).sub (((r.w.add r.w).mul r.w).mul n)

set_option maxRecDepth 12000 in
set_option maxHeartbeats 2500000 in
private theorem endpointIdentity (l r x : Quaternion) :
    Eq (x.dot (step l r (step l r x)))
      ((((l.w.add l.w).mul (r.w.add r.w)).mul (x.dot (step l r x))).add
        ((endpointCoefficient l r).mul (x.dot x))) :=
  let values := inputs l (inputs r (inputs x .nil))
  let L := Coordinates.variables Nat.zero
  let R := Coordinates.variables four
  let X := Coordinates.variables (four.add four)
  let Y := (L.mul X).mul R.conj
  let Z := (L.mul Y).mul R.conj
  let n := L.dot L
  let m := R.dot R
  let c := ((n.mul m).sub ((L.w.double.mul L.w).mul m)).sub ((R.w.double.mul R.w).mul n)
  (X.dot Z).sound
    (((L.w.double.mul R.w.double).mul (X.dot Y)).add (c.mul (X.dot X))) values rfl

/-- The endpoint overlap is affine in the adjacent overlap, with an explicit norm term. -/
theorem endpoint (l r x : Quaternion) :
    Eq (x.dot (step l r (step l r x)))
      ((((l.w.add l.w).mul (r.w.add r.w)).mul (x.dot (step l r x))).add
        ((endpointCoefficient l r).mul (x.dot x))) := endpointIdentity l r x


/-- If the first overlap vanishes at a nonzero ray, the endpoint test depends only on the gate. -/
theorem endpoint_zero_iff (l r x : Quaternion) (hx : x.Nonzero)
    (first : Eq (x.dot (step l r x)) Int.zero) :
    Iff (Eq (x.dot (step l r (step l r x))) Int.zero) (Eq (endpointCoefficient l r) Int.zero) :=
  let k := (l.w.add l.w).mul (r.w.add r.w)
  let c := endpointCoefficient l r
  let h := x.dot x
  let nonzero : Not (Eq h Int.zero) := fun e =>
    (Quaternion.normSq_ne_zero hx) (Int.ofNat_inj.mp (x.normSq_cast.trans e))
  let reduced : Eq (x.dot (step l r (step l r x))) (c.mul h) :=
    (endpoint l r x).trans
      ((congrArg (fun a : Int => a.add (c.mul h)) ((congrArg k.mul first).trans (Int.mul_zero k))).trans
        (Int.zero_add (c.mul h)))
  Iff.intro
    (fun hz => (Int.mul_eq_zero.mp (reduced.symm.trans hz)).elim (fun e => e)
      (fun e => False.elim (nonzero e)))
    (fun hc => reduced.trans ((congrArg (fun a : Int => a.mul h) hc).trans (Int.zero_mul h)))


/-- The two gates have the same vanishing first overlap and different endpoint tests. -/
def pureI : Quaternion := ⟨Int.zero, Int.one, Int.zero, Int.zero⟩
def leftSigns : Quaternion := ⟨Int.one, Int.one, Int.one, Int.one⟩
def rightSigns : Quaternion := ⟨Int.one, Int.one.neg, Int.one, Int.one.neg⟩

private theorem witnesses :
    let x := Quaternion.scalar Int.one
    And (Eq (x.dot (step pureI x x)) Int.zero)
      (And (Eq (x.dot (step pureI x (step pureI x x))) Int.one.neg)
        (And (Eq (x.dot (step leftSigns rightSigns x)) Int.zero)
          (Eq (x.dot (step leftSigns rightSigns (step leftSigns rightSigns x))) Int.zero))) :=
  ⟨rfl, ⟨rfl, ⟨rfl, rfl⟩⟩⟩

theorem same_first_distinct_endpoints :
    let x := Quaternion.scalar Int.one
    And (Eq (x.dot (step pureI x x)) Int.zero)
      (And (Eq (x.dot (step pureI x (step pureI x x))) Int.one.neg)
        (And (Eq (x.dot (step leftSigns rightSigns x)) Int.zero)
          (Eq (x.dot (step leftSigns rightSigns (step leftSigns rightSigns x))) Int.zero))) :=
  witnesses

end Omega.OrbitOverlaps
