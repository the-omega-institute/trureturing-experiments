module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaClockParity

noncomputable section
@[expose] public section
namespace Omega.ClockRayReadout
open NativeAxisTriples ClockParity

set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

/-- Signed rational proportionality between nonzero vectors forbids a vanishing dot product. -/
theorem rayDotNonzero {a b : Quaternion} (h : Ternion.RayEquiv a b) : Not (Eq (a.dot b) Int.zero) :=
  fun zero => h.right.right.elim (fun k witness => witness.elim (fun l e =>
    let transferred := (Quaternion.dot_scale k a a).symm.trans
      ((congrArg (fun z : Quaternion => z.dot a) e.right.right).trans
      ((Quaternion.dot_scale l b a).trans ((congrArg l.mul ((Quaternion.dot_comm b a).trans zero)).trans
        (Int.mul_zero l))))
    let normIsZero := (Int.mul_eq_zero.mp transferred).resolve_left e.left
    Quaternion.normSq_ne_zero h.left (Int.ofNat_inj.mp (a.normSq_cast.trans normIsZero))))

private theorem byAxes {P : Axis → Axis → Prop}
    (ii : P .i .i) (ij : P .i .j) (ik : P .i .k)
    (ji : P .j .i) (jj : P .j .j) (jk : P .j .k)
    (ki : P .k .i) (kj : P .k .j) (kk : P .k .k) (a b : Axis) : P a b :=
  Axis.rec (motive := fun t => P t b)
    (Axis.rec (motive := P .i) ii ij ik b)
    (Axis.rec (motive := P .j) ji jj jk b)
    (Axis.rec (motive := P .k) ki kj kk b) a

private theorem agree {a b : Axis} (h : Eq (sameAxis a b) Bool.true) : Eq a b :=
  let no : {P : Prop} → Eq Bool.false Bool.true → P := fun e =>
    False.elim (Bool.ne_true_of_eq_false rfl e)
  byAxes (P := fun x y => Eq (sameAxis x y) Bool.true → Eq x y)
    (fun _ => rfl) no no no (fun _ => rfl) no no no (fun _ => rfl) a b h

theorem axisRayIff (a b : Axis) (q : Quaternion) (hq : q.Nonzero) :
    Iff (Ternion.RayEquiv ((coordinate a).mul q) ((coordinate b).mul q))
      (Eq (sameAxis a b) Bool.true) :=
  let identity := byAxes (P := fun x y => Eq (orthogonal (coordinate x) (coordinate y)) (sameAxis x y).not)
    rfl rfl rfl rfl rfl rfl rfl rfl rfl a b
  let transport := (orthogonalTransport q (coordinate a) (coordinate b) hq).trans identity
  Iff.intro (fun rays => Bool.eq_true_of_ne_false (fun labels =>
    let orth := transport.trans (congrArg Bool.not labels)
    rayDotNonzero rays ((readsZero_iff _).mp orth)))
    (fun labels => @Eq.rec Axis a (fun t _ => Ternion.RayEquiv ((coordinate a).mul q) ((coordinate t).mul q))
      (Ternion.RayEquiv.refl (Quaternion.nonzero_mul (coordinateNonzero a) hq)) b (agree labels))

def applyPair (f : Frame) (q : Quaternion) : Quaternion :=
  (coordinate (second f)).mul ((coordinate (first f)).mul q)

theorem pairRayIff (f g : Frame) (q : Quaternion) (hq : q.Nonzero) :
    Iff (Ternion.RayEquiv (applyPair f q) (applyPair g q))
        (Eq (sameAxis (missing f) (missing g)) Bool.true) :=
  let projF := pairedRay f q hq
  let projG := pairedRay g q hq
  let faithful := axisRayIff (missing f) (missing g) q hq
  Iff.intro (fun h => faithful.mp (projF.symm.trans (h.trans projG)))
    (fun h => projF.trans ((faithful.mpr h).trans projG.symm))

theorem repeatRayIff (f : Frame) (u v : Bool) (q : Quaternion) (hq : q.Nonzero) :
    Iff (Ternion.RayEquiv (applyPair f q) (applyPair (block f u v) q)) (Eq (u.and v) Bool.true) :=
  let criterion := pairRayIff f (block f u v) q hq
  let values := nextRepeat f u v
  Iff.intro (fun h => values.symm.trans (criterion.mp h)) (fun h => criterion.mpr (values.trans h))

theorem returnRayIff (f : Frame) (u v w z : Bool) (q : Quaternion) (hq : q.Nonzero)
    (allowed : Eq ((u.and v).not.and (w.and z).not) Bool.true) :
    Iff (Ternion.RayEquiv (applyPair f q) (applyPair (block (block f u v) w z) q))
        (Eq (xorBit u z) Bool.true) :=
  let label := sameAxis (missing f) (missing (block (block f u v) w z))
  let eraseLeft := congrArg (fun b : Bool => b.and label) allowed
  let eraseRight := congrArg (fun b : Bool => b.and (xorBit u z)) allowed
  let values := eraseLeft.symm.trans ((coarseReturn f u v w z).trans eraseRight)
  let criterion := pairRayIff f (block (block f u v) w z) q hq
  Iff.intro (fun h => values.symm.trans (criterion.mp h)) (fun h => criterion.mpr (values.trans h))

end Omega.ClockRayReadout
