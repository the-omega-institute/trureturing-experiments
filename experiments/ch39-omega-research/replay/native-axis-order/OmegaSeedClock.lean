module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaClockRayReadout

noncomputable section
@[expose] public section
namespace Omega.SeedClock

open NativeAxisTriples ClockParity ClockRayReadout Ternion
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

private theorem leftPreserves {p q : Quaternion} (a : Axis) (h : RayEquiv p q) :
    RayEquiv ((coordinate a).mul p) ((coordinate a).mul q) :=
  h.right.right.elim (fun k witness => witness.elim (fun l e =>
    RayEquiv.intro (Quaternion.nonzero_mul (coordinateNonzero a) h.left)
      (Quaternion.nonzero_mul (coordinateNonzero a) h.right.left) k l e.left e.right.left
      ((Quaternion.scale_mul_right k (coordinate a) p).symm.trans
       ((congrArg (coordinate a).mul e.right.right).trans
        (Quaternion.scale_mul_right l (coordinate a) q)))))

private theorem squareRay (a : Axis) (p : Quaternion) (hp : p.Nonzero) :
    RayEquiv ((coordinate a).mul ((coordinate a).mul p)) p :=
  let minus := Int.negSucc Nat.zero
  let sq : Eq ((coordinate a).mul (coordinate a)) (Quaternion.scalar minus) :=
    Axis.rec (motive := fun x => Eq ((coordinate x).mul (coordinate x)) (Quaternion.scalar minus)) rfl rfl rfl a
  let update := (Quaternion.mul_assoc _ _ p).symm.trans
    ((congrArg (fun x : Quaternion => x.mul p) sq).trans (Quaternion.scalar_mul minus p))
  Eq.subst (motive := fun x => RayEquiv x p) update.symm (ray_scale p hp minus (Int.negSucc_ne_zero _))

private theorem cancelLeft {p q : Quaternion} (a : Axis) (hp : p.Nonzero) (hq : q.Nonzero)
    (h : RayEquiv ((coordinate a).mul p) ((coordinate a).mul q)) : RayEquiv p q :=
  (squareRay a p hp).symm.trans ((leftPreserves a h).trans (squareRay a q hq))

private def swapLast (f : Frame) : Frame := Frame.rec .ikj .ijk .jki .jik .kji .kij f

private theorem crossRay (f : Frame) (q : Quaternion) (hq : q.Nonzero) :
    RayEquiv ((coordinate (missing f)).mul ((coordinate (first f)).mul q)) ((coordinate (second f)).mul q) :=
  let old := fun t => pairedRay (swapLast t) q hq
  Frame.rec (motive := fun t => RayEquiv ((coordinate (missing t)).mul ((coordinate (first t)).mul q))
    ((coordinate (second t)).mul q)) (old .ijk) (old .ikj) (old .jik) (old .jki) (old .kij) (old .kji) f

/-- One paired increment agrees with the first fine increment exactly on the second-axis seed ray. -/
theorem firstSeedIff (f : Frame) (p q : Quaternion) (hp : p.Nonzero) (hq : q.Nonzero) :
    Iff (RayEquiv (applyPair f p) ((coordinate (first f)).mul q))
        (RayEquiv p ((coordinate (second f)).mul q)) :=
  let c := missing f
  let coarse := pairedRay f p hp
  let square := squareRay c p hp
  let cross := crossRay f q hq
  Iff.intro (fun h => square.symm.trans ((leftPreserves c (coarse.symm.trans h)).trans cross))
    (fun h => coarse.trans (cancelLeft c (Quaternion.nonzero_mul (coordinateNonzero c) hp)
      (Quaternion.nonzero_mul (coordinateNonzero (first f)) hq) (square.trans (h.trans cross.symm))))

/-- An imaginary coordinate unit fixes no nonzero integer quaternion ray. -/
theorem noFixedRay (a : Axis) (p : Quaternion) (hp : p.Nonzero) :
    Not (RayEquiv ((coordinate a).mul p) p) :=
  let one := Quaternion.one
  let basis : Eq (orthogonal (coordinate a) one) Bool.true :=
    Axis.rec (motive := fun x => Eq (orthogonal (coordinate x) one) Bool.true) rfl rfl rfl a
  let oid : Eq (one.mul p) p := (Quaternion.scalar_mul Int.one p).trans (Quaternion.scale_one p)
  let dotZero := (readsZero_iff _).mp ((orthogonalTransport p (coordinate a) one hp).trans basis)
  let actual := (congrArg (fun t : Quaternion => ((coordinate a).mul p).dot t) oid).symm.trans dotZero
  fun rays => rayDotNonzero rays actual

/-- The same two probes cannot align the next paired increment as well. -/
theorem secondSeedObstruction (f g : Frame) (p q : Quaternion) (hp : p.Nonzero) (hq : q.Nonzero)
    (matchFirst : RayEquiv (applyPair f p) ((coordinate (first f)).mul q)) :
    Not (RayEquiv (applyPair g p) ((coordinate (second f)).mul q)) :=
  fun matchSecond => noFixedRay (missing g) p hp
    ((pairedRay g p hp).symm.trans (matchSecond.trans ((firstSeedIff f p q hp hq).mp matchFirst).symm))

/-- If each clock instead feeds the first endpoint back into its next operation, the
second endpoints agree exactly when the second pair has the next fine axis as its missing axis. -/
theorem secondEndpointIff (f g : Frame) (p q : Quaternion)
    (matchFirst : RayEquiv (applyPair f p) ((coordinate (first f)).mul q)) :
    Iff (RayEquiv (applyPair g (applyPair f p))
                  ((coordinate (second f)).mul ((coordinate (first f)).mul q)))
        (Eq (sameAxis (missing g) (second f)) Bool.true) :=
  let base := (coordinate (first f)).mul q
  let coarse := (pairedRay g (applyPair f p) matchFirst.left).trans
    (leftPreserves (missing g) matchFirst)
  let axes := axisRayIff (missing g) (second f) base matchFirst.right.left
  Iff.intro (fun h => axes.mp (coarse.symm.trans h)) (fun h => coarse.trans (axes.mpr h))

end Omega.SeedClock
