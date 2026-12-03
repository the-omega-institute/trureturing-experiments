module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Geometry.Cayley3D.Adjoint

noncomputable section
@[expose] public section
namespace Omega.ChairHopfShot
open Geometry.Cayley3D
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

inductive Trigram where
  | mmm
  | mmp
  | mpm
  | mpp
  | pmm
  | pmp
  | ppm
  | ppp

def spinor (t : Trigram) : Quaternion :=
  let p := Int.one
  let m := Int.one.neg
  Trigram.rec
    ⟨p, m, m, m⟩
    ⟨p, m, m, p⟩
    ⟨p, m, p, m⟩
    ⟨p, m, p, p⟩
    ⟨p, p, m, m⟩
    ⟨p, p, m, p⟩
    ⟨p, p, p, m⟩
    ⟨p, p, p, p⟩
    t

def axisI : Vec3 := ⟨Int.one, Int.zero, Int.zero⟩

def nativeAxis (t : Trigram) : Vec3 :=
  let two := Int.one.add Int.one
  let four := two.add two
  let posJ : Vec3 := ⟨Int.zero, four, Int.zero⟩
  let negJ : Vec3 := ⟨Int.zero, four.neg, Int.zero⟩
  let posK : Vec3 := ⟨Int.zero, Int.zero, four⟩
  let negK : Vec3 := ⟨Int.zero, Int.zero, four.neg⟩
  Trigram.rec posJ negK posK negJ negK negJ posJ posK t

/-- The right trigram sends a fixed output i probe back to the signed axes in the table. -/
theorem native_pulled_axis (t : Trigram) : Eq (adjointNum (spinor t).conj axisI) (nativeAxis t) :=
  Trigram.rec (motive := fun t => Eq (adjointNum (spinor t).conj axisI) (nativeAxis t))
    rfl rfl rfl rfl rfl rfl rfl rfl t

/-- An output axis registered with the right trigram pulls back to i (unnormalized scale sixteen). -/
theorem transported_axis (t : Trigram) :
    Eq (adjointNum (spinor t).conj (adjointNum (spinor t) axisI))
      (Vec3.scale (Int.ofNat ((Nat.zero.succ.succ.mul Nat.zero.succ.succ).mul
        (Nat.zero.succ.succ.mul Nat.zero.succ.succ))) axisI) :=
  Trigram.rec (motive := fun t =>
    Eq (adjointNum (spinor t).conj (adjointNum (spinor t) axisI))
      (Vec3.scale (Int.ofNat ((Nat.zero.succ.succ.mul Nat.zero.succ.succ).mul
        (Nat.zero.succ.succ.mul Nat.zero.succ.succ))) axisI))
    rfl rfl rfl rfl rfl rfl rfl rfl t

end Omega.ChairHopfShot
