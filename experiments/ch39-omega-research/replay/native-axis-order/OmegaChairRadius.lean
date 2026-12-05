module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion.Polynomial

noncomputable section
@[expose] public section
namespace Omega.ChairRadius
open Omega.Quaternion.Polynomial
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def difference (a d e : Int) : Int :=
  ((a.add (d.mul d)).mul e).sub ((a.add (e.mul e)).mul d)

private theorem factor (a d e : Int) :
    Eq (difference a d e) ((e.sub d).mul (a.sub (d.mul e))) :=
  let z := Coordinates.variables Nat.zero
  let v := Values.cons a (.cons d (.cons e .nil))
  (((z.w.add z.x.sq).mul z.y).sub ((z.w.add z.y.sq).mul z.x)).sound
    ((z.y.sub z.x).mul (z.w.sub (z.x.mul z.y))) v rfl

/-- A calibrated cotangent has the two possible radii d=e or de=a after clearing denominators. -/
theorem one_reading_fibers (a d e : Int) :
    Iff (Eq (difference a d e) Int.zero) (Or (Eq e d) (Eq a (d.mul e))) :=
  let f := factor a d e
  Iff.intro
    (fun h => (Int.mul_eq_zero.mp (f.symm.trans h)).elim
      (fun h => Or.inl (Int.sub_eq_zero.mp h))
      (fun h => Or.inr (Int.sub_eq_zero.mp h)))
    (fun h => h.elim
      (fun h => f.trans (Int.mul_eq_zero.mpr (Or.inl (Int.sub_eq_zero.mpr h))))
      (fun h => f.trans (Int.mul_eq_zero.mpr (Or.inr (Int.sub_eq_zero.mpr h)))))

/-- Distinct registered arc products remove the reciprocal-radius ambiguity. -/
theorem two_calibrations_recover_radius (a b d e : Int) (different : Not (Eq a b))
    (first : Eq (difference a d e) Int.zero) (second : Eq (difference b d e) Int.zero) : Eq e d :=
  ((one_reading_fibers a d e).mp first).elim (fun h => h) (fun ha =>
    ((one_reading_fibers b d e).mp second).elim (fun h => h) (fun hb =>
      False.elim (different (ha.trans hb.symm))))

end Omega.ChairRadius
