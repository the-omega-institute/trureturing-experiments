module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion
public import OmegaMath.Computability.QuaternionFractran
public import OmegaMath.Data.SnocList

noncomputable section
@[expose] public section
namespace Omega.NativeUndoWord
open Geometry.BargmannGram (Quad4)
open Computability.QuaternionFractran (Step)

private def coefficients (a : Quad4) : Quaternion := ⟨a.w, a.x, a.y, a.z⟩
private def state (a : Quaternion) : Quad4 := ⟨a.w, a.x, a.y, a.z⟩

structure Leg where
  value : Quad4
  positiveNorm : Not (Eq value.normSq Nat.zero)

theorem undo_iff (a q : Quad4) (leg : Leg) :
    Iff (Step a leg.value.conj leg.value.normSq q) (Eq a (q.mul leg.value)) :=
  let b := coefficients leg.value
  let d := Int.ofNat leg.value.normSq
  let forward := fun (v : Quaternion) =>
    (Quaternion.mul_assoc v b b.conj).trans
      ((congrArg v.mul (Quaternion.mul_conj_eq_normSq b)).trans (Quaternion.mul_scalar d v))
  let backward := fun (v : Quaternion) =>
    (Quaternion.mul_assoc v b.conj b).trans
      ((congrArg v.mul (Quaternion.conj_mul_eq_normSq b)).trans (Quaternion.mul_scalar d v))
  Iff.intro
    (fun h =>
      let rebuilt := (congrArg state (backward (coefficients a))).symm.trans
        ((congrArg (fun t : Quad4 => t.mul leg.value) h.right).trans
         (congrArg state (Quaternion.scale_mul_left d (coefficients q) b)))
      Quad4.scale_injective d (fun eq => leg.positiveNorm (Int.ofNat_inj.mp eq)) rebuilt)
    (fun h => And.intro leg.positiveNorm
      ((congrArg (fun t : Quad4 => t.mul leg.value.conj) h).trans
        (congrArg state (forward (coefficients q)))))

def Reaches : SnocList Leg → Quad4 → Quad4 → Prop :=
  SnocList.rec (motive := fun _ => Quad4 → Quad4 → Prop) Eq
    (fun _ last earlier a q =>
      let leg := last True.intro
      Exists (fun mid => And (earlier a mid) (Step mid leg.value.conj leg.value.normSq q)))

def rebuild : SnocList Leg → Quad4 → Quad4 :=
  SnocList.rec (motive := fun _ => Quad4 → Quad4) (fun q => q)
    (fun _ last earlier q => earlier (q.mul (last True.intro).value))

theorem reaches_iff (word : SnocList Leg) (a q : Quad4) :
    Iff (Reaches word a q) (Eq a (rebuild word q)) :=
  SnocList.rec (motive := fun w => ∀ x y, Iff (Reaches w x y) (Eq x (rebuild w y)))
    (fun _ _ => Iff.intro (fun h => h) (fun h => h))
    (fun earlier last ih x y =>
      let leg := last True.intro
      Iff.intro
        (fun h => h.elim (fun mid both =>
          ((ih x mid).mp both.left).trans
            (congrArg (rebuild earlier) ((undo_iff mid y leg).mp both.right))))
        (fun h => Exists.intro (y.mul leg.value)
          (And.intro ((ih x (y.mul leg.value)).mpr h)
            ((undo_iff (y.mul leg.value) y leg).mpr rfl)))) word a q

end Omega.NativeUndoWord
