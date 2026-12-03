module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaHurwitzTransitions

noncomputable section
@[expose] public section
namespace Omega.NativeAmbiguity
open Omega.HurwitzTransitions
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def sixtyFour : Int := (Int.ofNat eight).mul (Int.ofNat eight)

def sixth (q : Quaternion) : Quaternion :=
  let q3 := q.mul (q.mul q)
  q3.mul q3

def sixthScalar (s : State) : Int :=
  State.rec (fun a _ => Axis.rec sixtyFour sixtyFour.neg sixtyFour.neg sixtyFour.neg a)
    (fun _ _ => sixtyFour) s

/-- Every doubled Hurwitz representative has sixth power plus or minus 64. -/
theorem sixth_power (s : State) :
    Eq (sixth (representative s)) (Quaternion.scalar (sixthScalar s)) :=
  match s with
  | .axis .scalar .false => rfl
  | .axis .scalar .true => rfl
  | .axis .i .false => rfl
  | .axis .i .true => rfl
  | .axis .j .false => rfl
  | .axis .j .true => rfl
  | .axis .k .false => rfl
  | .axis .k .true => rfl
  | .half .false ⟨.false,.false,.false⟩ => rfl
  | .half .false ⟨.false,.false,.true⟩ => rfl
  | .half .false ⟨.false,.true,.false⟩ => rfl
  | .half .false ⟨.false,.true,.true⟩ => rfl
  | .half .false ⟨.true,.false,.false⟩ => rfl
  | .half .false ⟨.true,.false,.true⟩ => rfl
  | .half .false ⟨.true,.true,.false⟩ => rfl
  | .half .false ⟨.true,.true,.true⟩ => rfl
  | .half .true ⟨.false,.false,.false⟩ => rfl
  | .half .true ⟨.false,.false,.true⟩ => rfl
  | .half .true ⟨.false,.true,.false⟩ => rfl
  | .half .true ⟨.false,.true,.true⟩ => rfl
  | .half .true ⟨.true,.false,.false⟩ => rfl
  | .half .true ⟨.true,.false,.true⟩ => rfl
  | .half .true ⟨.true,.true,.false⟩ => rfl
  | .half .true ⟨.true,.true,.true⟩ => rfl

def scalarReadings (l r : Quaternion) : Quaternion :=
  let step := fun x : Quaternion => (l.mul x).mul r.conj
  let y := step Quaternion.one
  let z := step y
  ⟨Int.one,y.w,z.w,(step z).w⟩

/-- The same first two absolute overlaps at the scalar ray can have zero or unit third overlap. -/
theorem ambiguous_pair :
    let r := gate ⟨Bool.false,Bool.false,Bool.false⟩
    let l := gate ⟨Bool.true,Bool.false,Bool.false⟩
    let i := axisRepresentative .i Bool.false
    let t := Int.ofNat two
    let e := Int.ofNat eight
    And (Eq (scalarReadings i r) ⟨Int.one,t,e,Int.zero⟩)
      (Eq (scalarReadings l r) ⟨Int.one,t,e,sixtyFour⟩) := ⟨rfl,rfl⟩

end Omega.NativeAmbiguity
