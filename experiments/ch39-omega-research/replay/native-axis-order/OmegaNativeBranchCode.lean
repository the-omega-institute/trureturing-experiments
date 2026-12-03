module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaRayIncidence

noncomputable section
@[expose] public section
namespace Omega.NativeBranchCode
open Omega.HurwitzTransitions Omega.RayIncidence
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def corner (b c : Bool) : Quaternion :=
  ⟨Int.zero,Int.one,signed b Int.one,signed c Int.one⟩

def diagonalHits (q : Quaternion) : Nat :=
  let n := q.normSq
  let n3 := (n.add n).add n
  sumBit fun a => sumBit fun b => sumBit fun c => sumBit fun d =>
    let image := (q.mul (corner c d)).mul q.conj
    let v := ((corner a b).dot image).natAbs
    indicator ((Nat.beq v n).or (Nat.beq v n3))

structure Counts where
  axes : Nat
  diagonals : Nat

def counts (q : Quaternion) : Counts := ⟨hits q,diagonalHits q⟩

def nine : Int := i3.mul i3

/-- Exhibits the depth-one and depth-two collisions and the sharp depth-three spacing. -/
theorem decoder_witnesses :
    And (Eq (counts ⟨Int.zero,Int.one,Int.one,i3⟩) ⟨Nat.zero,Nat.zero⟩)
    (And (Eq (counts ⟨Int.zero,Int.one,i2,Int.ofNat four⟩) ⟨Nat.zero,two⟩)
    (And (Eq (counts ⟨Int.one,i2,i3,nine⟩) ⟨Nat.zero.succ,Nat.zero⟩)
         (Eq (counts ⟨Int.zero,Int.one,Int.one,Int.ofNat four⟩) ⟨Nat.zero,Nat.zero.succ⟩))) :=
  ⟨rfl,rfl,rfl,rfl⟩

end Omega.NativeBranchCode
