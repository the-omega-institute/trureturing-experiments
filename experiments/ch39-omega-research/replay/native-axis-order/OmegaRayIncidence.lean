module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaHurwitzTransitions

noncomputable section
@[expose] public section
namespace Omega.RayIncidence
open Omega.HurwitzTransitions
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def axisI : Quaternion := ⟨Int.zero,Int.one,Int.zero,Int.zero⟩
def axisJ : Quaternion := ⟨Int.zero,Int.zero,Int.one,Int.zero⟩
def axisK : Quaternion := ⟨Int.zero,Int.zero,Int.zero,Int.one⟩

def axisHits (q a : Quaternion) : Nat :=
  let n := q.dot q
  let col := (q.mul a).mul q.conj
  sumBit fun b => sumBit fun c => sumBit fun d =>
    let value := (signed b col.x).add ((signed c col.y).add (signed d col.z))
    indicator (Nat.beq (value.sub n).natAbs Nat.zero)

def columnHits (q : Quaternion) : Nat :=
  ((axisHits q axisI).add (axisHits q axisJ)).add (axisHits q axisK)

def hits (q : Quaternion) : Nat := (columnHits q).add (columnHits q.conj)

def i2 : Int := Int.one.add Int.one
def i3 : Int := i2.add Int.one
def i5 : Int := i2.add i3

/-- Every attainable mixed-branch incidence multiplicity has an explicit integer quaternion witness. -/
theorem six_witnesses :
    And (Eq (hits ⟨Int.zero,Int.one,Int.one,i3⟩) Nat.zero)
    (And (Eq (hits ⟨Int.one,i2,i3,i5⟩) Nat.zero.succ)
    (And (Eq (hits ⟨Int.zero,Int.one,i2,i5⟩) two)
    (And (Eq (hits ⟨Int.zero,Int.one,Int.one,Int.one⟩) (four.add two))
    (And (Eq (hits ⟨Int.zero,Int.zero,Int.one,i2⟩) eight)
         (Eq (hits ⟨Int.zero,Int.zero,Int.zero,Int.one⟩) (eight.add (eight.add eight))))))) :=
  ⟨rfl,rfl,rfl,rfl,rfl,rfl⟩

end Omega.RayIncidence
