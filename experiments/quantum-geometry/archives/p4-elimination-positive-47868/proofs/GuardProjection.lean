import TrajectoryWire
import Branch06
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192

namespace Roadmap45.FixedGuardCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting.P4Radix.LoadCheck (Hit f s both chain flagHit small idHit)
open GuardBounds (cap physical)
open private Scalar Scalar.code Scalar.value fst snd lit comp pair guarded positive
  from D5.S0.Rewriting.TypedSKRunCode
open private afterCheck prepared compact inflate inflate_compact replayNormalizer from GuardedWire
open private frame results check testNormal from Wire
open private testClaimFast from ClaimRepair
open private emitFast from FastWireStrip
open private evaln_comp_at evaln_pair_at cap_split from GuardBounds

attribute [local irreducible] testClaimFast testNormal emitFast physical

def checkerCarry : Nat := Scalar.value prepared physical
def resident : Nat := Scalar.value compact physical

private inductive Projection : Scalar → Prop
  | left : Projection fst
  | right : Projection snd
  | compose {a b : Scalar} : Projection a → Projection b → Projection (comp a b)

private theorem Projection.exact {p : Scalar} (shape : Projection p) {x : Nat}
    (fit : x < cap) : Hit cap p x ∧ Scalar.value p x ≤ x := by
  induction shape generalizing x with
  | left => exact ⟨f fit, Nat.unpair_left_le _⟩
  | right => exact ⟨s fit, Nat.unpair_right_le _⟩
  | compose _ _ left right =>
    obtain ⟨takeB, smallB⟩ := right fit
    obtain ⟨takeA, smallA⟩ := left (smallB.trans_lt fit)
    exact ⟨chain takeB takeA, smallA.trans smallB⟩

local macro "project_hits" : tactic =>
  `(tactic| (repeat' first | apply both | exact (Projection.exact (by
      repeat' first | apply Projection.left | apply Projection.right | apply Projection.compose)
      (by assumption)).1))

theorem physical_fits : physical < cap := by
  rw [GuardBounds.physical_is_retained]
  decide +kernel

theorem compact_hit : Hit cap compact physical := by
  have fit := physical_fits
  unfold compact frame check replayNormalizer results
  project_hits

theorem resident_fits : resident < cap := by
  obtain ⟨_, _, _, _, _, _, normEntry, _⟩ := GuardBounds.fixed_guard_inputs
  exact (Nat.left_le_pair _ 1).trans_lt normEntry

theorem inflate_hit : (Scalar.code inflate).evaln cap resident = some physical := by
  have fit := resident_fits
  have read : Hit cap inflate resident := by
    unfold inflate
    dsimp only
    project_hits
  change (Scalar.code inflate).evaln cap resident = some (Scalar.value inflate resident) at read
  rwa [show Scalar.value inflate resident = physical from inflate_compact _] at read

theorem prepared_hit
    (claim : (Scalar.code testClaimFast).evaln cap physical = some 1) :
    (Scalar.code prepared).evaln cap physical = some checkerCarry := by
  obtain ⟨claimValue, _, _, _, _, _, _, _⟩ := GuardBounds.fixed_guard_inputs
  have claimHit : Hit cap testClaimFast physical := by
    change (Scalar.code testClaimFast).evaln cap physical = some (Scalar.value testClaimFast physical)
    rwa [claimValue]
  exact both claimHit compact_hit

theorem prepared_shape : checkerCarry = Nat.pair 1 resident := by
  obtain ⟨claimValue, _, _, _, _, _, _, _⟩ := GuardBounds.fixed_guard_inputs
  change Nat.pair (Scalar.value testClaimFast physical) resident = _
  rw [claimValue]

theorem checker_carry_fits : checkerCarry < cap := by
  obtain ⟨_, _, _, _, entry, _, _, _⟩ := GuardBounds.fixed_guard_inputs
  exact (Nat.left_le_pair _ 1).trans_lt entry

#print axioms compact_hit
#print axioms inflate_hit
#print axioms prepared_hit
end Roadmap45.FixedGuardCapacity
