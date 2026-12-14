import D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryDyadicThreshold

/-! The comparison at residue three modulo five closes on five raw states. -/

set_option autoImplicit false
set_option warningAsError true

namespace PellMod5RootThree

open Polynomial
open D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryDyadicBlockTransport
open D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryBellGap (score)
open private no_hit_of_side_certificate from
  D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryDyadicThreshold
open BlockCoordinates

private def states : Vector (BlockCoordinates (ZMod 5)) 5 :=
  #v[⟨1, 1, 0, 0, 0⟩, ⟨1, 1, 0, 1, 1⟩, seed, ⟨4, 4, 0, 0, 0⟩, ⟨4, 4, 0, 4, 4⟩]

private def next : Vector (Vector (Fin 5) 3) 5 :=
  #v[#v[4, 4, 0], #v[1, 1, 1], #v[4, 4, 3], #v[4, 4, 0], #v[1, 1, 1]]

private theorem step_eq : ∀ (i : Fin 5) (r : Fin 3), step 3 states[i] r = states[next[i][r]] := by
  decide +kernel

private theorem side_ne_zero :
    ∀ (i : Fin 5) (r : Fin 3), (r = 0 ∨ r = 1) → (step 3 states[i] r).read ≠ 0 := by
  decide +kernel

private theorem fold_in_states (rows : List (Fin 3)) (i : Fin 5) :
    ∃ j : Fin 5, rows.foldl (step 3) states[i] = states[j] := by
  induction rows generalizing i with
  | nil => exact ⟨i, rfl⟩
  | cons row rows ih =>
    simp only [List.foldl_cons, step_eq]
    exact ih next[i][row]

private theorem certificate (rows : List (Fin 3)) (side : Fin 3) (hside : side = 0 ∨ side = 1) :
    (step (3 : ZMod 5) (rows.foldl (step 3) seed) side).read ≠ 0 := by
  let initial : Fin 5 := 2
  change (step (3 : ZMod 5) (rows.foldl (step 3) states[initial]) side).read ≠ 0
  obtain ⟨i, hi⟩ := fold_in_states rows initial
  rw [hi]
  exact side_ne_zero i side hside

def has_hit_at_mod5_root : Prop :=
  ∃ (c : ℝ) (gs : List (Fin 64)) (Q : Polynomial ℤ),
    0 ≤ c ∧ c ≤ 1 ∧ gs ≠ [] ∧ Q.IsPrimitive ∧ Irreducible (Q.map (Int.castRingHom ℚ)) ∧
      Q.eval₂ (Int.castRingHom ℝ) ((1 - c) / 2) = 0 ∧
      Q.eval₂ (Int.castRingHom (ZMod 5)) 3 = 0 ∧ score c gs ^ 2 = 196 / 25

theorem no_hit_at_mod5_root : ¬ has_hit_at_mod5_root := by
  rintro ⟨c, gs, Q, hc, hc₁, hne, hprim, hirr, hroot, hmod, hit⟩
  exact no_hit_of_side_certificate (3 : ZMod 5) certificate hc hc₁ gs hne hprim hirr hroot hmod hit

#print axioms PellMod5RootThree.no_hit_at_mod5_root

end PellMod5RootThree
