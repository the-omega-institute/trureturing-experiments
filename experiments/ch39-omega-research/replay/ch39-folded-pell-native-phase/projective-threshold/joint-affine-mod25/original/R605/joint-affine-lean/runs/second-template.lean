import D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryDyadicBlockTransport
import Mathlib.Data.ZMod.Basic

/-! A shared exact table for each of two Pell point-residue classes modulo 25. -/

set_option autoImplicit false
set_option warningAsError true

namespace PellJointAffine

open D5.S3.Quantum.AURICOmega.SheetBeat.PellLaboratoryDyadicBlockTransport
open BlockCoordinates

abbrev Residue := ZMod 25
private abbrev State := BlockCoordinates Residue

private def scale (factor : Residue) (s : State) : State :=
  ⟨factor * s.u, factor * s.v, factor * s.z, factor * s.h, factor * s.k⟩

private theorem scale_mul (a b : Residue) (s : State) :
    scale a (scale b s) = scale (a * b) s := by
  cases s
  simp only [scale, mul_assoc]

private theorem step_scale (r factor : Residue) (s : State) (row : Fin 3) :
    step r (scale factor s) row = scale (factor ^ 2) (step r s row) := by
  rcases s with ⟨u, v, z, h, k⟩
  fin_cases row <;>
    norm_num [step, pinch, square, scale, Fin.ext_iff] <;>
    ring_nf <;> trivial

private theorem read_scale (factor : Residue) (s : State) :
    read (scale factor s) = factor * read s := by
  cases s
  simp only [BlockCoordinates.read, scale]
  ring

theorem unit_iff_mod5 (x : Residue) : IsUnit x ↔ x.val % 5 ≠ 0 := by
  have h : (List.finRange 25).all
      (fun i => decide (i.val.Coprime 25 ↔ i.val % 5 ≠ 0)) = true := by decide +kernel
  have hval : x.val.Coprime 25 ↔ x.val % 5 ≠ 0 :=
    of_decide_eq_true (List.all_eq_true.mp h ⟨x.val, x.val_lt⟩ (List.mem_finRange _))
  rw [← hval]
  simpa only [ZMod.natCast_zmod_val] using ZMod.isUnit_iff_coprime x.val 25

private theorem five_sq : (5 : Residue) * 5 = 0 := by decide +kernel

theorem affine_mul (a b c e d : Residue) :
    (a + 5*d*b) * (c + 5*d*e) = a*c + 5*d*(a*e + b*c) := by
  calc
    _ = a*c + 5*d*(a*e + b*c) + ((5 : Residue)*5)*d^2*b*e := by ring
    _ = _ := by rw [five_sq]; simp

theorem affine_inverse (a b c d : Residue) (h : a*b = 1) :
    (a + 5*d*c) * (b - 5*d*c*b^2) = 1 := by
  calc
    _ = a*b + 5*d*c*b*(1-a*b) - ((5 : Residue)*5)*d^2*c^2*b^2 := by ring
    _ = _ := by rw [h, five_sq]; simp

private def firstUnit (s : State) : Residue :=
  if s.u.val % 5 ≠ 0 then s.u else
  if s.v.val % 5 ≠ 0 then s.v else
  if s.z.val % 5 ≠ 0 then s.z else
  if s.h.val % 5 ≠ 0 then s.h else s.k

set_option maxRecDepth 8192 in
private def table2 : Vector Nat 285 := #v[
@@TABLE_2@@
]

set_option maxRecDepth 8192 in
private def table4 : Vector Nat 313 := #v[
@@TABLE_4@@
]

/-- One packed row holds five base coordinates, five slopes, and three indices. -/
private def field (word offset width : Nat) : Nat :=
  (word >>> offset) % (2 ^ width)

private def point (base : Residue) (digit : Fin 5) : Residue :=
  base + 5 * (digit.val : Residue)

private def state {n : Nat} (table : Vector Nat n) (i : Fin n) (digit : Fin 5) : State :=
  let word := table[i]
  let coord (j : Nat) : Residue :=
    (field word (5*j) 5 : Residue) + 5 * (digit.val : Residue) *
      (field word (25 + 3*j) 3 : Residue)
  ⟨coord 0, coord 1, coord 2, coord 3, coord 4⟩

private def nextIndex {n : Nat} (table : Vector Nat n) (i : Fin n) (row : Fin 3) : Nat :=
  field table[i] (40 + 9*row.val) 9

private def successor {n : Nat} (table : Vector Nat n) (i : Fin n) (row : Fin 3) : Fin n :=
  if h : nextIndex table i row < n then ⟨nextIndex table i row, h⟩ else i

private def factor {n : Nat} (table : Vector Nat n) (base : Residue)
    (i : Fin n) (digit : Fin 5) (row : Fin 3) : Residue :=
  firstUnit (step (point base digit) (state table i digit) row)

private abbrev EdgeGood {n : Nat} (table : Vector Nat n) (base : Residue)
    (i : Fin n) (digit : Fin 5) (row : Fin 3) : Prop :=
  let f := factor table base i digit row
  nextIndex table i row < n ∧ f.val % 5 ≠ 0 ∧
    step (point base digit) (state table i digit) row = scale f (state table (successor table i row) digit)

private abbrev SideNonzero {n : Nat} (table : Vector Nat n) (base : Residue)
    (i : Fin n) (digit : Fin 5) (row : Fin 3) : Prop :=
  read (step (point base digit) (state table i digit) row) ≠ 0

private abbrev EntryGood {n : Nat} (table : Vector Nat n) (base : Residue)
    (exception : Fin 5) (i : Fin n) (digit : Fin 5) : Prop :=
  EdgeGood table base i digit 0 ∧ EdgeGood table base i digit 1 ∧ EdgeGood table base i digit 2 ∧
    (digit ≠ exception → SideNonzero table base i digit 0 ∧ SideNonzero table base i digit 1)

private def checkEntry {n : Nat} (table : Vector Nat n) (base : Residue)
    (exception : Fin 5) (i : Fin n) : Bool :=
  (List.finRange 5).all (fun digit => decide (EntryGood table base exception i digit))

private theorem entry_checked {n : Nat} {table : Vector Nat n} {base : Residue}
    {exception : Fin 5} (cert : (List.finRange n).all (checkEntry table base exception) = true)
    (i : Fin n) (digit : Fin 5) : EntryGood table base exception i digit :=
  of_decide_eq_true
    (List.all_eq_true.mp (List.all_eq_true.mp cert i (List.mem_finRange i)) digit (List.mem_finRange digit))

private theorem edge_checked {n : Nat} {table : Vector Nat n} {base : Residue}
    {exception : Fin 5} (cert : (List.finRange n).all (checkEntry table base exception) = true)
    (i : Fin n) (digit : Fin 5) (row : Fin 3) : EdgeGood table base i digit row := by
  obtain ⟨h0, h1, h2, _⟩ := entry_checked cert i digit
  fin_cases row
  · exact h0
  · exact h1
  · exact h2

private theorem folded_state {n : Nat} {table : Vector Nat n} {base : Residue}
    {exception : Fin 5} (cert : (List.finRange n).all (checkEntry table base exception) = true)
    (digit : Fin 5) (rows : List (Fin 3)) (i : Fin n) (u : Residue)
    (hu : IsUnit u) :
    ∃ j v, IsUnit v ∧ rows.foldl (step (point base digit)) (scale u (state table i digit)) =
      scale v (state table j digit) := by
  induction rows generalizing i u with
  | nil => exact ⟨i, u, hu, rfl⟩
  | cons row rows ih =>
    obtain ⟨_, hf, heq⟩ := edge_checked cert i digit row
    simp only [List.foldl_cons, step_scale, heq, scale_mul]
    exact ih (successor table i row) (u ^ 2 * factor table base i digit row)
      ((hu.pow 2).mul ((unit_iff_mod5 _).mpr hf))

private theorem side_nonzero {n : Nat} {table : Vector Nat n} {base : Residue}
    {exception : Fin 5} (cert : (List.finRange n).all (checkEntry table base exception) = true)
    (digit : Fin 5) (hd : digit ≠ exception) (initial : Fin n)
    (hs : (seed : State) = scale 4 (state table initial digit))
    (rows : List (Fin 3)) (side : Fin 3) (hside : side = 0 ∨ side = 1) :
    read (step (point base digit) (rows.foldl (step (point base digit)) seed) side) ≠ 0 := by
  have h4 : IsUnit (4 : Residue) := (unit_iff_mod5 _).mpr (by decide +kernel)
  obtain ⟨i, u, hu, hi⟩ := folded_state cert digit rows initial 4 h4
  obtain ⟨h0, h1⟩ := (entry_checked cert i digit).2.2.2 hd
  have hn : SideNonzero table base i digit side := by
    rcases hside with rfl | rfl
    · exact h0
    · exact h1
  rw [hs, hi, step_scale, read_scale]
  intro hz
  obtain ⟨inverse, hinv⟩ := isUnit_iff_exists_inv'.mp (hu.pow 2)
  have h := congrArg (inverse * ·) hz
  rw [← mul_assoc, hinv, one_mul, mul_zero] at h
  exact hn h

set_option maxRecDepth 16384 in
set_option maxHeartbeats 20000000 in
private theorem table2_checked : (List.finRange 285).all (checkEntry table2 2 4) = true := by
  decide +kernel

set_option maxRecDepth 16384 in
set_option maxHeartbeats 20000000 in
private theorem table4_checked : (List.finRange 313).all (checkEntry table4 4 0) = true := by
  decide +kernel

/-- A nonzero comparison for any chronological prefix followed by a side row. -/
def SideCertificate (r : Residue) : Prop :=
  ∀ (rows : List (Fin 3)) (side : Fin 3), (side = 0 ∨ side = 1) →
    read (step r (rows.foldl (step r) seed) side) ≠ 0

theorem side_base_two (d : Fin 5) (hd : d ≠ 4) : SideCertificate (2 + 5*(d.val : Residue)) := by
  have hseed : ∀ d : Fin 5, (seed : State) = scale 4 (state table2 0 d) := by decide +kernel
  exact side_nonzero table2_checked d hd 0 (hseed d)

theorem side_base_four (d : Fin 5) (hd : d ≠ 0) : SideCertificate (4 + 5*(d.val : Residue)) := by
  have hseed : ∀ d : Fin 5, (seed : State) = scale 4 (state table4 0 d) := by decide +kernel
  exact side_nonzero table4_checked d hd 0 (hseed d)

theorem exceptions_word_31 :
    read (step (22 : Residue) (step 22 seed 2) 0) = 0 ∧
    read (step (4 : Residue) (step 4 seed 2) 0) = 0 := by decide +kernel

theorem side_for_successful_point (r : Residue)
    (hr : r = 2 ∨ r = 7 ∨ r = 12 ∨ r = 17 ∨ r = 9 ∨ r = 14 ∨ r = 19 ∨ r = 24) :
    SideCertificate r := by
  rcases hr with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · exact side_base_two 0 (by decide)
  · exact side_base_two 1 (by decide)
  · exact side_base_two 2 (by decide)
  · exact side_base_two 3 (by decide)
  · exact side_base_four 1 (by decide)
  · exact side_base_four 2 (by decide)
  · exact side_base_four 3 (by decide)
  · exact side_base_four 4 (by decide)

#print axioms PellJointAffine.unit_iff_mod5
#print axioms PellJointAffine.affine_inverse
#print axioms PellJointAffine.side_for_successful_point
#print axioms PellJointAffine.exceptions_word_31

end PellJointAffine
