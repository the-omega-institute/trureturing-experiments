import Batteries.Tactic.OpenPrivate
import D5.S0.Rewriting.TypedSKProofSearch

set_option autoImplicit false

namespace D5.S0.Rewriting.P4WorldIndices

open TypedSK (Ty)
open TypedSKProofSearch (project)
open private contexts contexts_length states marked rule? sift sift_marked marked_append marked_iff rule_iff introReady elimReady saturate discard state_formula sift_mem state_count world_subset from D5.S0.Rewriting.TypedSKProofSearch

/-- Worlds use the same order as the original search: exclusion first, then
inclusion. The highest bit describes the first formula in the current suffix. -/
def world (formulas : List Ty) (mask : Nat) : List Ty :=
  match formulas with
  | [] => []
  | a :: rest =>
    let half := 2 ^ rest.length
    if mask < half then world rest mask else a :: world rest (mask - half)

def mask (formulas assumptions : List Ty) : Nat :=
  match formulas with
  | [] => 0
  | a :: rest =>
    mask rest assumptions + if a ∈ assumptions then 2 ^ rest.length else 0

theorem mask_fits (formulas assumptions : List Ty) :
    mask formulas assumptions < 2 ^ formulas.length := by
  induction formulas with
  | nil => simp [mask]
  | cons a rest ih =>
    simp only [mask, List.length_cons, Nat.pow_succ, Nat.mul_two]
    split <;> omega

theorem decode_mask (formulas assumptions : List Ty) :
    world formulas (mask formulas assumptions) = project formulas assumptions := by
  induction formulas with
  | nil => rfl
  | cons a rest ih =>
    have small := mask_fits rest assumptions
    by_cases present : a ∈ assumptions
    · have large : ¬ mask rest assumptions + 2 ^ rest.length < 2 ^ rest.length := by omega
      simpa [world, mask, present, large, project] using congrArg (a :: ·) ih
    · simpa [world, mask, present, small, project] using ih

theorem world_reads_original (formulas : List Ty) (index : Nat) (bound : index < 2 ^ formulas.length) :
    (contexts formulas)[index]'(by simpa only [contexts_length] using bound) = world formulas index := by
  induction formulas generalizing index with
  | nil =>
    have zero : index = 0 := by simpa using bound
    subst index
    rfl
  | cons a rest ih =>
    by_cases small : index < 2 ^ rest.length
    · have inLeft : index < (contexts rest).length := by
        simpa only [contexts_length] using small
      rw [show world (a :: rest) index = world rest index from ite_eq_left small]
      simp only [contexts]
      rw [List.getElem_append_left inLeft]
      exact ih index small
    · have after : (contexts rest).length ≤ index := by
        rw [contexts_length]
        omega
      have suffix : index - 2 ^ rest.length < 2 ^ rest.length := by
        simp only [List.length_cons, Nat.pow_succ, Nat.mul_two] at bound
        omega
      rw [show world (a :: rest) index = a :: world rest (index - 2 ^ rest.length) from ite_eq_right small]
      simp only [contexts]
      rw [List.getElem_append_right after, List.getElem_map]
      simp only [contexts_length]
      exact congrArg (a :: ·) (ih (index - 2 ^ rest.length) suffix)

private def setMarks {n : Nat} (flags : Fin n → Bool) (indices : List (Fin n)) (bits : Nat) : Nat :=
  indices.foldl (fun bits i => if flags i then bits ||| 2 ^ i.val else bits) bits

private theorem setMarks_reads {n : Nat} (flags : Fin n → Bool) (indices : List (Fin n))
    (bits : Nat) (i : Fin n) :
    (setMarks flags indices bits).testBit i.val =
      (bits.testBit i.val || (decide (i ∈ indices) && flags i)) := by
  induction indices generalizing bits with
  | nil => simp [setMarks]
  | cons j rest ih =>
    change (setMarks flags rest (if flags j then bits ||| 2 ^ j.val else bits)).testBit i.val = _
    rw [ih]
    by_cases eq : i = j
    · subst j
      cases flags i <;> simp [Nat.testBit_two_pow_self]
    · have valNe : j.val ≠ i.val := fun same => eq (Fin.ext same.symm)
      cases flags j <;> simp [eq, valNe]

def markedStates (formulas : List Ty) (table : List TypedSKProofSearch.Entry) : Nat :=
  let domain := states formulas
  let flags (i : Fin domain.length) := marked table (domain.get i)
  setMarks flags (List.finRange domain.length) 0

/-- All state tests at any old search round can read the same finite index in a
packed mark word. This operation does not infer or omit any state. -/
theorem markedStates_reads (formulas : List Ty) (table : List TypedSKProofSearch.Entry)
    (i : Fin (states formulas).length) :
    (markedStates formulas table).testBit i.val = marked table ((states formulas).get i) := by
  simp [markedStates, setMarks_reads]

private theorem flatten_length {α β : Type} (rows : List α) (cols : List β) :
    (rows.flatMap fun row => cols.map (Prod.mk row)).length = rows.length * cols.length := by
  induction rows with
  | nil => simp
  | cons r rows ih => simp [ih, Nat.succ_mul, Nat.add_comm]

private theorem flatten_get {α β : Type} (rows : List α) (cols : List β)
    (r : Fin rows.length) (c : Fin cols.length) :
    (rows.flatMap fun row => cols.map (Prod.mk row))[r.val * cols.length + c.val]'(by
      have limit := Nat.mul_le_mul_right cols.length (Nat.succ_le_of_lt r.isLt)
      rw [Nat.succ_mul] at limit
      rw [flatten_length]
      omega) = (rows.get r, cols.get c) := by
  induction rows with
  | nil => exact r.elim0
  | cons row rest ih =>
    revert ih
    refine Fin.cases ?_ ?_ r
    · intro _
      simp only [List.flatMap_cons, Fin.val_zero, Nat.zero_mul, Nat.zero_add, List.get_cons_zero]
      change ((cols.map (Prod.mk row)) ++ rest.flatMap
        (fun row => cols.map (Prod.mk row)))[c.val]'_ = (row, cols.get c)
      rw [List.getElem_append_left (by simp), List.getElem_map]
      rfl
    · intro offset ih
      have suffix : (cols.map (Prod.mk row)).length ≤ offset.succ.val * cols.length + c.val := by
        simp only [List.length_map, Fin.val_succ, Nat.succ_mul]
        omega
      simp only [List.flatMap_cons]
      rw [List.getElem_append_right suffix]
      simp only [List.length_map, Fin.val_succ, Nat.succ_mul]
      have indexEq : offset.val * cols.length + cols.length + c.val - cols.length =
          offset.val * cols.length + c.val := by omega
      change _ = (rest.get offset, cols.get c)
      simpa only [indexEq] using ih offset

theorem state_reads_original (formulas : List Ty) (index : Nat) (target : Fin formulas.length)
    (bound : index < 2 ^ formulas.length) :
    let i := index * formulas.length + target.val
    ∃ h : i < (states formulas).length,
      (states formulas)[i] = (world formulas index, formulas.get target) := by
  let context : Fin (contexts formulas).length :=
    ⟨index, by simpa only [contexts_length] using bound⟩
  have selected := flatten_get (contexts formulas) formulas context target
  have endpoint : (contexts formulas).get context = world formulas index :=
    world_reads_original formulas index bound
  rw [endpoint] at selected
  exact ⟨_, selected⟩

private def roundFlags (formulas : List Ty) (table : List TypedSKProofSearch.Entry)
    (pending : List TypedSKProofSearch.State) (i : Fin (states formulas).length) : Bool :=
  let state := (states formulas).get i
  decide (state ∈ pending) && (rule? formulas table state).isSome

def packedRound (formulas : List Ty) (table : List TypedSKProofSearch.Entry)
    (pending : List TypedSKProofSearch.State) : Nat :=
  let domain := states formulas
  setMarks (roundFlags formulas table pending) (List.finRange domain.length)
    (markedStates formulas table)

/-- One packed update preserves the frozen saturation rule and its old-round
discipline, including a round with no newly found states. -/
theorem packedRound_reads (formulas : List Ty) (table : List TypedSKProofSearch.Entry)
    (pending : List TypedSKProofSearch.State) (i : Fin (states formulas).length) :
    (packedRound formulas table pending).testBit i.val =
      marked ((sift formulas table pending) ++ table) ((states formulas).get i) := by
  let state := (states formulas).get i
  simp only [packedRound, setMarks_reads, List.mem_finRange, decide_true, Bool.true_and,
    markedStates_reads, roundFlags]
  apply Bool.eq_iff_iff.mpr
  rw [Bool.or_eq_true, Bool.and_eq_true, decide_eq_true_eq, marked_iff, marked_iff, marked_append]
  have newMark : marked (sift formulas table pending) state = true ↔
      state ∈ pending ∧ (rule? formulas table state).isSome := by
    rw [marked_iff, sift_marked, ← rule_iff]
  exact Or.comm.trans (or_congr (newMark.symm.trans marked_iff) Iff.rfl)

open TypedSK.Ty (arr)

/-- Formula positions depend only on the same ordered list as the original state domain. -/
private def formulaIndex (formulas : List Ty) (a : Ty) : Option (Fin formulas.length) :=
  if h : a ∈ formulas then some ⟨formulas.idxOf a, (List.idxOf_lt_length_iff).mpr h⟩ else none

private theorem formulaIndex_reads (formulas : List Ty) (a : Ty) (i : Fin formulas.length)
    (found : formulaIndex formulas a = some i) : formulas.get i = a := by
  unfold formulaIndex at found
  split at found
  · rename_i h
    obtain rfl := Option.some.inj found
    exact List.getElem_idxOf _
  · cases found

private theorem formulaIndex_missing (formulas : List Ty) (a : Ty)
    (missing : formulaIndex formulas a = none) : a ∉ formulas := by
  intro h
  simp [formulaIndex, h] at missing

private def readMark (formulas : List Ty) (old : Nat) (index : Nat) (a : Ty) : Bool :=
  match formulaIndex formulas a with
  | none => false
  | some i => old.testBit (index * formulas.length + i.val)

private theorem readMark_exact (formulas : List Ty) (table : List TypedSKProofSearch.Entry)
    (all : ∀ e ∈ table, e.1.2 ∈ formulas) (index : Nat) (limit : index < 2 ^ formulas.length)
    (a : Ty) :
    readMark formulas (markedStates formulas table) index a =
      marked table (world formulas index, a) := by
  unfold readMark
  cases found : formulaIndex formulas a with
  | none =>
    have missing := formulaIndex_missing formulas a found
    have unseen : ¬ marked table (world formulas index, a) = true := by
      intro h
      have member := marked_iff.mp h
      obtain ⟨entry, present, eq⟩ := List.mem_map.mp member
      have formulaEq : entry.1.2 = a := congrArg Prod.snd eq
      exact missing (formulaEq ▸ all entry present)
    exact (Bool.eq_false_of_ne_true unseen).symm
  | some i =>
    obtain ⟨valid, eq⟩ := state_reads_original formulas index i limit
    let address : Fin (states formulas).length :=
      ⟨index * formulas.length + i.val, valid⟩
    change (markedStates formulas table).testBit address.val = _
    rw [markedStates_reads]
    change marked table ((states formulas)[index * formulas.length + i.val]'valid) = _
    rw [eq, formulaIndex_reads formulas a i found]

private def introFlag (formulas : List Ty) (old index : Nat) (a : Ty) : Bool :=
  match a with
  | .atom _ => false
  | .arr domain result =>
    readMark formulas old (mask formulas (domain :: world formulas index)) result

private def elimFlag (formulas : List Ty) (old index : Nat) (target domain : Ty) : Bool :=
  readMark formulas old index (arr domain target) && readMark formulas old index domain

/-- This computes the original first-enabled rule using only the addressable
old marks, the formula list and the world index. -/
def numberedRule (formulas : List Ty) (old index : Nat) (goal : Ty) : Option TypedSKProofSearch.Rule :=
  if goal ∈ world formulas index then some .hyp
  else if introFlag formulas old index goal then some .intro
  else (formulas.find? (elimFlag formulas old index goal)).map TypedSKProofSearch.Rule.elim

theorem numberedRule_exact (formulas : List Ty) (table : List TypedSKProofSearch.Entry)
    (all : ∀ e ∈ table, e.1.2 ∈ formulas) (index : Nat) (limit : index < 2 ^ formulas.length)
    (goal : Ty) :
    numberedRule formulas (markedStates formulas table) index goal =
      rule? formulas table (world formulas index, goal) := by
  have introduction : introFlag formulas (markedStates formulas table) index goal =
      introReady formulas table (world formulas index, goal) := by
    cases goal with
    | atom n => rfl
    | arr a b =>
      simp only [introFlag, introReady]
      rw [readMark_exact _ _ all _ (mask_fits _ _) _, decode_mask]
  have elimination : elimFlag formulas (markedStates formulas table) index goal =
      elimReady table (world formulas index, goal) := by
    funext domain
    simp only [elimFlag, elimReady, readMark_exact _ _ all _ limit _]
  rw [numberedRule, rule?, introduction, elimination]

private def numericRoundEntries (formulas : List Ty) (old : Nat)
    (pending : List TypedSKProofSearch.State) : List TypedSKProofSearch.Entry :=
  pending.filterMap fun s =>
    let index := mask formulas s.1
    (numberedRule formulas old index s.2).map fun kind => (s, kind)

private theorem roundEntries_exact (formulas : List Ty) (table : List TypedSKProofSearch.Entry)
    (pending : List TypedSKProofSearch.State)
    (canonical : ∀ s ∈ pending, project formulas s.1 = s.1)
    (all : ∀ e ∈ table, e.1.2 ∈ formulas) :
    numericRoundEntries formulas (markedStates formulas table) pending =
      sift formulas table pending := by
  induction pending with
  | nil => rfl
  | cons s rest ih =>
    have head := numberedRule_exact formulas table all (mask formulas s.1) (mask_fits _ _) s.2
    rw [decode_mask, canonical s (by simp)] at head
    have tail := ih (fun q h => canonical q (by simp [h]))
    simp only [numericRoundEntries, sift, List.filterMap_cons]
    rw [head]
    unfold numericRoundEntries sift at tail
    rw [tail]

private theorem world_project (formulas context : List Ty) (unique : formulas.Nodup)
    (known : context ∈ contexts formulas) : project formulas context = context := by
  induction formulas generalizing context with
  | nil => simp [contexts] at known; subst context; rfl
  | cons a rest ih =>
    have absent : a ∉ rest := (List.nodup_cons.mp unique).1
    have tailUnique := (List.nodup_cons.mp unique).2
    simp only [contexts, List.mem_append] at known
    rcases known with lower | upper
    · have notInWorld : a ∉ context := fun found => absent (world_subset lower found)
      rw [project, List.filter_cons, ite_eq_right (by simpa using notInWorld)]
      exact ih context tailUnique lower
    · obtain ⟨left, there, rfl⟩ := List.mem_map.mp upper
      simp only [project, List.filter_cons, List.mem_cons, true_or, decide_true, ite_true]
      apply congrArg (a :: ·)
      have same : rest.filter (fun t => decide (t = a ∨ t ∈ left)) = project rest left := by
        unfold project
        apply List.filter_congr
        intro x member
        have ne : x ≠ a := fun eq => absent (eq ▸ member)
        simp [ne]
      exact same.trans (ih left tailUnique there)

private def numericSaturation (formulas : List Ty) :
    Nat → List TypedSKProofSearch.State → List TypedSKProofSearch.Entry → List TypedSKProofSearch.Entry
  | 0, _, old => old
  | fuel + 1, pending, old =>
    match numericRoundEntries formulas (markedStates formulas old) pending with
    | [] => old
    | e :: rest => numericSaturation formulas fuel (discard (e :: rest) pending) ((e :: rest) ++ old)

private theorem saturation_exact (formulas : List Ty) (unique : formulas.Nodup) (fuel : Nat)
    (pending : List TypedSKProofSearch.State) (old : List TypedSKProofSearch.Entry)
    (subset : ∀ s ∈ pending, s ∈ states formulas) (inTable : ∀ e ∈ old, e.1.2 ∈ formulas) :
    numericSaturation formulas fuel pending old = saturate formulas fuel pending old := by
  induction fuel generalizing pending old with
  | zero => rfl
  | succ fuel ih =>
    have canonical : ∀ s ∈ pending, project formulas s.1 = s.1 := by
      intro s h
      obtain ⟨context, present, inRow⟩ := List.mem_flatMap.mp (subset s h)
      obtain ⟨target, _, value⟩ := List.mem_map.mp inRow
      subst s
      exact world_project formulas context unique present
    simp only [numericSaturation, saturate, roundEntries_exact _ _ _ canonical inTable]
    cases new : sift formulas old pending with
    | nil => rfl
    | cons entry entries =>
      apply ih
      · intro s mem
        exact subset s (List.mem_filter.mp mem).1
      · intro e mem
        rcases List.mem_append.mp mem with added | before
        · rw [← new] at added
          exact state_formula (subset e.1 (sift_mem added).1)
        · exact inTable e before

/-- The same first-discovery table, produced through numbered old marks. The
actual result retains its rule evidence and newest-round-first order. -/
def addressedTrace (Γ : List Ty) (goal : Ty) : List TypedSKProofSearch.Entry :=
  let u := TypedSKProofSearch.formulas Γ goal
  numericSaturation u (2 ^ u.length * u.length) (states u) []

private theorem deduplicated (xs : List Ty) : xs.eraseDups.Nodup := by
  cases xs with
  | nil => exact List.nodup_nil
  | cons a rest =>
    rw [List.eraseDups_cons, List.nodup_cons]
    constructor
    · simp [List.mem_eraseDups]
    · exact deduplicated _
termination_by xs.length
decreasing_by
  exact Nat.lt_succ_of_le (List.length_filter_le _ _)

theorem addressedTrace_exact (Γ : List Ty) (goal : Ty) :
    addressedTrace Γ goal = TypedSKProofSearch.trace Γ goal := by
  have unique : (TypedSKProofSearch.formulas Γ goal).Nodup := by
    unfold TypedSKProofSearch.formulas
    exact deduplicated _
  simpa only [addressedTrace, TypedSKProofSearch.trace] using
    saturation_exact (TypedSKProofSearch.formulas Γ goal) unique _ _ [] (fun _ h => h) (by simp)

#print axioms addressedTrace_exact

end D5.S0.Rewriting.P4WorldIndices
