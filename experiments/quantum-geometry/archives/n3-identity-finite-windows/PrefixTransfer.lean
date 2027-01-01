import DecisionConsumer
import D5.S0.Computability.WordNetwork.BiTagIndexedRuns

set_option autoImplicit false

namespace ClosedAtomBoundary
open D5.S0.Computability.WordNetwork
open BiTagIndexedRuns (Blocks Cursor IndexedConfig)
open BiTagUniversalReduction (translate sourceLetters sourceControl sourceNativeStates)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
open D5.S0.Rewriting.TypedSK (Ty Term identity)
open Nat.Partrec (Code)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence (firstBudget first_budget_spec)
open D5.S0.Rewriting.TypedSKProofSearch (search)

-- N3's old source-level declaration-mismatch variant, now attached to the
-- original physical start. Keep its subject, normal form and both fuels.
def closedAtomRequest : Request :=
  let a := Ty.atom 0
  let t := identity a
  ⟨[], t, a, ⟨222529, 155971, t⟩⟩
-- Original Q6 WindowReceipt.lean's common loader and window invariant.
private theorem indexed_right {q h : Nat} (p : BiTagInput.Input q h) :
    (BiTagIndexedRuns.load p).expand.tape.right = (BiTagInput.dataTape p).map encodeCell := by
  rw [BiTagIndexedRuns.expand_load]
  rfl
private theorem indexed_left {q h : Nat} (p : BiTagInput.Input q h) :
    (BiTagIndexedRuns.load p).expand.tape.left =
      ((BiTagInput.productionTape p ++
        List.replicate (2 * p.spacerBlocks) BiTagInput.g).reverse).map encodeCell := by
  rw [BiTagIndexedRuns.expand_load]
  rfl

private theorem left_exact (p : Code) (x : Nat) :
    ∃ tail, (BiTagIndexedRuns.load (translate p x)).expand.tape.left =
      (BiTagIndexedRuns.rulePrefix sourceLetters).expand ++ tail := by
  rw [indexed_left, BiTagIndexedRuns.expand_rulePrefix]
  have spacer : (translate p x).spacerBlocks = 0 := rfl
  simp only [BiTagInput.productionTape, spacer, Nat.mul_zero, List.replicate_zero,
    List.append_nil, List.reverse_append, List.map_append]
  exact ⟨_, rfl⟩


private def pad (c : Config) (left right : List Word) : Config :=
  ⟨c.state, ⟨c.tape.left ++ left, c.tape.right ++ right⟩⟩

private theorem tick_pad {states : Nat} (p : Program states) {c c' : Config}
    (hl : c.tape.left ≠ []) (hr : c.tape.right ≠ []) (l r : List Word)
    (step : D5.S0.Computability.WordNetwork.tick p c = .next c') :
    D5.S0.Computability.WordNetwork.tick p (pad c l r) = .next (pad c' l r) := by
  rcases c with ⟨state, ⟨left, right⟩⟩
  cases left with
  | nil => exact (hl rfl).elim
  | cons a left =>
    cases right with
    | nil => exact (hr rfl).elim
    | cons b right =>
      by_cases hs : state.val < states
      · by_cases hb : b.val < 4
        · cases inst : (p.rom[state.val])[b.val] with
          | halt e =>
            simp only [D5.S0.Computability.WordNetwork.tick, Tape.scan, List.headD_cons, dite_eq_left hs, dite_eq_left hb,
              inst] at step
            cases step
          | move s d q =>
            simp only [D5.S0.Computability.WordNetwork.tick, Tape.scan, List.headD_cons, dite_eq_left hs, dite_eq_left hb,
              inst] at step
            cases step
            cases d <;> simp only [pad, D5.S0.Computability.WordNetwork.tick, Tape.scan, List.headD_cons, List.cons_append,
              List.tail_cons, dite_eq_left hs, dite_eq_left hb, inst, Tape.update]
        · have bad : D5.S0.Computability.WordNetwork.tick p ⟨state, ⟨a :: left, b :: right⟩⟩ =
              .invalid .symbol := by
            unfold D5.S0.Computability.WordNetwork.tick
            rw [dite_eq_left hs]
            exact dite_eq_right hb
          rw [bad] at step
          cases step
      · simp only [D5.S0.Computability.WordNetwork.tick, dite_eq_right hs] at step
        cases step

private def safeAdvance {states : Nat} (p : Program states) : Nat → Config → Option Config
  | 0, c => some c
  | n + 1, c =>
    if c.tape.left.isEmpty || c.tape.right.isEmpty then none
    else
      match D5.S0.Computability.WordNetwork.tick p c with
      | .next c' => safeAdvance p n c'
      | _ => none

private theorem safe_for_all_suffixes {states : Nat} (p : Program states) (n : Nat)
    (c out : Config) (h : safeAdvance p n c = some out) (l r : List Word) :
    Advances p n (pad c l r) (pad out l r) := by
  induction n generalizing c with
  | zero =>
    cases h
    exact .zero _
  | succ n ih =>
    simp only [safeAdvance] at h
    split at h
    · cases h
    · rename_i inside
      cases step : D5.S0.Computability.WordNetwork.tick p c with
      | next c' =>
        rw [step] at h
        have hl : c.tape.left ≠ [] := by
          intro empty
          simp [empty] at inside
        have hr : c.tape.right ≠ [] := by
          intro empty
          simp [empty] at inside
        exact .more (tick_pad p hl hr l r step) (ih c' h)
      | halt | invalid =>
        rw [step] at h
        cases h

private def window (n : Nat) : Config :=
  ⟨⟨biTagReference.start.val, Nat.lt_of_lt_of_le biTagReference.start.isLt (by decide)⟩,
    ⟨(BiTagIndexedRuns.rulePrefix sourceLetters).take n, List.replicate n 1⟩⟩

private theorem take_expand (c : Cursor) (n : Nat) : c.take n = c.expand.take n := by
  induction n generalizing c with
  | zero => simp [Cursor.take]
  | succ n ih =>
    have h := c.expand_pop
    cases hp : c.pop with
    | none =>
      rw [hp] at h
      cases he : c.expand with
      | nil => simp [Cursor.take, hp]
      | cons a xs => rw [he] at h; cases h
    | some pair =>
      obtain ⟨a,next⟩ := pair
      rw [hp] at h
      cases he : c.expand with
      | nil => rw [he] at h; cases h
      | cons b xs =>
        rw [he] at h
        change some (a, next.expand) = some (b, xs) at h
        obtain ⟨same, tail⟩ := Prod.mk.inj (Option.some.inj h)
        simp [Cursor.take, hp, ih, same, tail]

private theorem right_zero_window {q h : Nat} (p : BiTagInput.Input q h) (n : Nat)
    (before : p.beforeTag = []) (width : n ≤ 8*q) :
    ∃ tail, (BiTagIndexedRuns.load p).expand.tape.right = List.replicate n 1 ++ tail := by
  rw [indexed_right]
  simp only [BiTagInput.dataTape, before, List.flatMap_nil, List.nil_append]
  have extend (k : Nat) (enough : n ≤ k) (t : List Complexity.Symbol) :
      ∃ tail, (List.replicate k BiTagInput.b ++ t).map encodeCell = List.replicate n 1 ++ tail := by
    have split := List.replicate_append_replicate
      (a := BiTagInput.b) (n := n) (m := k-n)
    rw [Nat.add_sub_of_le enough] at split
    rw [← split, List.append_assoc, List.map_append, List.map_replicate]
    exact ⟨_, rfl⟩
  unfold BiTagInput.eData
  split
  · simp only [List.append_assoc]
    apply extend
    have hmul : 8*q ≤ 8*q*(h+1) := by
      simpa using Nat.mul_le_mul_left (8*q) (show 1 ≤ h+1 by omega)
    exact width.trans (hmul.trans (Nat.le_add_right _ _))
  · rw [List.append_assoc]
    apply extend
    exact width.trans (by simpa using Nat.mul_le_mul_left (8*q) (show 1 ≤ p.tag.val+1 by omega))

private theorem original_window (p : Code) (x n : Nat) (size : n ≤ 8*sourceLetters) :
    ∃ l r, (BiTagIndexedRuns.load (translate p x)).expand = pad (window n) l r := by
  obtain ⟨ls,lh⟩ := left_exact p x
  obtain ⟨rs,rh⟩ := right_zero_window (translate p x) n rfl size
  let pre := (BiTagIndexedRuns.rulePrefix sourceLetters).expand
  have lsplit := List.take_append_drop n pre
  refine ⟨pre.drop n ++ ls, rs, ?_⟩
  change Config.mk _ ⟨(BiTagIndexedRuns.load (translate p x)).expand.tape.left,
    (BiTagIndexedRuns.load (translate p x)).expand.tape.right⟩ = _
  rw [lh,rh]
  simp only [pad, window, take_expand, ← List.append_assoc, lsplit, pre]
  rfl

def six : Program 6 := table
private def fixedVerifier : Code := programWithEvaluator
  (D5.S0.Rewriting.TypedSKRunCode.compile D5.S0.Rewriting.TypedSKExecutableAcceptance.normalizingTarget)
private theorem prefix_fuel_exhausted {states : Nat} {p : Program states}
    {n : Nat} {a b : Config} (path : Advances p n a b) (m : Nat) (within : m ≤ n) :
    run p m a = none := by
  induction path generalizing m with
  | zero =>
    have h : m = 0 := Nat.eq_zero_of_le_zero within
    subst m
    rfl
  | more step _ ih =>
    cases m with
    | zero => rfl
    | succ m =>
      rw [run, step]
      exact ih m (Nat.le_of_succ_le_succ within)
def controlRequest : Request :=
  { closedAtomRequest with declared := .arr closedAtomRequest.declared closedAtomRequest.declared }

private theorem verified8192 : (safeAdvance table 8192 (window 513)).isSome = true := by
  decide +kernel

private theorem start_split (r : Request) :
    ∃ l u, initial r = pad (window 513) l u := by
  obtain ⟨l, u, eq⟩ := original_window fixedVerifier (pack r) 513 (by decide)
  rw [BiTagIndexedRuns.expand_load] at eq
  exact ⟨l, u, eq⟩

/-- The observed window can be replayed from every initial configuration with
this exact near part. The supplied full left and right suffixes are kept. -/
theorem transport_archived_endpoint {last : Config}
    (verified : safeAdvance table 8192 (window 513) = some last) (l r : List Word) :
    Advances table 8192 (pad (window 513) l r) (pad last l r) :=
  safe_for_all_suffixes table 8192 _ _ verified l r

theorem two_actual_starts_to_archived_boundary :
    ∃ ln rn lp rp last,
      initial closedAtomRequest = pad (window 513) ln rn ∧
      initial controlRequest = pad (window 513) lp rp ∧
      safeAdvance table 8192 (window 513) = some last ∧
      Advances table 8192 (initial closedAtomRequest) (pad last ln rn) ∧
      Advances table 8192 (initial controlRequest) (pad last lp rp) := by
  obtain ⟨ln, rn, neg⟩ := start_split closedAtomRequest
  obtain ⟨lp, rp, pos⟩ := start_split controlRequest
  have h := verified8192
  cases e : safeAdvance table 8192 (window 513) with
  | none => rw [e] at h; cases h
  | some result =>
    refine ⟨ln, rn, lp, rp, result, neg, pos, rfl, ?_, ?_⟩
    · rw [neg]; exact transport_archived_endpoint e ln rn
    · rw [pos]; exact transport_archived_endpoint e lp rp

private theorem checked_take {n : Nat} {c last : Config}
    (done : safeAdvance table n c = some last) (k : Nat) (hk : k ≤ n) :
    ∃ mid, safeAdvance table k c = some mid := by
  induction n generalizing c k with
  | zero =>
    have hz : k = 0 := Nat.eq_zero_of_le_zero hk
    subst k
    exact ⟨c, rfl⟩
  | succ n ih =>
    cases k with
    | zero => exact ⟨c, rfl⟩
    | succ k =>
      simp only [safeAdvance] at done ⊢
      split at done
      · cases done
      · rename_i h
        rw [ite_eq_right h]
        cases tickEq : tick table c with
        | next next =>
          rw [tickEq] at done
          exact ih done k (Nat.le_of_succ_le_succ hk)
        | halt | invalid =>
          rw [tickEq] at done
          cases done

/-- At each step of the received prefix the two full configurations have the
same near configuration and their own untouched exact suffixes. -/
theorem common_prefix_each_boundary (k : Nat) (within : k ≤ 8192) :
    ∃ ln rn lp rp mid,
      initial closedAtomRequest = pad (window 513) ln rn ∧
      initial controlRequest = pad (window 513) lp rp ∧
      safeAdvance table k (window 513) = some mid ∧
      Advances table k (initial closedAtomRequest) (pad mid ln rn) ∧
      Advances table k (initial controlRequest) (pad mid lp rp) := by
  obtain ⟨ln, rn, neg⟩ := start_split closedAtomRequest
  obtain ⟨lp, rp, pos⟩ := start_split controlRequest
  obtain ⟨_, _, _, _, _, _, _, full, _, _⟩ := two_actual_starts_to_archived_boundary
  obtain ⟨mid, done⟩ := checked_take full k within
  refine ⟨ln, rn, lp, rp, mid, neg, pos, done, ?_, ?_⟩
  · rw [neg]; exact safe_for_all_suffixes table k _ _ done ln rn
  · rw [pos]; exact safe_for_all_suffixes table k _ _ done lp rp

theorem first_budget_gt_8192 : 8192 < firstBudget closedAtomRequest := by
  obtain ⟨_, _, _, _, _, _, _, _, path, _⟩ := two_actual_starts_to_archived_boundary
  obtain ⟨_, stopped, _, _⟩ := (first_budget_spec closedAtomRequest).2
  by_contra! h
  have empty := prefix_fuel_exhausted path (firstBudget closedAtomRequest) h
  rw [empty] at stopped
  exact Option.some_ne_none _ stopped.symm

#print axioms two_actual_starts_to_archived_boundary
#print axioms common_prefix_each_boundary
#print axioms first_budget_gt_8192
end ClosedAtomBoundary
