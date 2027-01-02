import LoadedCap

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReplayCapInduction

open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open Roadmap45.IndexedWindow (step replay frame fromOriginal initialWindow initial_valid)
open Roadmap45.RandomAccessTape (Window IndexedAdvances)
open Roadmap45.LoadedCap (bits packed cap lastBudget resident)
open private Scalar.code repeatStep from D5.S0.Rewriting.TypedSKRunCode

private theorem replay_zero (net : Program 4008) (budget seed : Nat)
    (entry : Nat.pair seed 0 < budget) :
    (replay net).evaln budget (Nat.pair seed 0) = some seed := by
  cases budget with
  | zero => omega
  | succ k =>
    have entry' : Nat.pair seed 0 ≤ k := by omega
    have seed' : seed ≤ k := (Nat.left_le_pair seed 0).trans entry'
    simp [replay, repeatStep, Code.evaln, Nat.unpaired, Nat.unpair_pair, Code.id,
      Nat.pair_unpair, entry', seed']

private theorem replay_succ (net : Program 4008) (k seed i before after : Nat)
    (entry : Nat.pair seed (i+1) < k+1)
    (wrap : Nat.pair seed (Nat.pair i before) < k+1)
    (earlier : (replay net).evaln k (Nat.pair seed i) = some before)
    (one : (step net).evaln (k+1) before = some after) :
    (replay net).evaln (k+1) (Nat.pair seed (i+1)) = some after := by
  have entry' : Nat.pair seed (i+1) ≤ k := by omega
  have wrap' : Nat.pair seed (Nat.pair i before) ≤ k := by omega
  have inner : Nat.pair i before ≤ k := (Nat.right_le_pair seed _).trans wrap'
  simp only [replay, repeatStep] at earlier ⊢
  simp [Code.evaln.eq_8, Code.evaln.eq_7, Code.evaln.eq_5, Nat.unpaired,
    Nat.unpair_pair, entry', wrap', inner, earlier, step] at one ⊢
  exact one

/-- Budget at index i is base+i. The seed is constant on the recursive spine.
Only the result of the preceding call is carried into the selected step. -/
theorem replay_spine (net : Program 4008) (base : Nat) (x : Nat → Nat) (n : Nat)
    (entry : ∀ i ≤ n, Nat.pair (x 0) i < base+i)
    (wrap : ∀ i < n, Nat.pair (x 0) (Nat.pair i (x i)) < base+(i+1))
    (each : ∀ i < n, (step net).evaln (base+(i+1)) (x i) = some (x (i+1))) :
    (replay net).evaln (base+n) (Nat.pair (x 0) n) = some (x n) := by
  induction n with
  | zero =>
    have fit : Nat.pair (x 0) 0 < base := by simpa only [Nat.add_zero] using entry 0 le_rfl
    simpa only [Nat.add_zero] using replay_zero net base (x 0) fit
  | succ k ih =>
    have earlier := ih
      (fun i hi => entry i (hi.trans (Nat.le_succ k)))
      (fun i hi => wrap i (hi.trans (Nat.lt_succ_self k)))
      (fun i hi => each i (hi.trans (Nat.lt_succ_self k)))
    exact replay_succ net (base+k) (x 0) k (x k) (x (k+1))
      (entry (k+1) le_rfl) (wrap k (Nat.lt_succ_self k)) earlier (each k (Nat.lt_succ_self k))

/-- The old initial-window budget already discharges the entire spine.
Each transfer needs its own exact wrapper and reduced parser fuel. -/
theorem k2_replay_and_original (x : Nat → Nat) (n : Nat)
    (within : n ≤ lastBudget) (seed : x 0 = resident)
    (wrap : ∀ i < n, Nat.pair resident (Nat.pair i (x i)) < cap-n+(i+1))
    (each : ∀ i < n, (step checkingTarget.program).evaln (cap-n+(i+1)) (x i) =
      some (x (i+1))) :
    (replay checkingTarget.program).evaln cap (Nat.pair resident n) = some (x n) ∧
    fromOriginal.evaln cap (packed n) = some (x n) := by
  have entry (i : Nat) (hi : i ≤ n) : Nat.pair (x 0) i < cap-n+i := by
    have small := LoadedCap.replay_entry_below i (hi.trans within)
    rw [seed]
    omega
  have final := replay_spine checkingTarget.program (cap-n) x n entry
    (by simpa only [seed] using wrap) each
  have fit : lastBudget ≤ cap := by decide +kernel
  have restored : cap-n+n = cap := Nat.sub_add_cancel (within.trans fit)
  rw [restored, seed] at final
  exact ⟨final, (LoadedCap.bounded_for_all n within).trans final⟩

/-- A common sufficient margin for the steps. Monotonicity lifts these
observed or proved hits to the exact budget at each recursive index. -/
theorem k2_at_uniform_margin (x : Nat → Nat) (n : Nat)
    (within : n ≤ lastBudget) (seed : x 0 = resident)
    (wrap : ∀ i < n, Nat.pair resident (Nat.pair i (x i)) < cap-n+1)
    (each : ∀ i < n, (step checkingTarget.program).evaln (cap-n+1) (x i) =
      some (x (i+1))) :
    fromOriginal.evaln cap (packed n) = some (x n) := by
  refine (k2_replay_and_original x n within seed ?_ ?_).2
  · intro i hi
    exact (wrap i hi).trans_le (by omega)
  · intro i hi
    exact Code.evaln_mono (by omega)
      (show x (i+1) ∈ (step checkingTarget.program).evaln (cap-n+1) (x i) from each i hi)

private theorem k2_initial_exact :
    (⟨(checkingTarget.initial bits).state, (initialWindow bits).toTape⟩ : Config) =
      checkingTarget.initial bits := by
  have tape := Window.place_exact (checkingTarget.initial bits).tape 256 128
    (by change 0 ≤ 128; decide) (by decide +kernel)
  rw [initialWindow, tape]

/-- A simple sufficient frame bound, independent of the table and direction. -/
theorem k2_wrap_of_frame_bits (i stateFrame : Nat) (within : i ≤ lastBudget)
    (small : stateFrame < 2^1023) :
    Nat.pair resident (Nat.pair i stateFrame) < cap-lastBudget := by
  have iSmall : i < 2^1023 := within.trans_lt (by decide +kernel)
  have inner : Nat.pair i stateFrame < 2^2046 := by
    apply (Nat.pair_lt_max_add_one_sq _ _).trans_le
    exact (Nat.pow_le_pow_left (Nat.succ_le_of_lt (Nat.max_lt.mpr ⟨iSmall, small⟩)) 2).trans
      (by decide +kernel)
  have seedSmall : resident < 2^2046 := by decide +kernel
  apply (Nat.pair_lt_max_add_one_sq _ _).trans_le
  exact (Nat.pow_le_pow_left (Nat.succ_le_of_lt (Nat.max_lt.mpr ⟨seedSmall, inner⟩)) 2).trans
    (by decide +kernel)

private theorem follows_states (net : Program 4008) (n : Nat)
    (q : Nat → Word) (w : Nat → Window)
    (path : ∀ i < n, Roadmap45.RandomAccessTape.tick net (q i) (w i) =
      .next (q (i+1)) (w (i+1))) :
    IndexedAdvances net n (q 0) (w 0) (q n) (w n) := by
  induction n generalizing q w with
  | zero => exact .zero _ _
  | succ j ih =>
    exact .more (path 0 (Nat.zero_lt_succ _))
      (ih (fun i => q (i+1)) (fun i => w (i+1))
        (fun i hi => path (i+1) (Nat.succ_lt_succ hi)))

/-- Bind the numeric prefix to the actual K2 source steps, including the
complete left and right tapes at the endpoint. -/
theorem k2_live_prefix (n : Nat) (q : Nat → Word) (w : Nat → Window)
    (within : n ≤ lastBudget)
    (startQ : q 0 = (checkingTarget.initial bits).state)
    (startW : w 0 = initialWindow bits)
    (path : ∀ i < n, Roadmap45.RandomAccessTape.tick checkingTarget.program (q i) (w i) =
      .next (q (i+1)) (w (i+1)))
    (wrap : ∀ i < n, Nat.pair resident (Nat.pair i (frame 0 (q i).val (w i))) <
      cap-n+(i+1))
    (each : ∀ i < n, (step checkingTarget.program).evaln (cap-n+(i+1))
      (frame 0 (q i).val (w i)) = some (frame 0 (q (i+1)).val (w (i+1)))) :
    Advances checkingTarget.program n (checkingTarget.initial bits) ⟨q n,(w n).toTape⟩ ∧
    (replay checkingTarget.program).evaln cap (Nat.pair resident n) =
        some (frame 0 (q n).val (w n)) ∧
    fromOriginal.evaln cap (packed n) = some (frame 0 (q n).val (w n)) := by
  have inv : (w 0).Invariant := by
    rw [startW]
    exact (initial_valid bits (by decide +kernel)).1
  have seed : frame 0 (q 0).val (w 0) = resident := by
    rw [startQ, startW]
    rfl
  have source := ((follows_states _ _ q w path).exact inv).1
  rw [startQ, startW, k2_initial_exact] at source
  exact ⟨source,
    k2_replay_and_original (fun i => frame 0 (q i).val (w i)) n within seed wrap each⟩

/-- Both the original input and returned zero fit the smaller budget.
The intermediate input to zero does not. This requires no machine run. -/
theorem ambient_cap_is_not_margin (k : Nat) :
    (Code.comp .zero .succ).evaln (k+2) k = some 0 ∧
    (Code.comp .zero .succ).evaln (k+1) k = none := by
  have larger : k ≤ k+1 := Nat.le_succ _
  have noRoom : ¬ k+1 ≤ k := by omega
  constructor
  · simp [Code.evaln, larger]
  · simp [Code.evaln, noRoom]

/-- The terminal lookup is one further transfer. Its step receives the full
cap; the preceding live transfers have the shifted lower schedule. -/
theorem k2_first_halt (n : Nat) (q : Nat → Word) (w : Nat → Window) (b : Bool)
    (within : n+1 ≤ lastBudget)
    (startQ : q 0 = (checkingTarget.initial bits).state)
    (startW : w 0 = initialWindow bits)
    (path : ∀ i < n, Roadmap45.RandomAccessTape.tick checkingTarget.program (q i) (w i) =
      .next (q (i+1)) (w (i+1)))
    (halt : Roadmap45.RandomAccessTape.tick checkingTarget.program (q n) (w n) = .halt b (w n))
    (wrap : ∀ i ≤ n, Nat.pair resident (Nat.pair i (frame 0 (q i).val (w i))) <
      cap-(n+1)+(i+1))
    (each : ∀ i < n, (step checkingTarget.program).evaln (cap-(n+1)+(i+1))
      (frame 0 (q i).val (w i)) = some (frame 0 (q (i+1)).val (w (i+1))))
    (terminal : (step checkingTarget.program).evaln cap (frame 0 (q n).val (w n)) =
      some (frame (if b then 5 else 4) 0 (w n))) :
    (∀ k ≤ n, run checkingTarget.program k (checkingTarget.initial bits) = none) ∧
    run checkingTarget.program (n+1) (checkingTarget.initial bits) =
      some (.inr (b,(w n).toTape)) ∧
    (replay checkingTarget.program).evaln cap (Nat.pair resident (n+1)) =
      some (frame (if b then 5 else 4) 0 (w n)) ∧
    fromOriginal.evaln cap (packed (n+1)) = some (frame (if b then 5 else 4) 0 (w n)) := by
  let finish := frame (if b then 5 else 4) 0 (w n)
  let x (i : Nat) := if i ≤ n then frame 0 (q i).val (w i) else finish
  have inv : (w 0).Invariant := by
    rw [startW]
    exact (initial_valid bits (by decide +kernel)).1
  have source := (follows_states _ _ q w path).first_halt inv halt
  rw [startQ, startW, k2_initial_exact] at source
  have seed : x 0 = resident := by
    simp only [x, Nat.zero_le, ite_true, startQ, startW]
    rfl
  have wrapping (i : Nat) (hi : i < n+1) :
      Nat.pair resident (Nat.pair i (x i)) < cap-(n+1)+(i+1) := by
    have le : i ≤ n := Nat.le_of_lt_succ hi
    simpa only [x, ite_eq_left le] using wrap i le
  have steps (i : Nat) (hi : i < n+1) :
      (step checkingTarget.program).evaln (cap-(n+1)+(i+1)) (x i) = some (x (i+1)) := by
    have le := Nat.le_of_lt_succ hi
    by_cases before : i < n
    · simpa only [x, ite_eq_left le, ite_eq_left (Nat.succ_le_of_lt before)] using each i before
    · have eq : i = n := by omega
      subst i
      have capFit : n+1 ≤ cap := within.trans (by decide +kernel)
      simpa only [x, le_rfl, ite_true, ite_eq_right (Nat.not_succ_le_self n),
        Nat.sub_add_cancel capFit] using terminal
  have result := k2_replay_and_original x (n+1) within seed wrapping steps
  refine ⟨source.1, ?_, ?_⟩
  · simpa only [Nat.add_zero] using source.2 0
  · simpa only [x, ite_eq_right (Nat.not_succ_le_self n)] using result

#print axioms replay_spine
#print axioms k2_replay_and_original
#print axioms k2_at_uniform_margin
#print axioms k2_live_prefix
#print axioms k2_first_halt
#print axioms k2_wrap_of_frame_bits
#print axioms ambient_cap_is_not_margin

end Roadmap45.ReplayCapInduction
