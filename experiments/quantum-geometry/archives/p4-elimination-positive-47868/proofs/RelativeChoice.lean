import RelativeJoin

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open Nat.Partrec (Code)
open D5.S0.Rewriting
open GuardBounds (cap)
open P4Radix.LoadCheck (B Hit f s chain both constHit)
open ReportRoute (bit_hit dispatch_at rootWorld)
open private Scalar Scalar.code Scalar.value fst snd comp pair lit dispatch dispatch_value add add_value repeatStep inc
  from D5.S0.Rewriting.TypedSKRunCode
open private getBit bit_value multiply multiplyStep from BitmapRoundCode
open private introCore introCore_code introAt introBit hypBit elimCore ordered
  width P4CompactRule.rowWire worldIndex oldMarks calcBase from CompactRule
open private addBounded from ObservationHit
open private evaln_pair_at evaln_comp_at from GuardBounds
open private relativeRule from TwoRoundReport

local notation "packedRow" => Roadmap45.RelativeRuleBudget.rowWire

def introArgs := Nat.pair 0 packedRow
def elimArgs := Nat.pair (Nat.pair (Nat.pair 6 0) packedRow) 3

local macro "read_at" : tactic =>
  `(tactic| exact (Read.hit (by repeat' first | apply Read.left | apply Read.right | apply Read.along)
    (by assumption)).1)

theorem selected_fits : selectedArgs < cap := by decide +kernel

theorem selected_shape :
    selectedArgs = Nat.pair (Nat.pair 0 2) (Nat.pair 6 packedRow) := rfl

private theorem left_bits : Scalar.value fst selectedArgs = Nat.pair 0 2 := by
  simp only [selected_shape, fst, Nat.unpair_pair]

private theorem hyp_at_cap : (Scalar.code hypBit).evaln cap selectedArgs = some 0 := by
  have next : Hit cap getBit (Scalar.value fst selectedArgs) := by
    rw [left_bits]
    exact bit_hit (k:=cap) (by decide +kernel) (by decide) (by decide)
  exact eval_hit (chain (f selected_fits) next) (by
    simp only [hypBit, comp, left_bits, bit_value]
    decide)

private theorem old_hit : Hit cap oldMarks selectedArgs := by
  have fit := selected_fits
  unfold oldMarks
  read_at

private theorem row_hit : Hit cap P4CompactRule.rowWire selectedArgs := by
  have fit := selected_fits
  unfold P4CompactRule.rowWire
  read_at

private theorem world_hit : Hit cap worldIndex selectedArgs := by
  have fit := selected_fits
  unfold worldIndex
  read_at

private theorem width_hit : Hit cap width selectedArgs := by
  have fit := selected_fits
  unfold width P4CompactRule.rowWire
  read_at

private theorem intro_arg : Scalar.value (pair worldIndex P4CompactRule.rowWire) selectedArgs = introArgs := by
  simp only [selected_shape, worldIndex, P4CompactRule.rowWire, introArgs, comp, pair, fst, snd, Nat.unpair_pair]

private theorem intro_zero_at (x : Nat) (fit : B 1024 x) (isZero : x.unpair.2 = 0) :
    Hit cap (dispatch snd (lit 0) (comp getBit (pair fst (comp P4PairPredecessor.fast snd)))) x := by
  have full := IndexedWindow.Bounded.big cap_enough fit
  apply dispatch_at (by unfold cap; decide +kernel) fit (s full)
  · rw [show Scalar.value snd x = 0 from isZero]; unfold B; decide
  · intro _
    exact ⟨constHit full (Nat.two_pow_pos _), by change 0 < 2^900; decide⟩
  · intro changed
    exact False.elim (changed isZero)

theorem introBit_of_intro
    (evaluation : P4CompactIntro.readThenIntro.evaln cap introArgs = some 0) :
    (Scalar.code introBit).evaln cap selectedArgs = some 0 := by
  have readIn := eval_hit (both world_hit row_hit) intro_arg
  have core : (Scalar.code introCore).evaln cap introArgs = some 0 :=
    congrArg (fun c : Code => c.evaln cap introArgs) introCore_code |>.trans evaluation
  have into : (Scalar.code introAt).evaln cap selectedArgs = some 0 := evaln_comp_at _ _ _ _ _ readIn core
  have marks : Scalar.value oldMarks selectedArgs = 6 := by
    simp only [selected_shape, oldMarks, comp, fst, snd, Nat.unpair_pair]
  have gate := evaln_pair_at _ _ _ _ _ (eval_hit old_hit marks) into
  have finish := intro_zero_at (Nat.pair 6 0) (by unfold B; decide) (by rw [Nat.unpair_pair])
  have exactZero : Code.evaln cap
      (Scalar.code (dispatch snd (lit 0) (comp getBit (pair fst (comp P4PairPredecessor.fast snd)))))
      (Nat.pair 6 0) = some 0 :=
    eval_hit finish (by simp only [dispatch_value, snd, Nat.unpair_pair, ite_true, lit])
  exact evaln_comp_at _ _ _ _ _ gate exactZero

private theorem zero_multiply (n k : Nat) (small : n ≤ 3) (budget : 2^2050 + n ≤ k) :
    (Scalar.code multiply).evaln k (Nat.pair 0 n) = some 0 := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => omega
    | succ k =>
      change (Code.prec .zero (Scalar.code multiplyStep)).evaln (k+1) (Nat.pair 0 0) = _
      simp [Code.evaln.eq_8, Code.evaln.eq_2, Nat.unpaired, Nat.pair]
  | succ n ih =>
    cases k with
    | zero => omega
    | succ k =>
      have prev := ih k (by omega) (by omega)
      have bound : n ≤ 2 := by omega
      have entry : Nat.pair 0 (n+1) ≤ k := by
        have num : Nat.pair 0 (n+1) ≤ 9 := by interval_cases n <;> decide
        omega
      let x := Nat.pair 0 (Nat.pair n 0)
      have tiny : x ≤ 81 := by dsimp only [x]; interval_cases n <;> decide
      have fit : x < k+1 := by omega
      have p : Scalar.value fst x = 0 := by simp only [x, fst, Nat.unpair_pair]
      have q : Scalar.value (comp snd snd) x = 0 := by simp only [x, comp, snd, Nat.unpair_pair]
      have tail : Hit (k+1) (comp snd snd) x :=
        chain (s fit) (s ((Nat.unpair_right_le _).trans_lt fit))
      have sum : Hit (k+1) multiplyStep x :=
        addBounded (by unfold IndexedWindow.Bounded.enough; omega) (f fit) tail
          (by rw [p]; decide) (by rw [q]; decide)
      have take : (Scalar.code multiplyStep).evaln (k+1) x = some 0 := by
        change _ = some (Scalar.value multiplyStep x) at sum
        rw [show Scalar.value multiplyStep x = 0 from by simp only [multiplyStep, add_value, p, q, Nat.zero_add]] at sum
        exact sum
      change (Code.prec .zero (Scalar.code multiplyStep)).evaln (k+1) (Nat.pair 0 (n+1)) = _
      change (Code.prec .zero (Scalar.code multiplyStep)).evaln k (Nat.pair 0 n) = _ at prev
      simp [Code.evaln.eq_8, entry, Nat.unpaired, Nat.unpair_pair, prev]
      exact take

private theorem zero_base : (Scalar.code multiply).evaln cap (Nat.pair 0 3) = some 0 :=
  zero_multiply 3 cap (by decide) (by unfold cap; decide +kernel)

theorem evalElim_of_scan
    (scan : P4CompactPriority.selectElim.evaln cap elimArgs = some 4) :
    (Scalar.code elimCore).evaln cap selectedArgs = some 4 := by
  have worldWidth : Scalar.value (pair worldIndex width) selectedArgs = Nat.pair 0 3 := by
    simp only [pair, worldIndex, width, P4CompactRule.rowWire, comp, fst, snd, selected_shape, Nat.unpair_pair]
    decide +kernel
  have base : (Scalar.code calcBase).evaln cap selectedArgs = some 0 :=
    evaln_comp_at _ _ _ _ _ (eval_hit (both world_hit width_hit) worldWidth) zero_base
  have baseHit := (hit_value_of_eq base).1
  have argHit := both (both (both old_hit baseHit) row_hit) width_hit
  have argVal : Scalar.value (pair (pair (pair oldMarks calcBase) P4CompactRule.rowWire) width) selectedArgs =
      elimArgs := by
    simp only [pair, oldMarks, width, P4CompactRule.rowWire, comp, fst, snd, selected_shape, Nat.unpair_pair,
      elimArgs]
    decide +kernel
  exact evaln_comp_at _ _ _ _ _ (eval_hit argHit argVal) scan

theorem next_of_scan
    (intro : P4CompactIntro.readThenIntro.evaln cap introArgs = some 0)
    (elim : P4CompactPriority.selectElim.evaln cap elimArgs = some 4) :
    P4CompactRule.nextRule.evaln cap selectedArgs = some 4 := by
  obtain ⟨hh,hv⟩ := hit_value_of_eq hyp_at_cap
  obtain ⟨ih,iv⟩ := hit_value_of_eq (introBit_of_intro intro)
  obtain ⟨eh,ev⟩ := hit_value_of_eq (evalElim_of_scan elim)
  have fit : B 1024 selectedArgs := by unfold B; decide +kernel
  have enough : 2^4095 ≤ cap := by unfold cap; decide +kernel
  have inner : Hit cap (dispatch introBit elimCore (lit 2)) selectedArgs :=
    dispatch_at enough fit ih (by rw [iv]; unfold B; decide)
      (fun _ => ⟨eh, by rw [ev]; unfold B; decide⟩)
      (fun no => False.elim (no iv))
  have value : Scalar.value (dispatch introBit elimCore (lit 2)) selectedArgs = 4 := by
    simp only [dispatch_value, iv, ite_true, ev]
  have chosen : Hit cap ordered selectedArgs :=
    dispatch_at enough fit hh (by rw [hv]; unfold B; decide)
      (fun _ => ⟨inner, by rw [value]; unfold B; decide⟩)
      (fun no => False.elim (no hv))
  exact eval_hit chosen (by simp only [ordered, dispatch_value, hv, ite_true, iv, ev])

theorem relative_of_scans
    (row : P4ShallowRuleRow.fromTable.evaln cap rowArgs = some packedRow)
    (intro : P4CompactIntro.readThenIntro.evaln cap introArgs = some 0)
    (elim : P4CompactPriority.selectElim.evaln cap elimArgs = some 4) :
    relativeRule.evaln cap rootWorld = some 4 :=
  relative_of_row_ordered row (next_of_scan intro elim)

#print axioms introBit_of_intro
#print axioms evalElim_of_scan
#print axioms next_of_scan
#print axioms relative_of_scans
end Roadmap45.RelativeRuleBudget
