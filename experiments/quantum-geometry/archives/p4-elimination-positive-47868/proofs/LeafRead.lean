import LeafHalf
import LeafSubtract
import LeafItems

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
set_option maxHeartbeats 800000
namespace Roadmap45.RelativeRuleBudget

open D5.S0.Rewriting
open Nat.Partrec (Code)
open GuardBounds (cap)
open P4Radix.LoadCheck (Hit B f s i both chain bound grow ok)
open private Scalar Scalar.code Scalar.value fst snd comp pair lit inc choose repeatStep sub_value
  from D5.S0.Rewriting.TypedSKRunCode
open private P4CompactRowRead.select P4CompactRowRead.header widthArg countArg payload inRange offset
  shifted kept lowField fieldRest takeQuotient divTwo P4CompactRowRead.half low_value quotient from CompactRowRead
open private shell from PairHalf
open private multiply powerOfTwo power_value from BitmapRoundCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private D5.S0.Rewriting.P4ShallowRuleRow.produce from ShallowRuleRow
open private D5.S0.Rewriting.P4TwoRoundReport.relativeRule from TwoRoundReport

local notation "rate" => (2^2051)
local notation "bits" => (1664 : Nat)

private theorem at_shift (k j : Nat) (budget : rate ≤ k) (hj : j ≤ 15) :
    Hit k divTwo (bits/2^j) := by
  have fits (z : Nat) (hz : z ≤ 700000) : z < k := by omega
  apply chain
  · apply halve_at budget
    all_goals interval_cases j <;> decide +kernel
  · rw [P4PairHalf.halve_value]
    exact f (fits _ (by interval_cases j <;> decide +kernel))

private theorem quot_at {k p n : Nat} (fuel : 2^2052 ≤ k) (nn : p+n ≤ 15) :
    Hit k takeQuotient (Nat.pair (bits/2^p) n) := by
  have small : B 256 (bits/2^p) := (Nat.div_le_self _ _).trans_lt (by decide)
  have iterate (t : Nat) : ((Scalar.value divTwo)^[t]) (bits/2^p) = bits/2^(p+t) := by
    induction t with
    | zero => rfl
    | succ t ih =>
      rw [Function.iterate_succ_apply', ih, P4CompactRowRead.half, Nat.div_div_eq_div_mul]
      rfl
  apply P4Radix.LoadCheck.loopHit _ _ _ rate _ small (by omega) (by decide) (by omega)
  · intro j hj
    rw [iterate]
    exact at_shift _ _ le_rfl (by omega)
  · intro j hj
    rw [iterate]
    exact (Nat.div_le_self _ _).trans_lt (by decide)

private theorem low_at {k p : Nat} (fuel : 2^2052 ≤ k) (hp : p ≤ 12) :
    Hit k lowField (Nat.pair (bits/2^p) 3) := by
  let n := bits/2^p
  let x := Nat.pair n 3
  have nSmall : n ≤ 1664 := Nat.div_le_self _ _
  have fit : x < k := ok (bound (p:=256) (nSmall.trans_lt (by decide)) (show 3 < 2^256 by decide))
    (by omega : 2^512 ≤ k)
  have powered : Hit k (comp powerOfTwo snd) x := by
    apply chain (s fit)
    simp only [snd, x, Nat.unpair_pair]
    exact power_at (by omega) (by decide)
  have rest : Hit k fieldRest x := by
    apply chain (both (quot_at fuel (by omega : p+3 ≤ 15)) powered)
    simp only [pair, comp, snd, Nat.unpair_pair, quotient, power_value]
    have product : n / 2^3 * 8 ≤ n := Nat.div_mul_le_self n 8
    exact multiply_at (by omega) ((Nat.div_le_self _ _).trans (nSmall.trans (by decide)))
      (by decide) (product.trans (nSmall.trans (by decide)))
  unfold lowField
  refine subtract_at (by omega) (f fit) rest ?_ ?_
  · simp only [fst, Nat.unpair_pair]
    omega
  · have product : n / 2^3 * 8 ≤ n := Nat.div_mul_le_self n 8
    simp only [fieldRest, comp, pair, multiply, quotient, power_value, snd, Nat.unpair_pair]
    exact product.trans (nSmall.trans (by decide))

private theorem row_number : rowWire = Nat.pair (Nat.pair 3 5) bits := by decide +kernel

private theorem at_column {k j : Nat} (fuel : 2^4095 ≤ k) (hj : j < 5) :
    Hit k P4CompactRowRead.select (columnArgs j) := by
  let x := columnArgs j
  have xExact : x = Nat.pair (Nat.pair (Nat.pair 3 5) bits) j := by
    simp only [x, columnArgs, row_number]
  have room : B 1024 x := by
    dsimp only [x]
    interval_cases j <;> unfold B <;> decide +kernel
  have full := ok room (by omega : 2^1024 ≤ k)
  have x0 := (Nat.unpair_left_le _).trans_lt full
  have x00 := (Nat.unpair_left_le _).trans_lt x0
  have hhead : Hit k P4CompactRowRead.header x := chain (f full) (f x0)
  have wHit : Hit k widthArg x := chain hhead (f x00)
  have cHit : Hit k countArg x := chain hhead (s x00)
  have pHit : Hit k payload x := chain (f full) (s x0)
  have w : Scalar.value widthArg x = 3 := by simp only [widthArg, P4CompactRowRead.header, comp, fst, xExact, Nat.unpair_pair]
  have c : Scalar.value countArg x = 5 := by simp only [countArg, P4CompactRowRead.header, comp, fst, snd, xExact, Nat.unpair_pair]
  have p : Scalar.value payload x = bits := by simp only [payload, comp, fst, snd, xExact, Nat.unpair_pair]
  have i : Scalar.value snd x = j := by simp only [snd, xExact, Nat.unpair_pair]
  have range : Hit k inRange x := by
    apply chain (both (s full) cHit)
    simp only [pair, i, c]
    exact IndexedWindow.Bounded.lessHit (k:=k)
      (by unfold IndexedWindow.Bounded.enough; omega) (by omega) (by decide)
  have one : Scalar.value inRange x = 1 := by
    simp only [inRange, comp, pair, i, c, lessFlag_value, hj, ite_true]
  have offsetHit : Hit k offset x := by
    apply chain (both wHit (s full))
    simp only [pair, w, i]
    exact multiply_at (by omega) (by decide) (by omega) (by omega)
  have offV : Scalar.value offset x = 3*j := by
    change (Scalar.value (pair widthArg snd) x).unpair.1 *
      (Scalar.value (pair widthArg snd) x).unpair.2 = _
    simp only [pair, w, i, Nat.unpair_pair]
  have shiftHit : Hit k shifted x := by
    apply chain (both pHit offsetHit)
    simp only [pair, p, offV]
    have hit := quot_at (k:=k) (p:=0) (n:=3*j) (by omega) (by omega)
    simpa only [pow_zero, Nat.div_one] using hit
  have shiftedValue : Scalar.value shifted x = bits / 2^(3*j) := by
    simp only [shifted, comp, pair, p, offV, quotient]
  have subHit : Hit k (comp lowField (pair shifted widthArg)) x := by
    apply chain (both shiftHit wHit)
    simp only [pair, shiftedValue, w]
    exact low_at (by omega) (by omega)
  have subVal : Scalar.value (comp lowField (pair shifted widthArg)) x = (bits/2^(3*j))%8 := by
    simp only [comp, pair, shiftedValue, w, low_value]; rfl
  have live : Hit k kept x := chain subHit (P4Radix.LoadCheck.i (by
    rw [subVal]
    have := Nat.mod_lt (bits/2^(3*j)) (by decide : 0 < 8)
    omega))
  have below : x < k-1 := by unfold B at room; omega
  unfold P4CompactRowRead.select
  exact choose_small (by omega) room range (by rw [one]; unfold B; decide)
    (P4Radix.LoadCheck.constHit below (by omega)) (by change 0 < 2^500; decide)
    (fun _ => live)

theorem column_at {k j : Nat} (fuel : 2^4095 ≤ k) (hj : j < 5) :
    P4CompactRowRead.read.evaln k (columnArgs j) = some (rowDigit j + 1) := by
  have hit := at_column fuel hj
  have value : Scalar.value P4CompactRowRead.select (columnArgs j) = rowDigit j + 1 := by
    interval_cases j <;> decide +kernel
  change _ = some (Scalar.value P4CompactRowRead.select (columnArgs j)) at hit
  rwa [value] at hit

theorem relative_from_row
    (row : (Scalar.code D5.S0.Rewriting.P4ShallowRuleRow.produce).evaln cap rowScanArgs =
      some rowWire) :
    D5.S0.Rewriting.P4TwoRoundReport.relativeRule.evaln cap ReportRoute.rootWorld = some 4 := by
  apply relative_at_cap row
  · exact column_at (by decide +kernel) (by decide)
  · exact column_at (by decide +kernel) (by decide)
  · exact pred_one
  · intro j hj
    exact item_of_column j hj (column_at (by decide +kernel) (by omega))

#print axioms column_at
#print axioms relative_from_row
end Roadmap45.RelativeRuleBudget
