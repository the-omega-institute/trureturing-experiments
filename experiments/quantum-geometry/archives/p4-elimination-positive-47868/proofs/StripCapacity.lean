import PairDecrement
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open P4Radix.LoadCheck (B Hit f s chain both constHit bound grow idHit widen subHit)
open P4Radix.ImportWord (limit)
open GuardBounds (cap subject)
open private Scalar Scalar.code Scalar.value fst snd lit comp pair sub sub_value dispatch dispatch_value repeatStep arg
  from D5.S0.Rewriting.TypedSKRunCode
open private dividePow divide_pow boundedStrip from BinaryStrip
open private lessFlag lessFlag_value from PairBoundaryCode
open private literal literal_value from StreamJoin
open private litHit compareAdmissible from PositiveFrontCapacity
open private minusFour minus_exact from Strip
open private width from Prefix
open private comp_value from CheckedCompact
open P4PreparedEliminationRoot (Γ root)

def framePair := Nat.pair 38 subject
def value := subject.unpair.2
def shiftCount := 35
def shifted : Scalar := comp (dividePow 6) (pair (comp snd snd) (sub fst (lit 3)))

theorem sizes : subject.unpair.1 = 50 ∧ value = 724286120665091 ∧
    value < limit 6 ∧ value/2^shiftCount ≤ 22000 ∧
    framePair < 2^256 := by decide +kernel

private theorem minus_hit (n : Nat) (small : n ≤ 22000) :
    Hit cap minusFour n := by
  have fit : n < cap := by unfold cap; omega
  apply chain (both (idHit fit) (constHit fit (by decide +kernel)))
  simp only [pair, arg, id_eq, lit]
  have step (j : Nat) : ((Scalar.value P4PairPredecessor.fast)^[j]) n = n-j := by
    induction j with
    | zero => rfl
    | succ j ih => rw [Function.iterate_succ_apply', ih, P4PairPredecessor.fast_value]; omega
  apply loop_at n 4 cap (2^4095) _ (by unfold B; omega)
    (by decide) le_rfl (by decide +kernel)
  · intro j _
    rw [step]
    exact fast_at _ (by omega)
  · intro j _
    rw [step]
    unfold B
    omega

private theorem parser_at (n : Nat) (hn : n ≤ 22000)
    (op : Scalar) (read : Hit cap op framePair) (v : Scalar.value op framePair = n) :
    Hit cap (dispatch (sub fst (lit 3)) op (comp minusFour op)) framePair := by
  have full : framePair < cap := by decide +kernel
  have input : B 1024 framePair := by unfold B; decide +kernel
  have test : Hit cap (sub fst (lit 3)) framePair :=
    subHit (by decide +kernel) (f full) (constHit full (by decide +kernel))
      (by decide +kernel) (by decide +kernel)
  have small : B 512 (Scalar.value (sub fst (lit 3)) framePair) := by unfold B; decide +kernel
  apply IndexedWindow.Bounded.dispatchWide (by unfold IndexedWindow.Bounded.enough; decide +kernel)
    input test small
  · exact fun _ => ⟨read, by rw [v]; unfold B; omega⟩
  · intro _
    refine ⟨chain read (by rw [v]; exact minus_hit _ hn),?_⟩
    simp only [comp, v, minus_exact, B]
    omega

private theorem drop_hit : Hit cap (sub fst (lit 3)) framePair := by
  have full : framePair < cap := by decide +kernel
  have depth : 2^2049 ≤ cap := by decide +kernel
  exact subHit depth (f full) (constHit full (by decide +kernel))
    (by simp only [fst, framePair, Nat.unpair_pair]; decide) (by simp only [lit]; decide)

private theorem size_hit : Hit cap (sub (comp fst snd) (sub fst (lit 3))) framePair := by
  have full : framePair < cap := by decide +kernel
  have depth : 2^2049 ≤ cap := by decide +kernel
  have useful : Scalar.value snd framePair < cap := (Nat.unpair_right_le _).trans_lt full
  have sz : Hit cap (comp fst snd) framePair := chain (s full) (f useful)
  exact subHit depth sz drop_hit
    (by simp only [comp, fst, snd, framePair, Nat.unpair_pair, sizes.1]; decide)
    (by simp only [sub_value, fst, lit, framePair, Nat.unpair_pair]; decide)

private theorem half_hit : Hit cap shifted framePair := by
  have full : framePair < cap := by decide +kernel
  have useful : Scalar.value snd framePair < cap := (Nat.unpair_right_le _).trans_lt full
  have data : Hit cap (comp snd snd) framePair := chain (s full) (s useful)
  apply chain (both data drop_hit)
  have valueEq : Scalar.value (pair (comp snd snd) (sub fst (lit 3))) framePair =
      Nat.pair value shiftCount := by
    simp only [pair, comp, snd, fst, sub_value, lit, framePair, Nat.unpair_pair, value, shiftCount]
  rw [valueEq]
  exact divide_at 6 value shiftCount le_rfl sizes.2.2.1 (by decide)

private theorem shifted_value : Scalar.value shifted framePair = value/2^shiftCount := by
  have input : Scalar.value (pair (comp snd snd) (sub fst (lit 3))) framePair =
      Nat.pair value shiftCount := by
    simp only [pair, comp, snd, fst, sub_value, lit, framePair, Nat.unpair_pair, value, shiftCount]
  rw [shifted, comp_value, input]
  exact divide_pow 6 value shiftCount sizes.2.2.1

private theorem dispatch_hit :
    Hit cap (dispatch (sub fst (lit 3)) shifted (comp minusFour shifted)) framePair :=
  parser_at _ sizes.2.2.2.1 shifted half_hit shifted_value

theorem bounded_strip_hit : Hit cap (boundedStrip 6) framePair := by
  have eq : boundedStrip 6 =
      pair (sub (comp fst snd) (sub fst (lit 3)))
        (dispatch (sub fst (lit 3)) shifted (comp minusFour shifted)) := rfl
  rw [eq]
  exact both size_hit dispatch_hit

private theorem select_body {g p y : Scalar} {x : Nat}
    (fit : B 1024 x) (test : Hit cap g x) (flag : Scalar.value g x = 1)
    (body : Hit cap y x) (small : B 512 (Scalar.value y x)) :
    Hit cap (dispatch g p y) x := by
  apply IndexedWindow.Bounded.dispatchWide (by unfold IndexedWindow.Bounded.enough; decide +kernel)
    fit test (by rw [flag]; unfold B; decide)
  · intro zero
    exact False.elim (one_ne_zero (flag.symm.trans zero))
  · exact fun _ => ⟨body,small⟩

private theorem expected_value : Scalar.value (BinaryStrip.scalar 6) framePair = 444155640 := by
  have exactInput : framePair = Nat.pair (width Γ) (TypedSKValueCodec.bitCode (TypedSKCodec.encodeInput Γ root)) :=
    by decide +kernel
  have result := BinaryStrip.exact_strip 6 Γ root
  rw [BinaryStrip.run, Scalar.correct, Part.some_inj] at result
  rw [exactInput, result]
  decide +kernel

theorem strip_at_cap : (BinaryStrip.run 6).evaln cap (Nat.pair 38 subject) = some 444155640 := by
  let gate := comp lessFlag (pair (comp snd snd) (literal 5 (limit 6)))
  have full : framePair < cap := by decide +kernel
  have useful : Scalar.value snd framePair < cap := (Nat.unpair_right_le _).trans_lt full
  have data : Hit cap (comp snd snd) framePair := chain (s full) (s useful)
  have ready := both data (litHit full (by decide +kernel : limit 6 < cap) 5)
  have flag : Hit cap gate framePair := by
    apply chain ready
    simp only [pair, literal_value, comp, snd, framePair, Nat.unpair_pair]
    exact compareAdmissible (by unfold IndexedWindow.Bounded.enough; decide +kernel)
      (by unfold B; decide +kernel) (by unfold B; decide +kernel)
  have one : Scalar.value gate framePair = 1 := by
    simp only [gate, comp, pair, framePair, snd, Nat.unpair_pair, literal_value, lessFlag_value]
    exact ite_eq_left sizes.2.2.1
  have inner_value : Scalar.value (boundedStrip 6) framePair = 444155640 := by
    have eq := expected_value
    rw [BinaryStrip.scalar, dispatch_value, one, ite_eq_right one_ne_zero] at eq
    exact eq
  have result : Hit cap (BinaryStrip.scalar 6) framePair :=
    select_body (by unfold B; decide +kernel) flag one bounded_strip_hit (by rw [inner_value]; unfold B; decide)
  rw [Hit, expected_value] at result
  exact result

#print axioms strip_at_cap
end Roadmap45.ReportRoute
