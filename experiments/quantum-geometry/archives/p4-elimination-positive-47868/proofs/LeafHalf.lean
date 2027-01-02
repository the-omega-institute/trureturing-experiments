import LeafArithmetic
import LeafDivide

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open D5.S0.Rewriting
open Nat.Partrec (Code)
open P4Radix.LoadCheck (Hit B f s i constHit idHit chain both bound grow ok)
open IndexedWindow.Bounded (dispatchWide)
open private Scalar Scalar.value fst snd comp arg pair lit add add_value dispatch dispatch_value divide divide_value repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private P4PairHalf.addRow P4PairHalf.rows P4PairHalf.multiply P4PairHalf.multiply_value
  shell shell_value splitShell productAndTail P4PairHalf.finish from PairHalf

private theorem mul_half {k x y : Nat} (fuel : 2^2051 ≤ k)
    (xx : x ≤ 40) (yy : y ≤ 20) :
    Hit k P4PairHalf.multiply (Nat.pair x y) := by
  have sh : B 512 (Nat.pair x y) :=
    bound (p:=256) (xx.trans_lt (by decide)) (yy.trans_lt (by decide))
  have fits := ok sh (by omega : 2^512 ≤ k)
  have seed : B 256 (Nat.pair 0 x) :=
    bound (p:=128) (by unfold B; decide) (xx.trans_lt (by decide))
  have loop : Hit k (repeatStep P4PairHalf.addRow) (Nat.pair (Nat.pair 0 x) y) := by
    apply P4Radix.LoadCheck.loopHit _ _ _ (2^2050) _ seed (by omega) (by decide) (by omega)
    · intro t ht
      rw [P4PairHalf.rows, Nat.zero_add]
      have prod : x*t ≤ 800 :=
        (Nat.mul_le_mul xx (show t ≤ 20 by omega))
      have b : B 256 (Nat.pair (x*t) x) :=
        bound (p:=128) (prod.trans_lt (by decide)) (xx.trans_lt (by decide))
      have f' := ok b (by decide : 2^256 ≤ 2^2050)
      exact both (plus_at (by decide) (f f') (s f')
        (by simp only [fst, Nat.unpair_pair]; omega)
        (by simp only [snd, Nat.unpair_pair]; omega)) (s f')
    · intro t ht
      rw [P4PairHalf.rows, Nat.zero_add]
      have prod : x*t ≤ 800 := Nat.mul_le_mul xx (show t ≤ 20 by omega)
      exact bound (p:=128) (prod.trans_lt (by decide)) (xx.trans_lt (by decide))
  apply chain
  · apply chain (both (both (constHit (n:=0) fits (by omega)) (f fits)) (s fits))
    simpa only [pair, lit, fst, snd, Nat.unpair_pair] using loop
  · simp only [comp, pair, lit, fst, snd, Nat.unpair_pair, repeatStep, P4PairHalf.rows, Nat.zero_add]
    have prod : x*y ≤ 800 := Nat.mul_le_mul xx yy
    exact f (ok (bound (p:=128) (prod.trans_lt (by decide)) (xx.trans_lt (by decide))) (by omega))

private theorem shell_at {k a b : Nat} (fuel : 2^2051 ≤ k) (aa : a ≤ 40) (bb : b ≤ 40) :
    Hit k shell (Nat.pair a b) := by
  let x := Nat.pair a b
  have smallA : B 256 a := aa.trans_lt (by decide)
  have smallB : B 256 b := bb.trans_lt (by decide)
  have room : B 1024 x := grow (bound smallA smallB) (by decide)
  have fits : x < k := ok room (by omega)
  have compare := IndexedWindow.Bounded.lessHit (k:=k)
    (by unfold IndexedWindow.Bounded.enough; omega) (aa.trans_lt (by decide)) (bb.trans_lt (by decide))
  have flag : B 512 (Scalar.value lessFlag x) := by
    rw [show x = Nat.pair a b from rfl, lessFlag_value]
    unfold B
    split <;> decide
  have sum := plus_at (by omega : 2^2049 ≤ k) (f fits) (s fits)
    (by simp only [fst, x, Nat.unpair_pair]; omega)
    (by simp only [snd, x, Nat.unpair_pair]; omega)
  unfold shell
  apply dispatchWide (by unfold IndexedWindow.Bounded.enough; omega) room compare flag
  · intro _
    refine ⟨both (f fits) sum, ?_⟩
    simp only [pair, fst, x, Nat.unpair_pair, add_value, snd]
    exact bound smallA (by unfold B; omega)
  · intro _
    refine ⟨both (s fits) (f fits), ?_⟩
    simp only [pair, fst, snd, x, Nat.unpair_pair]
    exact bound smallB smallA

private theorem tail_at {k m r : Nat} (fuel : 2^2051 ≤ k) (mm : m ≤ 40) (rr : r ≤ 64)
    (small : r + (m%2)*m ≤ 64) :
    Hit k productAndTail (Nat.pair (Nat.pair m r) (Nat.pair (m/2) (m%2))) := by
  let x := Nat.pair (Nat.pair m r) (Nat.pair (m/2) (m%2))
  let root := comp fst fst
  let rem := comp snd fst
  let half := comp fst snd
  let odd := comp snd snd
  let sq := comp P4PairHalf.multiply (pair root half)
  let reduced := dispatch odd rem (add rem root)
  have mr : B 512 (Nat.pair m r) :=
    bound (p:=256) (mm.trans_lt (by decide)) (rr.trans_lt (by decide))
  have bits : B 512 (Nat.pair (m/2) (m%2)) :=
    bound (p:=256) (by unfold B; omega) (by unfold B; omega)
  have form : B 1024 x := bound mr bits
  have full := ok form (by omega : 2^1024 ≤ k)
  have xl := (Nat.unpair_left_le _).trans_lt full
  have xr := (Nat.unpair_right_le _).trans_lt full
  have mh : Hit k root x := chain (f full) (f xl)
  have rh : Hit k rem x := chain (f full) (s xl)
  have dh : Hit k half x := chain (s full) (f xr)
  have oh : Hit k odd x := chain (s full) (s xr)
  have sqh : Hit k sq x := by
    apply chain (both mh dh)
    simp only [pair, root, half, comp, fst, snd, x, Nat.unpair_pair]
    exact mul_half fuel mm (by omega)
  have remv : Scalar.value rem x = r := by simp only [rem, comp, fst, snd, x, Nat.unpair_pair]
  have rootv : Scalar.value root x = m := by simp only [root, comp, fst, x, Nat.unpair_pair]
  have oddv : Scalar.value odd x = m%2 := by simp only [odd, comp, snd, x, Nat.unpair_pair]
  have rv : Scalar.value reduced x = r+(m%2)*m := by
    simp only [reduced, dispatch_value, oddv, remv, rootv, add_value]
    have v : m%2 = 0 ∨ m%2 = 1 := by omega
    rcases v with t|t <;> simp [t]
  have compute : Hit k reduced x := by
    apply dispatchWide (by unfold IndexedWindow.Bounded.enough; omega) form oh
    · rw [oddv]; unfold B; omega
    · intro _
      exact ⟨rh, by rw [remv]; unfold B; omega⟩
    · intro _
      refine ⟨plus_at (by omega) rh mh (by rw [remv]; omega) (by rw [rootv]; omega), ?_⟩
      rw [add_value, remv, rootv]
      unfold B
      omega
  have pairHit := both sqh (chain compute (by rw [rv]; exact div64 (by omega) small))
  apply chain pairHit
  simp only [pair, sq, comp, P4PairHalf.multiply_value, root, half, x, fst, snd, Nat.unpair_pair,
    divide_value 2 rfl, rv]
  let z := m*(m/2)
  let n := r+(m%2)*m
  have zr : z ≤ 800 := Nat.mul_le_mul mm (show m/2 ≤ 20 by omega)
  have nb : B 512 (Nat.pair (n/2) (n%2)) :=
    bound (p:=256) (by unfold B n; omega) (by unfold B; omega)
  have fit := ok (bound (p:=512) (zr.trans_lt (by decide)) nb) (by omega : 2^1024 ≤ k)
  have inside := (Nat.unpair_right_le _).trans_lt fit
  have fromA := chain (s fit) (f inside)
  have fromB := chain (s fit) (s inside)
  unfold P4PairHalf.finish
  exact both (plus_at (by omega) (f fit) fromA
    (by simp only [fst, Nat.unpair_pair]; omega)
    (by simp only [comp, fst, snd, Nat.unpair_pair]; omega)) fromB

private theorem split_at {k m r : Nat} (fuel : 2^2051 ≤ k) (mm : m ≤ 40) (rr : r ≤ 64)
    (small : r+(m%2)*m ≤ 64) :
    Hit k splitShell (Nat.pair m r) := by
  have fit := ok (bound (p:=256) (mm.trans_lt (by decide)) (rr.trans_lt (by decide)))
    (by omega : 2^512 ≤ k)
  have d : Hit k (comp (divide 2) fst) (Nat.pair m r) := by
    apply chain (f fit)
    simp only [fst, Nat.unpair_pair]
    exact div64 (by omega) (by omega)
  apply chain (both (idHit fit) d)
  simp only [pair, arg, id_eq, comp, fst, Nat.unpair_pair, divide_value 2 rfl]
  exact tail_at fuel mm rr small

theorem halve_at {k n : Nat} (fuel : 2^2051 ≤ k)
    (a : n.unpair.1 ≤ 40) (b : n.unpair.2 ≤ 40)
    (r : (Scalar.value shell n).unpair.2 ≤ 64)
    (s : (Scalar.value shell n).unpair.2 +
      ((Scalar.value shell n).unpair.1 % 2)*(Scalar.value shell n).unpair.1 ≤ 64) :
    Hit k P4PairHalf.halve n := by
  have base : Hit k shell n := by
    rw [← Nat.pair_unpair n]
    exact shell_at fuel a b
  apply chain base
  generalize eq : Scalar.value shell n = q at r s ⊢
  have boundM : q.unpair.1 ≤ 40 := by
    rw [← eq, ← Nat.pair_unpair n, shell_value]
    split <;> simpa only [Nat.unpair_pair]
  rw [← Nat.pair_unpair q]
  exact split_at fuel boundM r s

#print axioms halve_at
end Roadmap45.RelativeRuleBudget
