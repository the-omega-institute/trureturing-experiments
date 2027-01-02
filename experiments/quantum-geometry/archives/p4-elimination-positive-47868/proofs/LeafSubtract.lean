import LeafArithmetic

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open D5.S0.Rewriting
open Nat.Partrec (Code)
open P4Radix.LoadCheck (B Hit f s i both chain constHit idHit widen bound grow ok)
open private Scalar Scalar.code Scalar.value fst snd comp arg pair pred sub sub_value repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private wideLoop from LeafArithmetic

private theorem pred4096 {k x : Nat} (h : 2^2048 ≤ k) (hx : x ≤ 4096) : Hit k pred x := by
  have X : x < k := hx.trans_lt (lt_of_lt_of_le (by decide : 4096 < 2^2048) h)
  have pre := both (constHit X (show 0 < k by omega)) (idHit X)
  have H (m : Nat) (hm : m ≤ 4096) (j : Nat) (big : 2^1024 + m ≤ j) :
      Code.evaln j (.prec .zero (.comp .left .right)) (Nat.pair 0 m) = some (m-1) := by
    induction m generalizing j with
    | zero =>
      cases j with
      | zero => omega
      | succ j => simp [Code.evaln, Nat.unpaired, Nat.pair]
    | succ m ih =>
      have cap' : Nat.pair 0 (m+1) < j :=
        ok (bound (show B 256 0 from (by decide : 0 < 2^256)) (show B 256 (m+1) from hm.trans_lt (by decide)))
          ((Nat.pow_le_pow_right (by decide) (by decide : 512 ≤ 1024)).trans (by omega))
      have in2 : Nat.pair m (m-1) < 2^512 :=
        bound (show B 256 m from (Nat.lt_succ_self m).trans (hm.trans_lt (by decide)))
          (show B 256 (m-1) from (Nat.sub_le m 1).trans_lt ((Nat.lt_succ_self m).trans (hm.trans_lt (by decide))))
      have cap2 := in2.trans_le ((Nat.pow_le_pow_right (by decide) (by decide : 512 ≤ 1024)).trans
          (show 2^1024 ≤ j by omega))
      have cap3 := ok (bound (show B 512 0 from (by decide : 0 < 2^512)) in2) (show 2^1024 ≤ j by omega)
      cases j with
      | zero => omega
      | succ j =>
        simp only [Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp cap', Nat.unpaired,
          Nat.unpair_pair]
        change (Code.evaln j _ (Nat.pair 0 m)).bind _ = _
        rw [ih (by omega) j (by omega)]
        simp [Code.evaln, Nat.lt_succ_iff.mp cap3, Nat.lt_succ_iff.mp cap2]
  have t : 2^1024 + x ≤ k := by
    have t := Nat.pow_le_pow_right (by decide : 0 < 2) (by decide : 1025 ≤ 2048)
    rw [pow_succ] at t
    omega
  cases k with
  | zero => omega
  | succ k =>
    simp only [Hit, pred, Code.evaln.eq_7, Option.bind_eq_bind, Nat.lt_succ_iff.mp X]
    rw [show Code.evaln (k+1) (.pair .zero Code.id) x = some (Nat.pair 0 x) from pre]
    exact H x hx _ t


theorem subtract_at {k x : Nat} {a b : Scalar} (h : 2^2049 ≤ k)
    (ha : Hit k a x) (hb : Hit k b x) (av : Scalar.value a x ≤ 4096)
    (bv : Scalar.value b x ≤ 4096) : Hit k (sub a b) x := by
  apply chain (both ha hb)
  simp only [pair]
  have iter (j : Nat) : ((Scalar.value pred)^[j]) (Scalar.value a x) ≤ 4096 := by
    induction j with
    | zero => exact av
    | succ j ih => rw [Function.iterate_succ_apply']; exact (Nat.pred_le _).trans ih
  exact wideLoop _ _ _ (2^2048) _ (av.trans_lt (by decide)) bv le_rfl (by omega)
    (fun j _ => pred4096 le_rfl (iter j)) (fun j _ => (iter j).trans_lt (by decide))

#print axioms subtract_at
end Roadmap45.RelativeRuleBudget
