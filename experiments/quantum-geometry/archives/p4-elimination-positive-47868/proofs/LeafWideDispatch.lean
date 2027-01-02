import LeafRead

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open D5.S0.Rewriting
open Nat.Partrec (Code)
open GuardBounds (cap)
open P4Radix.LoadCheck (B Hit f s both chain idHit constHit bound grow flagHit)
open private Scalar Scalar.code Scalar.value fst snd lit comp pair choose guarded dispatch positive
  from D5.S0.Rewriting.TypedSKRunCode
open private wideChoose from NormalReadoutBudget
open private evaln_pair_at evaln_comp_at cap_split from GuardBounds

private theorem choose_zero {p a b : Scalar} {x : Nat}
    (fit : Nat.pair x 0 < cap) (small : x < cap)
    (test : (Scalar.code p).evaln cap x = some 0)
    (base : Hit cap a x) :
    Hit cap (choose p a b) x := by
  have positiveZero : (Scalar.code positive).evaln cap 0 = some 0 :=
    flagHit (by decide +kernel : 2^2049 ≤ cap) (by unfold B; decide)
  have gate := evaln_pair_at Code.id _ x x 0 (idHit small)
    (evaln_comp_at _ _ _ _ _ test positiveZero)
  have argBound : Nat.pair x 0 ≤ cap-1 := by omega
  have pass : (Code.prec (Scalar.code a) (.comp (Scalar.code b) .left)).evaln cap
      (Nat.pair x 0) = some (Scalar.value a x) := by
    rw [← cap_split, Code.evaln.eq_8]
    simpa only [argBound, guard, ite_true, pure_bind, Option.bind_eq_bind, Nat.unpaired,
      Nat.unpair_pair, Nat.rec_zero, cap_split] using (show (Scalar.code a).evaln cap x = some (Scalar.value a x) from base)
  have h := evaln_comp_at _ _ _ _ _ gate pass
  have val : Scalar.value p x = 0 := (hit_value_of_eq test).2
  change (Scalar.code (choose p a b)).evaln cap x = some (Scalar.value (choose p a b) x)
  simpa only [choose, val, ite_true] using h

theorem dispatch_wide_active {p y z : Scalar} {x : Nat} (room : B 2048 x)
    (test : Hit cap p x) (flag : B 512 (Scalar.value p x))
    (on : Scalar.value p x ≠ 0) (body : Hit cap z x) (value : B 900 (Scalar.value z x)) :
    Hit cap (dispatch p y z) x := by
  let inv := choose p (lit 1) (lit 0)
  have fits : x < cap := grow room (by decide : 2048 ≤ 4096)
  have invHit : Hit cap inv x :=
    wideChoose room le_rfl test flag (fun _ => constHit fits (Nat.two_pow_pos _))
  have invZero : Scalar.value inv x = 0 := by simp only [inv, choose, on, ite_false, lit]
  have skip : Hit cap (guarded inv y) x := by
    change Hit cap (choose inv (lit 0) y) x
    exact wideChoose room (by decide) invHit (by rw [invZero]; unfold B; decide)
      (fun bad => False.elim (bad invZero))
  have exec : Hit cap (guarded p z) x := by
    change Hit cap (choose p (lit 0) z) x
    exact wideChoose room (by decide) test flag (fun _ => body)
  let v := Scalar.value z x
  have pairH := both skip exec
  have shape : Scalar.value (pair (guarded inv y) (guarded p z)) x = Nat.pair 0 v := by
    simp only [pair, guarded, invZero, on, ite_true, ite_false, v]
  unfold dispatch
  apply chain pairH
  rw [shape]
  have pairRoom : B 1800 (Nat.pair 0 v) := bound (p:=900) (by unfold B; decide) value
  have pfit : Nat.pair 0 v < cap := grow pairRoom (by decide : 1800 ≤ 4096)
  have argRoom : Nat.pair (Nat.pair 0 v) 0 < cap :=
    grow (bound (p:=1800) pairRoom (by unfold B; decide)) (by decide : 3600 ≤ 4096)
  have zero := eval_hit (f pfit) (show Scalar.value fst (Nat.pair 0 v) = 0 from by
    simp only [fst, Nat.unpair_pair])
  exact choose_zero argRoom pfit zero (s pfit)

#print axioms dispatch_wide_active
end Roadmap45.RelativeRuleBudget
