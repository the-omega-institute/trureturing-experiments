import ScanRestBinding
import ReportFinish

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ASTTableCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open Roadmap45.IndexedWindow.Bounded (enough big dispatchWide)
open P4Radix.Checker.Wide (evaln_comp_frame)
open private Scalar Scalar.code Scalar.value Scalar.correct arg fst snd lit comp pair inc pred
  dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private throughPair throughPair_value original_pred from PairPredecessor
open private compareAdmissible from PositiveFrontCapacity
open private popFields rawTriple bitsOf from OrderedASTTable
open private pop_exact from OrderedASTTable
open private evaln_pair_at evaln_comp_at left_at right_at from GuardBounds
open P4PreparedEliminationRoot (A C raw Γ rows)
local notation "rootB" => P4PreparedEliminationRoot.B
local notation "ceiling" => GuardBounds.cap

theorem enoughCap : enough ceiling := by unfold enough GuardBounds.cap; decide +kernel

private theorem predLoop {n k : Nat} (hn : B 32 n) (budget : 2^128+n ≤ k) :
    (Code.prec .zero (.comp .left .right)).evaln k (Nat.pair 0 n) = some (n-1) := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => omega
    | succ k => simp [Code.evaln, Nat.unpaired, Nat.pair]
  | succ n ih =>
    have size : B 32 n := (Nat.lt_succ_self _).trans hn
    have entry : B 64 (Nat.pair 0 (n+1)) := bound (b0 _) hn
    have inner : B 64 (Nat.pair n (n-1)) :=
      bound size ((Nat.sub_le _ 1).trans_lt size)
    have outer : B 128 (Nat.pair 0 (Nat.pair n (n-1))) := bound (b0 _) inner
    have a : Nat.pair 0 (n+1) < k := ok entry (by omega)
    have b : Nat.pair n (n-1) < k := ok inner (by omega)
    have c : Nat.pair 0 (Nat.pair n (n-1)) < k := ok outer (by omega)
    cases k with
    | zero => omega
    | succ k =>
      simp only [Code.evaln.eq_8, Nat.lt_succ_iff.mp a, Nat.unpaired, Nat.unpair_pair, Option.bind_eq_bind]
      change (Code.evaln k _ (Nat.pair 0 n)).bind _ = _
      rw [ih size (by omega)]
      simp [Code.evaln, Nat.lt_succ_iff.mp b, Nat.lt_succ_iff.mp c]

theorem smallPred {n : Nat} (hn : B 32 n) : Hit ceiling pred n := by
  have lt : n < ceiling := ok hn (by decide +kernel)
  have pre : (Code.pair Code.zero Code.id).evaln ceiling n = some (Nat.pair 0 n) :=
    both (constHit lt (n:=0) (by decide +kernel)) (idHit lt)
  change (Code.comp (.prec .zero (.comp .left .right)) (.pair .zero .id)).evaln ceiling n = some (n-1)
  rw [evaln_comp_frame, pre, Option.bind_some]
  exact predLoop hn (by unfold B at hn; unfold GuardBounds.cap; omega)

/-- Recover the correct component width from the real Nat.pair polynomial. -/
private theorem halvesOfPair {p x : Nat} (hx : B (p+p) x) :
    B p x.unpair.1 ∧ B p x.unpair.2 := by
  have lower := Nat.max_sq_add_min_le_pair x.unpair.1 x.unpair.2
  rw [Nat.pair_unpair] at lower
  have result : max x.unpair.1 x.unpair.2 < 2^p := by
    by_contra! too
    have sq := Nat.pow_le_pow_left too 2
    have power : (2^p : Nat)^2 = 2^(p+p) := by rw [← pow_mul, Nat.mul_two]
    unfold B at hx
    omega
  exact max_lt_iff.mp result

private theorem choiceAt {x : Nat} {test pos neg : Scalar} (hx : B 1024 x)
    (selected : Hit ceiling test x) (flag : B 512 (Scalar.value test x))
    (l : Hit ceiling pos x) (lFit : B 512 (Scalar.value pos x))
    (r : Hit ceiling neg x) (rFit : B 512 (Scalar.value neg x)) :
    Hit ceiling (dispatch test pos neg) x ∧ B 512 (Scalar.value (dispatch test pos neg) x) := by
  refine ⟨dispatchWide enoughCap hx selected flag (fun _ => ⟨l,lFit⟩) (fun _ => ⟨r,rFit⟩), ?_⟩
  rw [dispatch_value]
  split <;> assumption

private theorem throughAt (decrement : Scalar) (p n : Nat) (pBound : p ≤ 64)
    (small : B (p+p) n) (correct : ∀ t, Scalar.value decrement t = t-1)
    (onSmall : ∀ y, B p y → Hit ceiling decrement y) :
    Hit ceiling (throughPair decrement) n := by
  have input : B 1024 n := grow small (by omega)
  have full := big enoughCap input
  obtain ⟨a,b⟩ := halvesOfPair small
  have u : B 256 (Scalar.value fst n) := grow a (by omega)
  have v : B 256 (Scalar.value snd n) := grow b (by omega)
  have y : B 256 (Scalar.value (comp decrement fst) n) := by
    simp only [comp, correct, fst]
    exact grow ((Nat.sub_le _ 1).trans_lt a : B p _) (by omega)
  have z : B 256 (Scalar.value (comp decrement snd) n) := by
    simp only [comp, correct, snd]
    exact grow ((Nat.sub_le _ 1).trans_lt b : B p _) (by omega)
  have r := chain (f full) (onSmall _ a)
  have s' := chain (s full) (onSmall _ b)
  have diag : Hit ceiling (comp (pair arg arg) (comp decrement snd)) n :=
    chain s' (both (idHit (grow z (by decide : 256 ≤ 4096))) (idHit (grow z (by decide : 256 ≤ 4096))))
  have diagBound : B 512 (Scalar.value (comp (pair arg arg) (comp decrement snd)) n) := by
    simp only [comp, pair, arg, id_eq] at *
    exact bound z z
  have zero : Hit ceiling (lit 0) n := constHit full (by decide +kernel)
  have first := choiceAt input (f full) (grow u (by decide)) zero (by exact b0 _)
    (both r (f full)) (bound y u)
  have smallL := choiceAt input (s full) (grow v (by decide)) first.1 first.2
    (both (f full) s') (bound u z)
  have smallR := choiceAt input (f full) (grow u (by decide)) diag diagBound
    (both r (s full)) (bound y v)
  have range : B 512 (Scalar.value lessFlag n) := by
    rw [← Nat.pair_unpair n, lessFlag_value]
    unfold B
    split <;> decide
  have test : Hit ceiling lessFlag n := by
    rw [← Nat.pair_unpair n]
    exact compareAdmissible enoughCap (grow a (by omega)) (grow b (by omega))
  exact (choiceAt input test range smallL.1 smallL.2 smallR.1 smallR.2).1

theorem fastAt {n : Nat} (hn : B 128 n) : Hit ceiling P4PairPredecessor.fast n :=
  throughAt _ 64 n le_rfl hn (throughPair_value _ original_pred)
    (fun x hx => throughAt _ 32 x (by decide) hx original_pred (fun _ h => smallPred h))

private theorem bypass {x : Nat} (input : B 128 x) :
    (Scalar.code P4PairPredecessor.fast).evaln ceiling x = some (x-1) :=
  (fastAt input).trans (congrArg some (P4PairPredecessor.fast_value _))

theorem stackIdentity : Roadmap45.PositiveFrontCapacity.orderedStack = P4OrderedASTTable.observed := by
  decide +kernel

theorem popped :
    (Scalar.code popFields).evaln ceiling Roadmap45.PositiveFrontCapacity.orderedStack = some rawTriple := by
  let x := P4OrderedASTTable.observed
  let decr := P4PairPredecessor.fast
  have xB : B 128 x := by unfold B; decide +kernel
  let y := (x-1).unpair.2
  have Y : B 128 y := rightB ((Nat.sub_le _ 1).trans_lt xB)
  let z := (y-1).unpair.2
  have Z : B 128 z := rightB ((Nat.sub_le _ 1).trans_lt Y)
  have hX : x-1 < ceiling := ok ((Nat.sub_le _ 1).trans_lt xB : B 128 (x-1)) (by decide +kernel)
  have hY : y-1 < ceiling := ok ((Nat.sub_le _ 1).trans_lt Y : B 128 (y-1)) (by decide +kernel)
  have h3 : Hit ceiling (comp decr snd) (y-1) :=
    chain (s hY) (fastAt Z)
  have h2 : Hit ceiling (comp (pair fst (comp decr snd)) decr) y :=
    chain (fastAt Y) (by rw [P4PairPredecessor.fast_value]; exact both (f hY) h3)
  have h1 : Hit ceiling (comp (comp (pair fst (comp decr snd)) decr) snd) (x-1) :=
    chain (s hX) h2
  have codeHit : Hit ceiling popFields x :=
    chain (fastAt xB) (by rw [P4PairPredecessor.fast_value]; exact both (f hX) h1)
  have q : Scalar.value popFields x = rawTriple := by
    exact Part.some_inj.mp ((Scalar.correct popFields x).symm.trans pop_exact)
  rw [stackIdentity]
  exact codeHit.trans (congrArg some q)

#print axioms smallPred
#print axioms fastAt
#print axioms popped

end Roadmap45.ASTTableCapacity
