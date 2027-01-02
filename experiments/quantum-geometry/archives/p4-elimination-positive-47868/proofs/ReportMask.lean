import ReportMember
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

open private projected from FormulaContextMask
private def projection := projected

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open TypedSK (Ty)
open P4Radix.LoadCheck (B Hit f s i chain both constHit idHit)
open P4PreparedEliminationRoot (Γ A C raw rows)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open private Scalar Scalar.value fst snd lit arg inc comp pair dispatch dispatch_value repeatStep add add_value
  from D5.S0.Rewriting.TypedSKRunCode
open private maskState initialization visitBound acc scan updateBit doubled head tail membership
  membership_value scan_cons from FormulaContextMask
open private addBounded from ObservationHit
open private cons from TypeFieldSequence

local notation "V" => P4PreparedEliminationRoot.B
local notation "budget" => GuardBounds.cap

private theorem fits (ls : List Ty) (e : Nat) (room : pack ls < 2^335) (small : e ≤ 3) :
    B 900 (maskState ls Γ 75 e) := by
  apply P4Radix.LoadCheck.bound (p:=450) (by unfold B; omega)
  exact P4Radix.LoadCheck.bound (p:=225) (by unfold B; decide +kernel) (by unfold B; omega)

private theorem read_pair {k x : Nat} (full : x < k) :
    Hit k (comp fst snd) x ∧ Hit k (comp snd snd) x :=
  ⟨chain (s full) (f ((Nat.unpair_right_le _).trans_lt full)),
    chain (s full) (s ((Nat.unpair_right_le _).trans_lt full))⟩

private theorem scan_one (k : Nat) (h : 2^4095 + 75 ≤ k) (a : Ty) (rest : List Ty) (e : Nat)
    (small : ast a ≤ 37) (room : pack (a :: rest) < 2^335) (count : e ≤ 1)
    (after : e*2 + (decide (a ∈ Γ)).toNat ≤ 3) :
    Hit k scan (maskState (a :: rest) Γ 75 e) := by
  let x := maskState (a :: rest) Γ 75 e
  have xSize := fits (a :: rest) e room (by omega)
  have fit : B 1024 x := P4Radix.LoadCheck.grow xSize (by decide)
  have full : x < k := P4Radix.LoadCheck.ok fit (by omega)
  have flag : B 512 (Scalar.value fst x) := by
    simp only [fst, x, maskState, Nat.unpair_pair, B]
    omega
  apply dispatch_at (by omega) fit (f full) flag
  · exact fun _ => ⟨idHit full,xSize⟩
  · intro nonzero
    have first : Scalar.value fst x < k := (Nat.unpair_left_le _).trans_lt full
    have inner : Scalar.value (comp snd arg) (Scalar.value fst x) < k := by
      simp only [comp, snd, arg, id_eq]
      exact (Nat.unpair_right_le _).trans_lt first
    have prefixHit : Hit k (comp snd arg) (Scalar.value fst x) := chain (idHit first) (s first)
    have readHead : Hit k (comp head fst) x := chain (f full) (chain prefixHit (f inner))
    have getTail : Hit k (comp tail fst) x := chain (f full) (chain prefixHit (s inner))
    have mem : Hit k updateBit x := by
      apply chain (both readHead (read_pair full).1)
      simp only [x, maskState, pair, head, comp, fst, snd, arg, id_eq, Nat.unpair_pair, pack, cons]
      exact membership_at k h a small
    have smallE : Scalar.value acc x = e := by simp only [acc, x, maskState, comp, snd, Nat.unpair_pair]
    have smallBit : Scalar.value updateBit x = (decide (a ∈ Γ)).toNat := by
      simp only [updateBit, x, maskState, pair, head, comp, fst, snd, arg, id_eq,
        Nat.unpair_pair, pack, cons]
      exact membership_value a Γ 75 (by decide)
    have enough : IndexedWindow.Bounded.enough k := by unfold IndexedWindow.Bounded.enough; omega
    have double : Hit k doubled x :=
      addBounded enough (read_pair full).2 (read_pair full).2 (by rw [smallE]; omega) (by rw [smallE]; omega)
    have sum : Hit k (add doubled updateBit) x := by
      apply addBounded enough double mem
      · simp only [doubled, add_value, smallE]
        omega
      · rw [smallBit]
        omega
    refine ⟨both getTail (both (read_pair full).1 sum), ?_⟩
    have restRoom : pack rest < 2^335 :=
      (Nat.right_le_pair (ast a) (pack rest)).trans_lt
        ((Nat.right_le_pair 1 (Nat.pair (ast a) (pack rest))).trans_lt room)
    have state := scan_cons a rest Γ 75 e (by decide)
    change Scalar.value scan x = _ at state
    rw [scan, dispatch_value, ite_eq_right nonzero] at state
    rw [state]
    exact fits rest (2*e+(decide (a ∈ Γ)).toNat) restRoom (by omega)

private def stage (n : Nat) : Nat :=
  match n with
  | 0 => maskState [A,V,C] Γ 75 0
  | 1 => maskState [V,C] Γ 75 0
  | 2 => maskState [C] Γ 75 1
  | _ => maskState [] Γ 75 3

private theorem stage_next (j : Nat) (lt : j < 3) : Scalar.value scan (stage j) = stage (j+1) := by
  interval_cases j <;> simp only [stage, scan_cons _ _ _ _ _ (by decide : Γ.length ≤ 75)] <;> decide +kernel

private theorem stages (j : Nat) (hj : j ≤ 3) :
    ((Scalar.value scan)^[j]) (stage 0) = stage j := by
  induction j with
  | zero => rfl
  | succ j ih => rw [Function.iterate_succ_apply', ih (by omega), stage_next j (by omega)]

private theorem step_at (k : Nat) (h : 2^4095 + 75 ≤ k) (j : Nat) (hj : j < 3) :
    Hit k scan (stage j) := by
  interval_cases j
  · exact scan_one k h A [V,C] 0 (by decide +kernel) (by decide +kernel) (by decide) (by decide +kernel)
  · exact scan_one k h V [C] 0 (by decide +kernel) (by decide +kernel) (by decide) (by decide +kernel)
  · exact scan_one k h C [] 1 (by decide +kernel) (by decide +kernel) (by decide) (by decide +kernel)

private theorem stage_fit (j : Nat) (hj : j ≤ 3) : B 900 (stage j) := by
  interval_cases j <;> unfold B <;> decide +kernel

theorem world_at_cap : P4FormulaContextMask.projectMask.evaln budget ReportRoute.projected = some 3 := by
  let x := ReportRoute.projected
  have full : x < budget := by decide +kernel
  have init : Hit budget initialization x :=
    both (f full) (both (read_pair full).1 (constHit full (by decide +kernel)))
  have limit : Hit budget visitBound x := (read_pair full).2
  have loop := loop_at (stage 0) 3 budget (2^4095+75) scan (stage_fit 0 (by decide))
    (by decide) (by decide) (by decide +kernel)
    (fun j hj => by rw [stages j hj.le]; exact step_at _ le_rfl j hj)
    (fun j hj => by rw [stages j hj.le]; exact stage_fit j hj.le)
  have endValue : Hit budget acc (stage 3) := (read_pair (by decide +kernel : stage 3 < budget)).2
  have input : Scalar.value (pair initialization visitBound) x = Nat.pair (stage 0) 3 := by decide +kernel
  have core : Hit budget (comp (repeatStep scan) (pair initialization visitBound)) x := by
    apply chain (both init limit)
    rw [input]
    exact loop
  have result : Hit budget projection x := by
    apply chain core
    simp only [comp, input, repeatStep, Nat.unpair_pair, stages 3 le_rfl]
    exact endValue
  have same : x = Nat.pair (pack rows) (Nat.pair (Nat.pair (pack Γ) 75) 3) := by decide +kernel
  have expected : P4FormulaContextMask.projectMask.eval x = Part.some 3 := by
    rw [same, P4FormulaContextMask.project_exact _ _ _ _ (by decide) (by decide +kernel)]
    congr 1
  have known : Scalar.value projection x ∈ P4FormulaContextMask.projectMask.eval x :=
    Nat.Partrec.Code.evaln_sound result
  rw [expected] at known
  have equal := Part.mem_some_iff.mp known
  rw [Hit, equal] at result
  exact result

#print axioms world_at_cap
end Roadmap45.ReportRoute
